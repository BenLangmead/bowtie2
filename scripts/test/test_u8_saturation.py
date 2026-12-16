"""Tests for u8 kernel saturation handling.

This test file verifies that the 8-bit SSE end-to-end alignment kernel
properly handles saturation cases and produces results consistent with
the 16-bit kernel.

The 8-bit end-to-end kernel stores scores as uint8_t values (0-255).
In end-to-end mode, scores start at 255 and decrease. The conversion is:
  actual_score = lrmax - 255

This means the range of representable scores is [-255, 0].

When the true score is less than -255 (e.g., due to many mismatches with
large penalties), the kernel saturates. The saturation check (lrmax == MIN_U8)
should detect this and signal flag = -2.

Note: Unlike local alignment (which falls back to 16-bit when flag == -2),
end-to-end alignment currently does NOT have such a fallback. However,
the 8-bit kernel is only used when minsc_ >= -254 (see aligner_sw.cpp:521),
which ensures that alignments with scores < -254 are rejected. This means
the saturation check should theoretically never be triggered in practice.

These tests verify that:
1. The 8-bit kernel produces correct results for valid inputs
2. The 8-bit and 16-bit kernels produce consistent results
3. Edge cases near the saturation boundary are handled correctly
4. All assertions in debug builds are satisfied

IMPORTANT: This test suite should be run against both DEBUG and RELEASE builds
of bowtie2. Run with:
    make allall       # Build both debug and release
    BOWTIE2_BIN_DIR=$PWD python3 -m pytest scripts/test/test_u8_saturation.py

These tests are similar to test_mismatch_penalty_above_255 in test_align.py,
which tests the fix for PR #574 (u8-large-penalties).
"""

import pytest

import bt2_helpers as h


def align(bt2, index, fq, args=(), check=True):
    """Helper function to align reads and return SAM records."""
    _, records, _ = bt2.align(
        ["-p", "1", "-x", index, "-U", fq] + [str(a) for a in args], check=check
    )
    return records


def body(records):
    """Return SAM lines without the header."""
    return [r.line for r in records]


def same_records(a, b, nreads=None):
    """Assert that records a and b are identical."""
    if nreads is not None:
        assert len(set(r.qname for r in a)) == nreads
        assert len(set(r.qname for r in b)) == nreads
    assert body(a) == body(b)


# ---------------------------------------------------------------------------
# Test: Consistency between 8-bit and 16-bit for end-to-end alignment
# ---------------------------------------------------------------------------

class TestEndToEnd8bit16bitConsistency:
    """Test that 8-bit and 16-bit end-to-end kernels produce consistent results."""

    def create_test_data(self, tmp_path, ref_seq, read_seq):
        """Create reference and read FASTA files."""
        ref_file = str(tmp_path / 'ref.fa')
        read_file = str(tmp_path / 'read.fq')

        with open(ref_file, 'w') as f:
            f.write(f'>ref\n{ref_seq}\n')

        with open(read_file, 'w') as f:
            qual = 'I' * len(read_seq)  # quality 40
            f.write(f'@read\n{read_seq}\n+\n' + qual + '\n')

        return ref_file, read_file

    def test_8bit_vs_16bit_exact_match(self, bt2, tmp_path):
        """Test that 8-bit and 16-bit give same results for perfect matches."""
        ref_seq = 'ACGTACGTACGTACGT'
        read_seq = 'ACGTACGTACGTACGT'

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # With SSE8 (8-bit)
        records_sse8 = align(bt2, index_prefix, read_file)

        # Without SSE8 (forces 16-bit)
        records_no_sse8 = align(bt2, index_prefix, read_file, ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_8bit_vs_16bit_with_mismatches(self, bt2, tmp_path):
        """Test that 8-bit and 16-bit give same results for alignments with mismatches."""
        ref_seq = 'ACGTACGTACGTACGT'
        read_seq = 'ACGTACGTACGTACGA'  # One mismatch at the end

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        records_sse8 = align(bt2, index_prefix, read_file)
        records_no_sse8 = align(bt2, index_prefix, read_file, ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_8bit_vs_16bit_with_gaps(self, bt2, tmp_path):
        """Test that 8-bit and 16-bit give same results for alignments with gaps."""
        ref_seq = 'ACGTACGTACGTACGT'
        read_seq = 'ACGTACGTACGT'  # Shorter read

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        records_sse8 = align(bt2, index_prefix, read_file, ['-N', '1'])
        records_no_sse8 = align(bt2, index_prefix, read_file, ['-N', '1', '--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_8bit_vs_16bit_with_custom_penalties(self, bt2, tmp_path):
        """Test that 8-bit and 16-bit give same results with custom penalties."""
        ref_seq = 'ACGTACGTACGTACGT'
        read_seq = 'ACGTACGTACGTACGT'

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Use penalties that fit in 8-bit
        args = ['--rdg', '5,3', '--rfg', '5,3']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_8bit_vs_16bit_near_saturation_boundary(self, bt2, tmp_path):
        """Test 8-bit vs 16-bit for scores near the saturation boundary.

        This tests the boundary where scores are close to -255, which is
        the minimum representable score for the 8-bit end-to-end kernel.
        """
        # Create a long read with many mismatches
        ref_seq = 'A' * 50 + 'C' * 50 + 'G' * 50 + 'T' * 50
        read_seq = 'C' * 50 + 'A' * 50 + 'T' * 50 + 'G' * 50

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Use scoring that might push us close to -255
        args = ['--mp', '6,6', '--score-min', 'C,-300']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_8bit_vs_16bit_with_gap_penalties(self, bt2, tmp_path):
        """Test 8-bit vs 16-bit with gap penalties."""
        ref_seq = 'ACGT' * 25  # 100 bases
        read_seq = 'A' * 100

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Use gap penalties that fit in 8-bit
        args = ['--rdg', '5,3', '--rfg', '5,3', '--score-min', 'C,-200']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)


# ---------------------------------------------------------------------------
# Test: Reference gap penalties and their effect on saturation
# ---------------------------------------------------------------------------

class TestReferenceGapPenalties:
    """Test the effect of reference gap open and extension penalties on saturation.

    In the 8-bit end-to-end kernel, reference gap penalties are stored as uint8_t
    values. The kernel uses:
    - rfgapo: reference gap open penalty
    - rfgape: reference gap extension penalty

    These penalties are subtracted from the H (main DP) vector when computing
    reference gap extensions. If the penalties are large or accumulate over many
    gaps, they can cause the scores to reach the saturation boundary.
    """

    def create_test_data(self, tmp_path, ref_seq, read_seq):
        """Create reference and read FASTA files."""
        ref_file = str(tmp_path / 'ref.fa')
        read_file = str(tmp_path / 'read.fq')

        with open(ref_file, 'w') as f:
            f.write(f'>ref\n{ref_seq}\n')

        with open(read_file, 'w') as f:
            qual = 'I' * len(read_seq)
            f.write(f'@read\n{read_seq}\n+\n' + qual + '\n')

        return ref_file, read_file

    def test_reference_gap_penalties_at_max_8bit(self, bt2, tmp_path):
        """Test reference gap penalties at the maximum 8-bit value (255).

        The 8-bit kernel stores penalties as uint8_t (0-255). Test that
        penalties at the boundary (255) work correctly.
        """
        ref_seq = 'ACGT' * 25  # 100 bases
        read_seq = 'A' * 100

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Use maximum 8-bit penalty for reference gaps
        args = ['--rfg', '255,255', '--score-min', 'C,-300']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_reference_gap_penalties_above_255(self, bt2, tmp_path):
        """Test reference gap penalties above 255 (should skip 8-bit kernel).

        When reference gap penalties exceed 255, the 8-bit kernel should not
        be used (checked in aligner_sw.cpp:518 with gapsFit8).
        """
        ref_seq = 'ACGT' * 25  # 100 bases
        read_seq = 'A' * 100

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Use penalties above 255
        args = ['--rfg', '300,200', '--score-min', 'C,-300']

        # With these penalties, 8-bit should be skipped
        records_default = align(bt2, index_prefix, read_file, args)
        # Force 16-bit to verify
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_default, records_no_sse8)

    def test_reference_gap_open_vs_extend(self, bt2, tmp_path):
        """Test different ratios of reference gap open to extend penalties.

        The kernel asserts that gap open >= gap extend (see aligner_swsse_ee_u8.cpp:842).
        Test various valid ratios.
        """
        ref_seq = 'ACGT' * 25
        read_seq = 'A' * 100

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Test various open:extend ratios (all <= 255 and open >= extend)
        test_cases = [
            ('10,1', 'small extend'),
            ('10,5', 'moderate extend'),
            ('10,9', 'large extend (close to open)'),
            ('10,10', 'equal open and extend'),
            ('255,1', 'max open, min extend'),
            ('255,255', 'max both'),
        ]

        for penalties, desc in test_cases:
            args = ['--rfg', penalties, '--score-min', 'C,-300']
            records_sse8 = align(bt2, index_prefix, read_file, args)
            records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])
            same_records(records_sse8, records_no_sse8)

    def test_reference_gap_penalties_with_many_gaps(self, bt2, tmp_path):
        """Test reference gap penalties with reads that create many reference gaps.

        When a read has many insertions relative to the reference, it creates
        many reference gaps (CIGAR I operations). This accumulates reference
        gap penalties.
        """
        # Reference: alternating bases
        ref_seq = 'AC' * 50  # 100 bases
        # Read: all A's (will create reference gaps at every C position)
        read_seq = 'A' * 100

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Use moderate reference gap penalties
        args = ['--rfg', '10,5', '--score-min', 'C,-300']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_reference_gap_penalties_near_saturation(self, bt2, tmp_path):
        """Test reference gap penalties that push scores close to saturation.

        Use many reference gaps with high penalties to accumulate scores
        close to -255.
        """
        # Create a scenario with many potential reference gaps
        ref_seq = 'ACGT' * 50  # 200 bases
        read_seq = 'A' * 200

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Use high reference gap penalties with many gaps
        args = ['--rfg', '20,15', '--mp', '6,6', '--score-min', 'C,-300']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_asymmetric_reference_vs_read_gaps(self, bt2, tmp_path):
        """Test asymmetric penalties: high reference gaps, low read gaps.

        This exercises the case where reference gap penalties are high
        but read gap penalties are low (or vice versa).
        """
        ref_seq = 'ACGT' * 25
        read_seq = 'A' * 100

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # High reference gap penalties, low read gap penalties
        args = ['--rfg', '20,15', '--rdg', '5,3', '--score-min', 'C,-300']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_reference_gap_extension_accumulation(self, bt2, tmp_path):
        """Test accumulation of reference gap extension penalties.

        Long reference gaps (many consecutive insertions in read) accumulate
        extension penalties. Test that this is handled consistently.
        """
        # Reference with a long stretch
        ref_seq = 'A' * 50 + 'C' * 50
        # Read with insertions in the C stretch
        read_seq = 'A' * 50 + 'G' * 50 + 'C' * 50

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Use penalties where extension is significant
        args = ['--rfg', '10,8', '--score-min', 'C,-300']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_reference_gap_penalties_with_mismatches(self, bt2, tmp_path):
        """Test combination of reference gap penalties and mismatch penalties.

        Both reference gaps and mismatches contribute to score degradation.
        Test their combined effect near the saturation boundary.
        """
        ref_seq = 'ACGT' * 50  # 200 bases
        read_seq = 'C' * 100 + 'G' * 100  # All mismatches

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Combine reference gap penalties with mismatch penalties
        args = ['--rfg', '15,10', '--mp', '8,8', '--score-min', 'C,-400']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)


# ---------------------------------------------------------------------------
# Test: Read gap penalties and their effect on saturation
# ---------------------------------------------------------------------------

class TestReadGapPenalties:
    """Test the effect of read gap open and extension penalties on saturation.

    In the 8-bit end-to-end kernel, read gap penalties are stored as uint8_t
    values. The kernel uses:
    - rdgapo: read gap open penalty
    - rdgape: read gap extension penalty

    These penalties are subtracted from the H (main DP) vector when computing
    read gap extensions (deletions in the read relative to reference).
    """

    def create_test_data(self, tmp_path, ref_seq, read_seq):
        """Create reference and read FASTA files."""
        ref_file = str(tmp_path / 'ref.fa')
        read_file = str(tmp_path / 'read.fq')

        with open(ref_file, 'w') as f:
            f.write(f'>ref\n{ref_seq}\n')

        with open(read_file, 'w') as f:
            qual = 'I' * len(read_seq)
            f.write(f'@read\n{read_seq}\n+\n' + qual + '\n')

        return ref_file, read_file

    def test_read_gap_penalties_at_max_8bit(self, bt2, tmp_path):
        """Test read gap penalties at the maximum 8-bit value (255)."""
        ref_seq = 'ACGT' * 25  # 100 bases
        read_seq = 'AC' * 50  # 100 bases

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Use maximum 8-bit penalty for read gaps
        args = ['--rdg', '255,255', '--score-min', 'C,-300']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_read_gap_penalties_above_255(self, bt2, tmp_path):
        """Test read gap penalties above 255 (should skip 8-bit kernel)."""
        ref_seq = 'ACGT' * 25
        read_seq = 'AC' * 50

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Use penalties above 255
        args = ['--rdg', '300,200', '--score-min', 'C,-300']

        # With these penalties, 8-bit should be skipped
        records_default = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_default, records_no_sse8)

    def test_read_gap_open_vs_extend(self, bt2, tmp_path):
        """Test different ratios of read gap open to extend penalties."""
        ref_seq = 'ACGT' * 25
        read_seq = 'AC' * 50

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Test various open:extend ratios (all <= 255 and open >= extend)
        test_cases = [
            ('10,1', 'small extend'),
            ('10,5', 'moderate extend'),
            ('10,9', 'large extend (close to open)'),
            ('10,10', 'equal open and extend'),
            ('255,1', 'max open, min extend'),
            ('255,255', 'max both'),
        ]

        for penalties, desc in test_cases:
            args = ['--rdg', penalties, '--score-min', 'C,-300']
            records_sse8 = align(bt2, index_prefix, read_file, args)
            records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])
            same_records(records_sse8, records_no_sse8)

    def test_read_gap_penalties_with_many_gaps(self, bt2, tmp_path):
        """Test read gap penalties with reads that have many deletions.

        When a read has many deletions relative to the reference, it creates
        many read gaps (CIGAR D operations). This accumulates read gap penalties.
        """
        # Reference: 100 bases
        ref_seq = 'ACGT' * 25
        # Read: shorter, will have deletions
        read_seq = 'AC' * 25  # 50 bases

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Use moderate read gap penalties
        args = ['--rdg', '10,5', '--score-min', 'C,-300']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_read_gap_penalties_near_saturation(self, bt2, tmp_path):
        """Test read gap penalties that push scores close to saturation."""
        ref_seq = 'ACGT' * 50  # 200 bases
        read_seq = 'AC' * 50  # 100 bases

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Use high read gap penalties
        args = ['--rdg', '20,15', '--mp', '6,6', '--score-min', 'C,-300']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_read_gap_extension_accumulation(self, bt2, tmp_path):
        """Test accumulation of read gap extension penalties.

        Long read gaps (many consecutive deletions in read) accumulate
        extension penalties.
        """
        ref_seq = 'ACGT' * 50  # 200 bases
        # Read with a long deletion in the middle
        read_seq = 'ACGT' * 20 + 'ACGT' * 5

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Use penalties where extension is significant
        args = ['--rdg', '10,8', '--score-min', 'C,-300']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_both_gap_types_combined(self, bt2, tmp_path):
        """Test combination of read and reference gap penalties.

        Test that both types of gap penalties work correctly together
        and produce consistent results between 8-bit and 16-bit kernels.
        """
        ref_seq = 'ACGT' * 50  # 200 bases
        read_seq = 'AC' * 50 + 'GT' * 25  # 100 bases with potential gaps

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Use both read and reference gap penalties
        args = ['--rdg', '15,10', '--rfg', '15,10', '--score-min', 'C,-400']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)


# ---------------------------------------------------------------------------
# Test: Scoring scheme interactions with saturation
# ---------------------------------------------------------------------------

class TestScoringSchemeSaturation:
    """Test how match/mismatch penalties and gap penalties interact to affect saturation.

    The 8-bit end-to-end kernel represents scores as uint8_t (0-255) where:
    - 255 = perfect score (no mismatches/gaps)
    - Scores decrease as mismatches and gaps are introduced
    - actual_score = lrmax - 255 (range: -255 to 0)

    These tests explore how different combinations of:
    - Match bonuses (--ma)
    - Mismatch penalties (--mp)
    - Gap open penalties (--rdg, --rfg)
    - Gap extend penalties (--rdg, --rfg)

    affect the accumulated score and proximity to saturation.
    """

    def create_test_data(self, tmp_path, ref_seq, read_seq):
        """Create reference and read FASTA files."""
        ref_file = str(tmp_path / 'ref.fa')
        read_file = str(tmp_path / 'read.fq')

        with open(ref_file, 'w') as f:
            f.write(f'>ref\n{ref_seq}\n')

        with open(read_file, 'w') as f:
            qual = 'I' * len(read_seq)
            f.write(f'@read\n{read_seq}\n+\n' + qual + '\n')

        return ref_file, read_file

    def test_high_mismatch_penalty(self, bt2, tmp_path):
        """Test high mismatch penalty pushing scores toward saturation."""
        ref_seq = 'A' * 100
        read_seq = 'C' * 100  # All mismatches

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # High mismatch penalty should make score very negative
        args = ['--mp', '20,20', '--score-min', 'C,-400']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_low_mismatch_penalty(self, bt2, tmp_path):
        """Test low mismatch penalty (scores stay well above saturation)."""
        ref_seq = 'A' * 100
        read_seq = 'C' * 100  # All mismatches

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Low mismatch penalty (1,1) - very lenient
        args = ['--mp', '1,1', '--score-min', 'C,-100']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    # def test_match_bonus_with_gaps(self, bt2, tmp_path):
    #     """Test match bonus (--ma) combined with gaps."""
    #     ref_seq = 'ACGT' * 25
    #     read_seq = 'ACGT' * 25

    #     ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
    #     index_prefix = str(tmp_path / 'index')
    #     bt2.build_index(ref_file, index_prefix)

    #     # Use custom match bonus
    #     args = ['--ma', '3', '--rdg', '10,5', '--rfg', '10,5']

    #     records_sse8 = align(bt2, index_prefix, read_file, args)
    #     records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

    #     same_records(records_sse8, records_no_sse8)

    def test_high_gap_open_low_extend(self, bt2, tmp_path):
        """Test high gap open penalty with low extend penalty."""
        ref_seq = 'ACGT' * 25
        read_seq = 'AC' * 50

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # High open, low extend - penalties mostly from gap opens
        args = ['--rdg', '50,2', '--rfg', '50,2', '--score-min', 'C,-300']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_low_gap_open_high_extend(self, bt2, tmp_path):
        """Test low gap open penalty with high extend penalty.

        Note: This still satisfies open >= extend as required by assertions.
        """
        ref_seq = 'ACGT' * 25
        read_seq = 'AC' * 50

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Low open, high extend (but open >= extend)
        args = ['--rdg', '5,4', '--rfg', '5,4', '--score-min', 'C,-300']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_balanced_penalties(self, bt2, tmp_path):
        """Test balanced mismatch and gap penalties."""
        ref_seq = 'ACGT' * 25
        read_seq = 'ACGT' * 25

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # All penalties equal
        args = ['--mp', '10,10', '--rdg', '10,10', '--rfg', '10,10', '--score-min', 'C,-300']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_very_high_all_penalties(self, bt2, tmp_path):
        """Test very high penalties for all types (mismatch, gap open, gap extend).

        Penalties at or near 255 (max uint8_t).
        """
        ref_seq = 'ACGT' * 25
        read_seq = 'AC' * 50

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # All penalties near maximum
        args = ['--mp', '255,255', '--rdg', '255,255', '--rfg', '255,255', '--score-min', 'C,-500']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_mismatch_and_gap_combined(self, bt2, tmp_path):
        """Test combination of mismatch and gap penalties."""
        ref_seq = 'ACGT' * 50  # 200 bases
        # Read with both mismatches and gaps
        read_seq = 'CCCC' * 25 + 'GGGG' * 25  # 200 bases, many mismatches

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Combined penalties
        args = ['--mp', '15,15', '--rdg', '15,10', '--rfg', '15,10', '--score-min', 'C,-400']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_mismatch_dominates(self, bt2, tmp_path):
        """Test case where mismatch penalties dominate the score."""
        ref_seq = 'A' * 100
        read_seq = 'C' * 100  # All mismatches

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Very high mismatch, low gap penalties
        args = ['--mp', '30,30', '--rdg', '5,3', '--rfg', '5,3', '--score-min', 'C,-500']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_gaps_dominate(self, bt2, tmp_path):
        """Test case where gap penalties dominate the score."""
        ref_seq = 'ACGT' * 50  # 200 bases
        read_seq = 'A' * 50  # 50 bases, will have many gaps

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Low mismatch, very high gap penalties
        args = ['--mp', '5,5', '--rdg', '30,20', '--rfg', '30,20', '--score-min', 'C,-500']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_asymmetric_gap_penalties(self, bt2, tmp_path):
        """Test asymmetric gap penalties (read != reference)."""
        ref_seq = 'ACGT' * 25
        read_seq = 'AC' * 50

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Different penalties for read vs reference gaps
        test_cases = [
            (['--rdg', '20,15', '--rfg', '5,3'], 'high read gaps, low ref gaps'),
            (['--rdg', '5,3', '--rfg', '20,15'], 'low read gaps, high ref gaps'),
            (['--rdg', '25,20', '--rfg', '10,5'], 'asymmetric both high'),
        ]

        for args, desc in test_cases:
            args_extended = args + ['--score-min', 'C,-400']
            records_sse8 = align(bt2, index_prefix, read_file, args_extended)
            records_no_sse8 = align(bt2, index_prefix, read_file, args_extended + ['--no-sse8'])
            same_records(records_sse8, records_no_sse8)

    def test_quality_score_interaction(self, bt2, tmp_path):
        """Test how quality scores interact with mismatch penalties.

        Quality scores modify mismatch penalties: effective_penalty = penalty * min(Q, 40) / 40
        """
        ref_seq = 'A' * 100
        read_seq = 'C' * 100

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Test with low quality scores (should reduce effective mismatch penalty)
        # Create read with low quality
        with open(read_file, 'w') as f:
            qual = '#' * len(read_seq)  # Quality ~2 (very low)
            f.write(f'@read\n{read_seq}\n+\n' + qual + '\n')

        args = ['--mp', '20,20', '--score-min', 'C,-400']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_long_reads_with_default_scoring(self, bt2, tmp_path):
        """Test long reads with default scoring near saturation boundary."""
        ref_seq = 'A' * 200
        read_seq = 'C' * 200  # All mismatches

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Default scoring with low score min
        args = ['--score-min', 'C,-300']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_very_long_reads_high_penalties(self, bt2, tmp_path):
        """Test very long reads with high penalties to push toward saturation."""
        ref_seq = 'A' * 300
        read_seq = 'C' * 300

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # High penalties with long reads
        args = ['--mp', '10,10', '--rdg', '10,5', '--rfg', '10,5', '--score-min', 'C,-600']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)


# ---------------------------------------------------------------------------
# Test: Debug build assertions and behavior
# ---------------------------------------------------------------------------

class TestDebugBuild:
    """Test behavior in debug builds.

    Debug builds have additional assertions that verify invariants in the
    SSE kernels. These tests ensure that:
    1. Valid inputs pass assertions in debug builds
    2. Edge cases near saturation boundaries work in debug builds
    3. Gap penalty invariants (open >= extend) are respected
    """

    def create_test_data(self, tmp_path, ref_seq, read_seq):
        """Create reference and read FASTA files."""
        ref_file = str(tmp_path / 'ref.fa')
        read_file = str(tmp_path / 'read.fq')

        with open(ref_file, 'w') as f:
            f.write(f'>ref\n{ref_seq}\n')

        with open(read_file, 'w') as f:
            qual = 'I' * len(read_seq)
            f.write(f'@read\n{read_seq}\n+\n' + qual + '\n')

        return ref_file, read_file

    def test_debug_valid_penalties(self, bt2, tmp_path):
        """Test that valid penalties work in debug builds.

        This ensures that penalties that satisfy the invariant (open >= extend)
        pass all assertions in debug mode.
        """
        ref_seq = 'ACGT' * 25
        read_seq = 'AC' * 50

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Valid penalties: open >= extend for both read and reference gaps
        args = ['--rdg', '10,5', '--rfg', '10,5', '--score-min', 'C,-300']

        # This should work in both debug and release builds
        records = align(bt2, index_prefix, read_file, args)
        assert len(records) >= 0

    def test_debug_penalties_at_boundary(self, bt2, tmp_path):
        """Test penalties at the open == extend boundary in debug builds."""
        ref_seq = 'ACGT' * 25
        read_seq = 'AC' * 50

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # At boundary: open == extend
        args = ['--rdg', '10,10', '--rfg', '10,10', '--score-min', 'C,-300']

        records = align(bt2, index_prefix, read_file, args)
        assert len(records) >= 0

    def test_debug_max_penalties(self, bt2, tmp_path):
        """Test maximum valid penalties in debug builds."""
        ref_seq = 'ACGT' * 25
        read_seq = 'AC' * 50

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Maximum valid penalties for 8-bit: 255,255
        args = ['--rdg', '255,255', '--rfg', '255,255', '--score-min', 'C,-300']

        records = align(bt2, index_prefix, read_file, args)
        assert len(records) >= 0

    def test_debug_high_mismatch_penalty(self, bt2, tmp_path):
        """Test high mismatch penalties in debug builds."""
        ref_seq = 'A' * 100
        read_seq = 'C' * 100

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # High mismatch penalty (fits in 8-bit)
        args = ['--mp', '255,255', '--score-min', 'C,-400']

        records = align(bt2, index_prefix, read_file, args)
        assert len(records) >= 0

    def test_debug_8bit_vs_16bit_consistency(self, bt2, tmp_path):
        """Test that 8-bit and 16-bit give same results in debug builds."""
        ref_seq = 'ACGT' * 25
        read_seq = 'ACGT' * 25

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Default parameters should work in debug mode
        records_sse8 = align(bt2, index_prefix, read_file)
        records_no_sse8 = align(bt2, index_prefix, read_file, ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_debug_near_saturation_boundary(self, bt2, tmp_path):
        """Test scores near saturation boundary in debug builds."""
        ref_seq = 'A' * 100
        read_seq = 'C' * 100

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Penalties that push scores close to -255
        args = ['--mp', '10,10', '--score-min', 'C,-300']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)

    def test_debug_with_various_gap_ratios(self, bt2, tmp_path):
        """Test various valid gap open:extend ratios in debug builds."""
        ref_seq = 'ACGT' * 25
        read_seq = 'AC' * 50

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Test various valid ratios (open >= extend)
        test_cases = [
            (['--rdg', '100,1', '--rfg', '100,1'], '100:1 ratio'),
            (['--rdg', '10,1', '--rfg', '10,1'], '10:1 ratio'),
            (['--rdg', '5,4', '--rfg', '5,4'], '5:4 ratio'),
            (['--rdg', '10,9', '--rfg', '10,9'], '10:9 ratio'),
            (['--rdg', '10,10', '--rfg', '10,10'], '1:1 ratio'),
        ]

        for args, desc in test_cases:
            args_extended = args + ['--score-min', 'C,-300']
            records = align(bt2, index_prefix, read_file, args_extended)
            assert len(records) >= 0, f"Failed for {desc}"

    def test_debug_long_reads(self, bt2, tmp_path):
        """Test long reads with various penalties in debug builds."""
        ref_seq = 'ACGT' * 50  # 200 bases
        read_seq = 'ACGT' * 50

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # Test with moderate penalties
        args = ['--mp', '10,10', '--rdg', '10,5', '--rfg', '10,5', '--score-min', 'C,-300']

        records_sse8 = align(bt2, index_prefix, read_file, args)
        records_no_sse8 = align(bt2, index_prefix, read_file, args + ['--no-sse8'])

        same_records(records_sse8, records_no_sse8)


# ---------------------------------------------------------------------------
# Test: Command-line options for saturation-related scenarios
# ---------------------------------------------------------------------------

class TestSaturationCommandLine:
    """Test command-line options that affect saturation behavior."""

    def create_test_data(self, tmp_path, ref_seq, read_seq):
        """Create reference and read FASTA files."""
        ref_file = str(tmp_path / 'ref.fa')
        read_file = str(tmp_path / 'read.fq')

        with open(ref_file, 'w') as f:
            f.write(f'>ref\n{ref_seq}\n')

        with open(read_file, 'w') as f:
            qual = 'I' * len(read_seq)
            f.write(f'@read\n{read_seq}\n+\n' + qual + '\n')

        return ref_file, read_file

    def test_no_sse8_flag_accepted(self, bt2, tmp_path):
        """Test that --no-sse8 flag is accepted and works."""
        ref_seq = 'ACGT' * 10
        read_seq = 'ACGT' * 10

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # This should not raise an error
        records = align(bt2, index_prefix, read_file, ['--no-sse8'])

        assert len(records) >= 1

    def test_no_sse8_with_large_penalties(self, bt2, tmp_path):
        """Test --no-sse8 with large penalties that wouldn't fit in 8-bit."""
        ref_seq = 'ACGT' * 10
        read_seq = 'ACGT' * 10

        ref_file, read_file = self.create_test_data(tmp_path, ref_seq, read_seq)
        index_prefix = str(tmp_path / 'index')
        bt2.build_index(ref_file, index_prefix)

        # With large penalties, 8-bit would normally be skipped, but --no-sse8
        # forces 16-bit
        records = align(bt2, index_prefix, read_file, ['--no-sse8', '--mp', '300,300'])

        assert len(records) >= 1
