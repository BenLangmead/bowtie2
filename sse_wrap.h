/*
 * Copyright 2011, Ben Langmead <langmea@cs.jhu.edu>
 *
 * This file is part of Bowtie 2.
 *
 * Bowtie 2 is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Bowtie 2 is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with Bowtie 2.  If not, see <http://www.gnu.org/licenses/>.
 */

/*
 * sse_wrap.h
 *
 * Routines to wrap Streaming SIMD Extensions (SSE) emmintrin.h
 * for an Intel x86 CPU and SIMD Everywhere (simde) for other CPUs.
 */

#ifndef SSE_WRAP_H_
#define SSE_WRAP_H_

#ifdef SSE_AVX2
#include <immintrin.h>
#define NBYTES_PER_REG 32
#define BYTES_LOG2_PER_REG 5
#define SSE_MASK_ALL ((int) 0xffffffff)

typedef __m256i SSERegI;
#define sse_adds_epi16(x, y) _mm256_adds_epi16(x, y)
#define sse_adds_epu8(x, y) _mm256_adds_epu8(x, y)
#define sse_cmpeq_epi16(x, y) _mm256_cmpeq_epi16(x, y)
#define sse_cmpeq_epi8(x, y) _mm256_cmpeq_epi8(x, y)
#define sse_cmpgt_epi16(x, y) _mm256_cmpgt_epi16(x, y)
#define sse_cmpgt_epi8(x, y) _mm256_cmpgt_epi8(x, y)
#define sse_cmplt_epi16(x, y) _mm256_cmpgt_epi16(y,x)
#define sse_extract_epi16(x, y) _mm256_extract_epi16(x, y)
#define sse_insert_epi16(x, y, z) _mm256_insert_epi16(x, y, z)
#define sse_load_siall(x) _mm256_load_si256(x)
#define sse_max_epi16(x, y) _mm256_max_epi16(x, y)
#define sse_max_epu8(x, y) _mm256_max_epu8(x, y)
#define sse_movemask_epi8(x) _mm256_movemask_epi8(x)
#define sse_or_siall(x, y) _mm256_or_si256(x, y)
#define sse_setzero_siall() _mm256_setzero_si256()
#define sse_slli_epi16(x, y) _mm256_slli_epi16(x, y)
#define sse_srli_epi16(x, y) _mm256_srli_epi16(x, y)
#define sse_srli_epu8(x, y) _mm256_srli_epu8(x, y)
#define sse_store_siall(x, y) _mm256_store_si256(x, y)
#define sse_subs_epi16(x, y) _mm256_subs_epi16(x, y)
#define sse_subs_epu8(x, y) _mm256_subs_epu8(x, y)
#define sse_xor_siall(x, y) _mm256_xor_si256(x, y)
#define sse_set1_epi16(x) _mm256_set1_epi16(x)
#define sse_is_zero_siall(x) _mm256_testz_si256(x, x)

/* AVX2 does not have a native 256-bit shift instruction */
/* Note only works for y<=16, which is OK for this code */
#define sse_slli_siall(x, y) \
	_mm256_alignr_epi8(x, _mm256_permute2x128_si256(x, x, _MM_SHUFFLE(0, 0, 2, 0)), 16-y)

#define sse_srli_siall(x, y) \
	_mm256_alignr_epi8(_mm256_permute2x128_si256(x, x, _MM_SHUFFLE(2, 0, 0, 1)), x, y)

/* we can avoid one instruction, when y==16 */
#define sse_slli_siall_16(x) \
	_mm256_permute2x128_si256(x, x, _MM_SHUFFLE(0, 0, 2, 0))

#define sse_srli_siall_16(x) \
	_mm256_permute2x128_si256(x, x, _MM_SHUFFLE(2, 0, 0, 1))

/* this operates on the 2x 128-bit lanes independenty */
#define sse_slli_si128(x, y) _mm256_slli_si256(x, y)
#define sse_srli_si128(x, y) _mm256_srli_si256(x, y)

/* compute the max val of a vector */
#define sse_max_score_i16(inval, outval) { \
		SSERegI vlmax = inval; \
		SSERegI vltmp = sse_srli_siall(vlmax, 16); \
		vlmax = sse_max_epi16(vlmax, vltmp); \
		/* we use only 128-bit hers, use the fast version */ \
		vltmp = sse_srli_si128(vlmax, 8); \
		vlmax = sse_max_epi16(vlmax, vltmp); \
		vltmp = sse_srli_si128(vlmax, 4); \
		vlmax = sse_max_epi16(vlmax, vltmp); \
		vltmp = sse_srli_si128(vlmax, 2); \
		vlmax = sse_max_epi16(vlmax, vltmp); \
		outval = sse_extract_epi16(vlmax, 0); \
}

#define sse_max_score_u8(inval, outval) { \
		SSERegI vlmax = inval; \
		SSERegI vltmp = sse_srli_siall(vlmax, 16); \
		vlmax = sse_max_epu8(vlmax, vltmp); \
		/* we use only 128-bit hers, use the fast version */ \
		vltmp = sse_srli_si128(vlmax, 8); \
		vlmax = sse_max_epu8(vlmax, vltmp); \
		vltmp = sse_srli_si128(vlmax, 4); \
		vlmax = sse_max_epu8(vlmax, vltmp); \
		vltmp = sse_srli_si128(vlmax, 2); \
		vlmax = sse_max_epu8(vlmax, vltmp); \
		vltmp = sse_srli_si128(vlmax, 1); \
		vlmax = sse_max_epu8(vlmax, vltmp); \
		outval = sse_extract_epi16(vlmax, 0); \
		outval = outval & 0x00ff; \
}


#else /* no SSE_AVX2 */

#if defined(__aarch64__) || defined(__s390x__) || defined(__powerpc__)
#include "simde/x86/sse2.h"
#elif defined(RISCV)
#include "sse2rvv/sse2rvv.h"
#else
#include <emmintrin.h>
#endif

#define NBYTES_PER_REG 16
#define BYTES_LOG2_PER_REG 4
#define SSE_MASK_ALL 0xffff

#if defined(__aarch64__) || defined(__s390x__) || defined(__powerpc__)
typedef simde__m128i SSERegI;
#define sse_adds_epi16(x, y) simde_mm_adds_epi16(x, y)
#define sse_adds_epu8(x, y) simde_mm_adds_epu8(x, y)
#define sse_cmpeq_epi16(x, y) simde_mm_cmpeq_epi16(x, y)
#define sse_cmpeq_epi8(x, y) simde_mm_cmpeq_epi8(x, y)
#define sse_cmpgt_epi16(x, y) simde_mm_cmpgt_epi16(x, y)
#define sse_cmpgt_epi8(x, y) simde_mm_cmpgt_epi8(x, y)
#define sse_cmplt_epi16(x, y) simde_mm_cmplt_epi16(x, y)
#define sse_cmplt_epu8(x, y) simde_mm_cmplt_epu8(x, y)
#define sse_extract_epi16(x, y) simde_mm_extract_epi16(x, y)
#define sse_insert_epi16(x, y, z) simde_mm_insert_epi16(x, y, z)
#define sse_load_siall(x) simde_mm_load_si128(x)
#define sse_max_epi16(x, y) simde_mm_max_epi16(x, y)
#define sse_max_epu8(x, y) simde_mm_max_epu8(x, y)
#define sse_movemask_epi8(x) simde_mm_movemask_epi8(x)
#define sse_or_siall(x, y) simde_mm_or_si128(x, y)
#define sse_setzero_siall() simde_mm_setzero_si128()
#define sse_slli_epi16(x, y) simde_mm_slli_epi16(x, y)
#define sse_slli_siall(x, y) simde_mm_slli_si128(x, y)
#define sse_srli_epi16(x, y) simde_mm_srli_epi16(x, y)
#define sse_srli_epu8(x, y) simde_mm_srli_epu8(x, y)
#define sse_srli_siall(x, y) simde_mm_srli_si128(x, y)
#define sse_store_siall(x, y) simde_mm_store_si128(x, y)
#define sse_subs_epi16(x, y) simde_mm_subs_epi16(x, y)
#define sse_subs_epu8(x, y) simde_mm_subs_epu8(x, y)
#define sse_xor_siall(x, y) simde_mm_xor_si128(x, y)
#define sse_set1_epi16(x) simde_mm_set1_epi16(x)
#if defined(__aarch64__)
#define sse_is_zero_siall(x) (vmaxvq_u8(simde__m128i_to_neon_u8(x)) == 0)
#else
#define sse_is_zero_siall(x) \
	(simde_mm_movemask_epi8(simde_mm_cmpeq_epi8(x, simde_mm_setzero_si128())) == 0xffff)
#endif
#elif defined(RISCV)
// For RISC-V, __m128i (vint32m1_t) is a vector register type that cannot
// be a struct member. We use a raw storage type and need to use _mm_store_si128
// to store vector register results into memory.
typedef union __attribute__((aligned(16))) {
  int32_t i32[4];
  int16_t i16[8];
  int8_t i8[16];
  uint32_t u32[4];
  uint16_t u16[8];
  uint8_t u8[16];
} SSERegI;

// Helper to load from SSERegI to __m128i
#define _sse_rv_load(src) (*(__m128i const*)&(src))

// Helper to store __m128i to SSERegI
#define _sse_rv_store(dest, expr) \
  do { __m128i _tmp = (expr); _mm_store_si128((__m128i*)&(dest), _tmp); } while(0)

// For operations: copy args to lvalues, then operate
#define sse_adds_epi16(x, y) \
  ({ SSERegI _rx = (x); SSERegI _ry = (y); SSERegI _r; \
     _sse_rv_store(_r, _mm_adds_epi16(_sse_rv_load(_rx), _sse_rv_load(_ry))); _r; })
#define sse_adds_epu8(x, y) \
  ({ SSERegI _rx = (x); SSERegI _ry = (y); SSERegI _r; \
     _sse_rv_store(_r, _mm_adds_epu8(_sse_rv_load(_rx), _sse_rv_load(_ry))); _r; })
#define sse_cmpeq_epi16(x, y) \
  ({ SSERegI _rx = (x); SSERegI _ry = (y); SSERegI _r; \
     _sse_rv_store(_r, _mm_cmpeq_epi16(_sse_rv_load(_rx), _sse_rv_load(_ry))); _r; })
#define sse_cmpeq_epi8(x, y) \
  ({ SSERegI _rx = (x); SSERegI _ry = (y); SSERegI _r; \
     _sse_rv_store(_r, _mm_cmpeq_epi8(_sse_rv_load(_rx), _sse_rv_load(_ry))); _r; })
#define sse_cmpgt_epi16(x, y) \
  ({ SSERegI _rx = (x); SSERegI _ry = (y); SSERegI _r; \
     _sse_rv_store(_r, _mm_cmpgt_epi16(_sse_rv_load(_rx), _sse_rv_load(_ry))); _r; })
#define sse_cmpgt_epi8(x, y) \
  ({ SSERegI _rx = (x); SSERegI _ry = (y); SSERegI _r; \
     _sse_rv_store(_r, _mm_cmpgt_epi8(_sse_rv_load(_rx), _sse_rv_load(_ry))); _r; })
#define sse_cmplt_epi16(x, y) \
  ({ SSERegI _rx = (x); SSERegI _ry = (y); SSERegI _r; \
     _sse_rv_store(_r, _mm_cmplt_epi16(_sse_rv_load(_rx), _sse_rv_load(_ry))); _r; })
#define sse_cmplt_epu8(x, y) \
  ({ SSERegI _rx = (x); SSERegI _ry = (y); SSERegI _r; \
     _sse_rv_store(_r, _mm_cmplt_epu8(_sse_rv_load(_rx), _sse_rv_load(_ry))); _r; })
#define sse_extract_epi16(x, y) _mm_extract_epi16(_sse_rv_load(x), y)
#define sse_insert_epi16(x, y, z) \
  ({ SSERegI _rx = (x); SSERegI _r; \
     _sse_rv_store(_r, _mm_insert_epi16(_sse_rv_load(_rx), y, z)); _r; })
#define sse_load_siall(x) \
  ({ SSERegI _r; _sse_rv_store(_r, _mm_load_si128((__m128i const*)(x))); _r; })
#define sse_max_epi16(x, y) \
  ({ SSERegI _rx = (x); SSERegI _ry = (y); SSERegI _r; \
     _sse_rv_store(_r, _mm_max_epi16(_sse_rv_load(_rx), _sse_rv_load(_ry))); _r; })
#define sse_max_epu8(x, y) \
  ({ SSERegI _rx = (x); SSERegI _ry = (y); SSERegI _r; \
     _sse_rv_store(_r, _mm_max_epu8(_sse_rv_load(_rx), _sse_rv_load(_ry))); _r; })
#define sse_movemask_epi8(x) _mm_movemask_epi8(_sse_rv_load(x))
#define sse_or_siall(x, y) \
  ({ SSERegI _rx = (x); SSERegI _ry = (y); SSERegI _r; \
     _sse_rv_store(_r, _mm_or_si128(_sse_rv_load(_rx), _sse_rv_load(_ry))); _r; })
#define sse_setzero_siall() (SSERegI){.i32 = {0, 0, 0, 0}}
#define sse_slli_epi16(x, y) \
  ({ SSERegI _rx = (x); SSERegI _r; \
     _sse_rv_store(_r, _mm_slli_epi16(_sse_rv_load(_rx), y)); _r; })
#define sse_slli_siall(x, y) \
  ({ SSERegI _rx = (x); SSERegI _r; \
     _sse_rv_store(_r, _mm_slli_si128(_sse_rv_load(_rx), y)); _r; })
#define sse_srli_epi16(x, y) \
  ({ SSERegI _rx = (x); SSERegI _r; \
     _sse_rv_store(_r, _mm_srli_epi16(_sse_rv_load(_rx), y)); _r; })
#define sse_srli_epu8(x, y) \
  ({ SSERegI _rx = (x); SSERegI _r; \
     _sse_rv_store(_r, _mm_srli_epu8(_sse_rv_load(_rx), y)); _r; })
#define sse_srli_siall(x, y) \
  ({ SSERegI _rx = (x); SSERegI _r; \
     _sse_rv_store(_r, _mm_srli_si128(_sse_rv_load(_rx), y)); _r; })
#define sse_store_siall(x, y) _mm_store_si128((__m128i*)(x), _sse_rv_load(y))
#define sse_subs_epi16(x, y) \
  ({ SSERegI _rx = (x); SSERegI _ry = (y); SSERegI _r; \
     _sse_rv_store(_r, _mm_subs_epi16(_sse_rv_load(_rx), _sse_rv_load(_ry))); _r; })
#define sse_subs_epu8(x, y) \
  ({ SSERegI _rx = (x); SSERegI _ry = (y); SSERegI _r; \
     _sse_rv_store(_r, _mm_subs_epu8(_sse_rv_load(_rx), _sse_rv_load(_ry))); _r; })
#define sse_xor_siall(x, y) \
  ({ SSERegI _rx = (x); SSERegI _ry = (y); SSERegI _r; \
     _sse_rv_store(_r, _mm_xor_si128(_sse_rv_load(_rx), _sse_rv_load(_ry))); _r; })
#define sse_set1_epi16(x) \
  ({ SSERegI _r; \
     _sse_rv_store(_r, _mm_set1_epi16((x))); _r; })
#else
typedef __m128i SSERegI;
#define sse_adds_epi16(x, y) _mm_adds_epi16(x, y)
#define sse_adds_epu8(x, y) _mm_adds_epu8(x, y)
#define sse_cmpeq_epi16(x, y) _mm_cmpeq_epi16(x, y)
#define sse_cmpeq_epi8(x, y) _mm_cmpeq_epi8(x, y)
#define sse_cmpgt_epi16(x, y) _mm_cmpgt_epi16(x, y)
#define sse_cmpgt_epi8(x, y) _mm_cmpgt_epi8(x, y)
#define sse_cmplt_epi16(x, y) _mm_cmplt_epi16(x, y)
#define sse_cmplt_epu8(x, y) _mm_cmplt_epu8(x, y)
#define sse_extract_epi16(x, y) _mm_extract_epi16(x, y)
#define sse_insert_epi16(x, y, z) _mm_insert_epi16(x, y, z)
#define sse_load_siall(x) _mm_load_si128(x)
#define sse_max_epi16(x, y) _mm_max_epi16(x, y)
#define sse_max_epu8(x, y) _mm_max_epu8(x, y)
#define sse_movemask_epi8(x) _mm_movemask_epi8(x)
#define sse_or_siall(x, y) _mm_or_si128(x, y)
#define sse_setzero_siall() _mm_setzero_si128()
#define sse_slli_epi16(x, y) _mm_slli_epi16(x, y)
#define sse_slli_siall(x, y) _mm_slli_si128(x, y)
#define sse_srli_epi16(x, y) _mm_srli_epi16(x, y)
#define sse_srli_epu8(x, y) _mm_srli_epu8(x, y)
#define sse_srli_siall(x, y) _mm_srli_si128(x, y)
#define sse_store_siall(x, y) _mm_store_si128(x, y)
#define sse_subs_epi16(x, y) _mm_subs_epi16(x, y)
#define sse_subs_epu8(x, y) _mm_subs_epu8(x, y)
#define sse_xor_siall(x, y) _mm_xor_si128(x, y)
#define sse_set1_epi16(x) _mm_set1_epi16(x)
#define sse_is_zero_siall(x) \
	(_mm_movemask_epi8(_mm_cmpeq_epi8(x, _mm_setzero_si128())) == 0xffff)

#endif

/* compute the max val of a vector */
#define sse_max_score_i16(inval, outval) { \
		SSERegI vlmax = inval; \
		SSERegI vltmp = sse_srli_siall(vlmax, 8); \
		vlmax = sse_max_epi16(vlmax, vltmp); \
		vltmp = sse_srli_siall(vlmax, 4); \
		vlmax = sse_max_epi16(vlmax, vltmp); \
		vltmp = sse_srli_siall(vlmax, 2); \
		vlmax = sse_max_epi16(vlmax, vltmp); \
		outval = sse_extract_epi16(vlmax, 0); \
}

#define sse_max_score_u8(inval, outval) { \
		SSERegI vlmax = inval; \
		SSERegI vltmp = sse_srli_siall(vlmax, 8); \
		vlmax = sse_max_epu8(vlmax, vltmp); \
		vltmp = sse_srli_siall(vlmax, 4); \
		vlmax = sse_max_epu8(vlmax, vltmp); \
		vltmp = sse_srli_siall(vlmax, 2); \
		vlmax = sse_max_epu8(vlmax, vltmp); \
		vltmp = sse_srli_siall(vlmax, 1); \
		vlmax = sse_max_epu8(vlmax, vltmp); \
		outval = sse_extract_epi16(vlmax, 0); \
		outval = outval & 0x00ff; \
}

#endif /* SSE_AVX2 */

/* Fill all elements in outval with inval */
/* opt version will check for special ivals that can use shortcuts */
#define sse_fill_i16(inval, outval) outval=sse_set1_epi16(inval)

#define sse_fill_i16_opt(inval, outval) { \
	if (inval==0xffff) outval = sse_cmpeq_epi16(outval, outval); \
	else if (inval==0) outval = sse_xor_siall(outval, outval); \
	else sse_fill_i16(inval, outval); \
}

#define sse_fill_u8(inval, outval) {\
	int invalloc = inval; \
	int dup = (invalloc << 8) | (invalloc & 0x00ff); \
	sse_fill_i16(dup, outval); \
}

#define sse_fill_u8_opt(inval, outval) {\
	if (inval==0xff) outval = sse_cmpeq_epi16(outval, outval); \
	else if (inval==0) outval = sse_xor_siall(outval, outval); \
	else sse_fill_u8(inval, outval); \
}

/* Set the low element with invl, all others to 0 */
#define sse_set_low_i16(inval, outval) { \
	outval = sse_setzero_siall(); \
	outval = sse_insert_epi16(outval, inval, 0); \
}

#define sse_set_low_u8(inval, outval) { \
	outval = sse_setzero_siall(); \
	outval = sse_insert_epi16(outval, inval, 0); \
}

#endif /* SSE_WRAP_H_ */
