/**
 * test_sse_wrap.cpp
 *
 * Tests sse_wrap.h macros to ensure all architectures (x86 SSE, x86 AVX2,
 * RISC-V RVV, ARM NEON via simde) produce identical results.
 * This directly tests the wrapper layer for SIMD operations.
 */

#include <iostream>
#include <cstdint>
#include <cstring>
#include <random>

#include "sse_wrap.h"
#include "sse_util.h"

// Verify SSERegI is properly sized
static_assert(sizeof(SSERegI) == 16 || sizeof(SSERegI) == 32,
              "SSERegI must be 16 or 32 bytes");

// Determine element counts based on register size
#if NBYTES_PER_REG == 32
// AVX2: 256-bit registers
#define NUM_I16 16
#define NUM_I8 32
#define REG_SUFFIX "AVX2 (256-bit)"
#elif NBYTES_PER_REG == 16
// SSE: 128-bit registers
#define NUM_I16 8
#define NUM_I8 16
#define REG_SUFFIX "SSE (128-bit)"
#else
#error "Unsupported NBYTES_PER_REG"
#endif

// Test SSERegI operations
class SseWrapTest {
private:
        std::mt19937 rng_;
        std::uniform_int_distribution<int16_t> dist_;

        void fill_random(int16_t* arr, size_t count) {
                for (size_t i = 0; i < count; i++) {
                        arr[i] = dist_(rng_);
                }
        }

public:
        SSERegI v1, v2, v3;
        int16_t arr1[NUM_I16];
        int16_t arr2[NUM_I16];

        SseWrapTest() : rng_(std::random_device{}()), dist_(-50, 50) {}

        void init_random() {
                fill_random(arr1, NUM_I16);
                fill_random(arr2, NUM_I16);
                v1 = sse_load_siall(reinterpret_cast<SSERegI*>(arr1));
                v2 = sse_load_siall(reinterpret_cast<SSERegI*>(arr2));
        }

        // Get element i as int16_t (works on all platforms)
        static int16_t get_i16(const SSERegI& v, int i) {
                alignas(16) int16_t buf[NUM_I16];
                SSERegI temp;
                sse_store_siall(&temp, v);
                std::memcpy(buf, &temp, sizeof(SSERegI));
                return buf[i];
        }

        // Get element i as uint8_t (works on all platforms)
        static uint8_t get_u8(const SSERegI& v, int i) {
                alignas(16) uint8_t buf[NUM_I8];
                SSERegI temp;
                sse_store_siall(&temp, v);
                std::memcpy(buf, &temp, sizeof(SSERegI));
                return buf[i];
        }

        // Get element i as uint16_t (works on all platforms)
        static uint16_t get_u16(const SSERegI& v, int i) {
                alignas(16) uint16_t buf[NUM_I16];
                SSERegI temp;
                sse_store_siall(&temp, v);
                std::memcpy(buf, &temp, sizeof(SSERegI));
                return buf[i];
        }

        bool compare(const SSERegI& a, const SSERegI& b) const {
                for (int i = 0; i < NUM_I16; i++) {
                        if (get_i16(a, i) != get_i16(b, i)) {
                                std::cerr << "  Mismatch at index " << i
                                          << ": " << (int)get_i16(a, i) << " != " << (int)get_i16(b, i) << std::endl;
                                return false;
                        }
                }
                return true;
        }

        void dump(const char* label, const SSERegI& v) const {
                std::cout << "  " << label << ": [";
                for (int i = 0; i < NUM_I16; i++) {
                        std::cout << (i ? ", " : "") << (int)get_i16(v, i);
                }
                std::cout << "]" << std::endl;
        }
};

bool test_load_store(SseWrapTest& t) {
        SSERegI stored;
        sse_store_siall(&stored, t.v1);
        SSERegI loaded = sse_load_siall(&stored);
        return t.compare(t.v1, loaded);
}

bool test_setzero(SseWrapTest& t) {
        SSERegI zero = sse_setzero_siall();
        for (int i = 0; i < NUM_I16; i++) {
                if (SseWrapTest::get_i16(zero, i) != 0) {
                        std::cerr << "  setzero: non-zero element at " << i << std::endl;
                        return false;
                }
        }
        return true;
}

bool test_set1_epi16(SseWrapTest& t) {
        int16_t val = t.arr1[0];
        SSERegI vec = sse_set1_epi16(val);
        for (int i = 0; i < NUM_I16; i++) {
                if (SseWrapTest::get_i16(vec, i) != val) {
                        std::cerr << "  set1_epi16: element " << i << " = " << (int)SseWrapTest::get_i16(vec, i)
                                  << ", expected " << (int)val << std::endl;
                        return false;
                }
        }
        return true;
}

bool test_binary_ops(SseWrapTest& t) {
        using G = SseWrapTest;

        // Test adds_epi16: verify (a + b) is computed correctly with saturation
        SSERegI add_result = sse_adds_epi16(t.v1, t.v2);
        for (int i = 0; i < NUM_I16; i++) {
                int16_t a = G::get_i16(t.v1, i);
                int16_t b = G::get_i16(t.v2, i);
                int32_t sum = (int32_t)a + (int32_t)b;
                int16_t expected = (sum > 32767) ? 32767 : ((sum < -32768) ? -32768 : (int16_t)sum);
                int16_t actual = G::get_i16(add_result, i);
                if (actual != expected) {
                        std::cerr << "  adds_epi16[" << i << "]: got " << (int)actual
                                  << ", expected " << (int)expected << " (a=" << (int)a
                                  << ", b=" << (int)b << ")" << std::endl;
                        return false;
                }
        }

        // Test adds_epu8: verify saturating add for unsigned bytes
        SSERegI add_u8_result = sse_adds_epu8(t.v1, t.v2);
        for (int i = 0; i < NUM_I8; i++) {
                uint8_t a = G::get_u8(t.v1, i);
                uint8_t b = G::get_u8(t.v2, i);
                uint16_t sum = (uint16_t)a + (uint16_t)b;
                uint8_t expected = (sum > 255) ? 255 : (uint8_t)sum;
                uint8_t actual = G::get_u8(add_u8_result, i);
                if (actual != expected) {
                        std::cerr << "  adds_epu8[" << i << "]: got " << (int)actual
                                  << ", expected " << (int)expected << std::endl;
                        return false;
                }
        }

        // Test cmpeq_epi16
        SSERegI cmp_eq_result = sse_cmpeq_epi16(t.v1, t.v2);
        for (int i = 0; i < NUM_I16; i++) {
                int16_t a = G::get_i16(t.v1, i);
                int16_t b = G::get_i16(t.v2, i);
                int16_t expected = (a == b) ? -1 : 0;  // cmpeq returns 0xFFFF or 0
                int16_t actual = G::get_i16(cmp_eq_result, i);
                if (actual != expected) {
                        std::cerr << "  cmpeq_epi16[" << i << "]: got " << (int)actual
                                  << ", expected " << (int)expected << std::endl;
                        return false;
                }
        }

        // Test cmpgt_epi16
        SSERegI cmp_gt_result = sse_cmpgt_epi16(t.v1, t.v2);
        for (int i = 0; i < NUM_I16; i++) {
                int16_t a = G::get_i16(t.v1, i);
                int16_t b = G::get_i16(t.v2, i);
                int16_t expected = (a > b) ? -1 : 0;  // cmpgt returns 0xFFFF or 0
                int16_t actual = G::get_i16(cmp_gt_result, i);
                if (actual != expected) {
                        std::cerr << "  cmpgt_epi16[" << i << "]: got " << (int)actual
                                  << ", expected " << (int)expected << std::endl;
                        return false;
                }
        }

        // Test max_epi16
        SSERegI max_result = sse_max_epi16(t.v1, t.v2);
        for (int i = 0; i < NUM_I16; i++) {
                int16_t a = G::get_i16(t.v1, i);
                int16_t b = G::get_i16(t.v2, i);
                int16_t expected = (a > b) ? a : b;
                int16_t actual = G::get_i16(max_result, i);
                if (actual != expected) {
                        std::cerr << "  max_epi16[" << i << "]: got " << (int)actual
                                  << ", expected " << (int)expected << std::endl;
                        return false;
                }
        }

        // Test or_siall
        SSERegI or_result = sse_or_siall(t.v1, t.v2);
        for (int i = 0; i < NUM_I8; i++) {
                uint8_t a = G::get_u8(t.v1, i);
                uint8_t b = G::get_u8(t.v2, i);
                uint8_t expected = a | b;
                uint8_t actual = G::get_u8(or_result, i);
                if (actual != expected) {
                        std::cerr << "  or_siall[" << i << "]: got " << (int)actual
                                  << ", expected " << (int)expected << std::endl;
                        return false;
                }
        }

        return true;
}

bool test_shifts(SseWrapTest& t) {
        using G = SseWrapTest;
        SSERegI shifted;

        // Test slli_epi16
        shifted = sse_slli_epi16(t.v1, 2);
        for (int i = 0; i < NUM_I16; i++) {
                int16_t val = G::get_i16(t.v1, i);
                int16_t expected = val << 2;
                int16_t actual = G::get_i16(shifted, i);
                if (actual != expected) {
                        std::cerr << "  slli_epi16[" << i << "]: got " << (int)actual
                                  << ", expected " << (int)expected << std::endl;
                        return false;
                }
        }

        // Test srli_epi16
        shifted = sse_srli_epi16(t.v1, 2);
        for (int i = 0; i < NUM_I16; i++) {
                uint16_t val = G::get_u16(t.v1, i);
                uint16_t expected = val >> 2;
                uint16_t actual = G::get_u16(shifted, i);
                if (actual != expected) {
                        std::cerr << "  srli_epi16[" << i << "]: got " << (int)actual
                                  << ", expected " << (int)expected << std::endl;
                        return false;
                }
        }

        // Test slli_siall
        shifted = sse_slli_siall(t.v1, 2);
        // This shifts the entire register left by 2 bytes
        for (int i = 0; i < NUM_I8; i++) {
                uint8_t expected = (i >= 2) ? G::get_u8(t.v1, i - 2) : 0;
                uint8_t actual = G::get_u8(shifted, i);
                if (actual != expected) {
                        std::cerr << "  slli_siall[" << i << "]: got " << (int)actual
                                  << ", expected " << (int)expected << std::endl;
                        return false;
                }
        }

        // Test srli_siall
        shifted = sse_srli_siall(t.v1, 2);
        // This shifts the entire register right by 2 bytes
        for (int i = 0; i < NUM_I8; i++) {
                uint8_t expected = (i + 2 < NUM_I8) ? G::get_u8(t.v1, i + 2) : 0;
                uint8_t actual = G::get_u8(shifted, i);
                if (actual != expected) {
                        std::cerr << "  srli_siall[" << i << "]: got " << (int)actual
                                  << ", expected " << (int)expected << std::endl;
                        return false;
                }
        }

        return true;
}

bool test_subs_and_xor(SseWrapTest& t) {
        using G = SseWrapTest;

        // Test subs_epi16
        SSERegI sub_result = sse_subs_epi16(t.v1, t.v2);
        for (int i = 0; i < NUM_I16; i++) {
                int16_t a = G::get_i16(t.v1, i);
                int16_t b = G::get_i16(t.v2, i);
                int32_t diff = (int32_t)a - (int32_t)b;
                int16_t expected = (diff > 32767) ? 32767 : ((diff < -32768) ? -32768 : (int16_t)diff);
                int16_t actual = G::get_i16(sub_result, i);
                if (actual != expected) {
                        std::cerr << "  subs_epi16[" << i << "]: got " << (int)actual
                                  << ", expected " << (int)expected << std::endl;
                        return false;
                }
        }

        // Test subs_epu8
        SSERegI sub_u8_result = sse_subs_epu8(t.v1, t.v2);
        for (int i = 0; i < NUM_I8; i++) {
                uint8_t a = G::get_u8(t.v1, i);
                uint8_t b = G::get_u8(t.v2, i);
                int16_t diff = (int16_t)a - (int16_t)b;
                uint8_t expected = (diff < 0) ? 0 : (uint8_t)diff;
                uint8_t actual = G::get_u8(sub_u8_result, i);
                if (actual != expected) {
                        std::cerr << "  subs_epu8[" << i << "]: got " << (int)actual
                                  << ", expected " << (int)expected << std::endl;
                        return false;
                }
        }

        // Test xor_siall
        SSERegI xor_result = sse_xor_siall(t.v1, t.v2);
        for (int i = 0; i < NUM_I8; i++) {
                uint8_t a = G::get_u8(t.v1, i);
                uint8_t b = G::get_u8(t.v2, i);
                uint8_t expected = a ^ b;
                uint8_t actual = G::get_u8(xor_result, i);
                if (actual != expected) {
                        std::cerr << "  xor_siall[" << i << "]: got " << (int)actual
                                  << ", expected " << (int)expected << std::endl;
                        return false;
                }
        }

        return true;
}

bool test_extract_insert(SseWrapTest& t) {
        using G = SseWrapTest;
        // Test extract/insert with compile-time constant indices
        // Note: _mm_extract_epi16 and _mm_insert_epi16 require constant indices
        const int idx = 0;
        int16_t extracted = sse_extract_epi16(t.v1, idx);
        int16_t expected = G::get_i16(t.v1, idx);
        if (extracted != expected) {
                std::cerr << "  extract_epi16[0]: got " << (int)extracted
                          << ", expected " << (int)expected << std::endl;
                return false;
        }

        int16_t new_val = t.arr2[0];
        SSERegI inserted = sse_insert_epi16(t.v1, new_val, idx);
        extracted = sse_extract_epi16(inserted, idx);
        if (extracted != new_val) {
                std::cerr << "  insert_epi16[0]: got " << (int)extracted
                          << ", expected " << (int)new_val << std::endl;
                return false;
        }

        // Verify all other elements are unchanged
        for (int i = 1; i < NUM_I16; i++) {
                int16_t orig = G::get_i16(t.v1, i);
                int16_t ins = G::get_i16(inserted, i);
                if (orig != ins) {
                        std::cerr << "  insert_epi16 changed element " << i << std::endl;
                        return false;
                }
        }

        return true;
}

bool test_array_operations() {
        const size_t size = 10;
        EList_sse list;
        list.resize(size);
        for (size_t i = 0; i < size; i++) {
                SSERegI vec = sse_set1_epi16(static_cast<int16_t>(i));
                list[i] = vec;
        }
        for (size_t i = 0; i < size; i++) {
                int16_t val = sse_extract_epi16(list[i], 0);
                if (val != static_cast<int16_t>(i)) {
                        std::cerr << "  Array test failed at index " << i << std::endl;
                        return false;
                }
        }
        return true;
}

bool test_all_ops_consistency(SseWrapTest& t) {
        // Test that operations are consistent with each other
        // For example: (a + b) - b == a
        SSERegI a_plus_b = sse_adds_epi16(t.v1, t.v2);
        SSERegI result = sse_subs_epi16(a_plus_b, t.v2);

        // Compare with original v1
        return t.compare(t.v1, result);
}

bool test_max_consistency(SseWrapTest& t) {
        SSERegI max1 = sse_max_epi16(t.v1, t.v2);
        SSERegI max2 = sse_max_epi16(t.v2, t.v1);
        return t.compare(max1, max2);
}

int main() {
        std::cout << "sse_wrap.h Test Suite (" << REG_SUFFIX << ")" << std::endl;
        std::cout << "=====================" << std::endl << std::endl;

        int passed = 0;
        int failed = 0;
        const int NUM_REPS = 50;

        for (int r = 0; r < NUM_REPS; r++) {
                SseWrapTest t;
                t.init_random();

                if (test_load_store(t)) passed++; else { std::cerr << "FAIL: load/store" << std::endl; failed++; }
                if (test_setzero(t)) passed++; else { std::cerr << "FAIL: setzero" << std::endl; failed++; }
                if (test_set1_epi16(t)) passed++; else { std::cerr << "FAIL: set1_epi16" << std::endl; failed++; }
                if (test_binary_ops(t)) passed++; else { std::cerr << "FAIL: binary ops" << std::endl; failed++; }
                if (test_shifts(t)) passed++; else { std::cerr << "FAIL: shifts" << std::endl; failed++; }
                if (test_subs_and_xor(t)) passed++; else { std::cerr << "FAIL: subs_and_xor" << std::endl; failed++; }
                if (test_extract_insert(t)) passed++; else { std::cerr << "FAIL: extract/insert" << std::endl; failed++; }
                if (test_all_ops_consistency(t)) passed++; else { std::cerr << "FAIL: consistency" << std::endl; failed++; }
                if (test_max_consistency(t)) passed++; else { std::cerr << "FAIL: max consistency" << std::endl; failed++; }
        }

        if (test_array_operations()) passed++; else { std::cerr << "FAIL: array operations" << std::endl; failed++; }

        std::cout << std::endl;
        std::cout << "Results: " << passed << " passed, " << failed
                  << " failed out of " << (passed + failed) << " tests" << std::endl;

        std::cout << std::endl;
        std::cout << "Constants check:" << std::endl;
        std::cout << "  NBYTES_PER_REG = " << NBYTES_PER_REG << std::endl;
        std::cout << "  BYTES_LOG2_PER_REG = " << BYTES_LOG2_PER_REG << std::endl;
        std::cout << "  SSE_MASK_ALL = 0x" << std::hex << SSE_MASK_ALL << std::dec << std::endl;
        std::cout << "  sizeof(SSERegI) = " << sizeof(SSERegI) << std::endl;
        std::cout << "  alignof(SSERegI) = " << alignof(SSERegI) << std::endl;
        std::cout << "  NUM_I16 = " << NUM_I16 << std::endl;
        std::cout << "  NUM_I8 = " << NUM_I8 << std::endl;

        return (failed > 0) ? 1 : 0;
}
