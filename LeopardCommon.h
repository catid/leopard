/*
    Copyright (c) 2017 Christopher A. Taylor.  All rights reserved.

    Redistribution and use in source and binary forms, with or without
    modification, are permitted provided that the following conditions are met:

    * Redistributions of source code must retain the above copyright notice,
      this list of conditions and the following disclaimer.
    * Redistributions in binary form must reproduce the above copyright notice,
      this list of conditions and the following disclaimer in the documentation
      and/or other materials provided with the distribution.
    * Neither the name of Leopard-RS nor the names of its contributors may be
      used to endorse or promote products derived from this software without
      specific prior written permission.

    THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
    AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
    IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
    ARE DISCLAIMED.  IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
    LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
    CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
    SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
    INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
    CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
    ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
    POSSIBILITY OF SUCH DAMAGE.
*/

#pragma once

// Default-off exact-size Algorithm 4 terminal used by the AVX2 research
// campaign.  The option is deliberately shared here because the scalar field
// wrapper and the isolated ISA translation unit must agree on its ABI.
#ifndef LEO2_EXPERIMENT_LOW_P32_B64_TERMINAL
#define LEO2_EXPERIMENT_LOW_P32_B64_TERMINAL 0
#endif

/*
    TODO:

    Mid-term:
    + Add compile-time selectable XOR-only rowops instead of MULADD
    + Look into 12-bit fields as a performance optimization

    Long-term:
    + Evaluate the error locator polynomial based on fast polynomial interpolations in O(k log^2 k)
    + Look into getting EncodeL working so we can support larger recovery sets
    + Implement the decoder algorithm from {3} based on the Forney algorithm
*/

/*
    FFT Data Layout:

    We pack the data into memory in this order:

    [Recovery Data (Power of Two = M)] [Original Data] [Zero Padding out to 65536]

    For encoding, the placement is implied instead of actual memory layout.
    For decoding, the layout is explicitly used.
*/

/*
    Encoder algorithm:

    The encoder is described in {3}.  Operations are done O(K Log M),
    where K is the original data size, and M is up to twice the
    size of the recovery set.

    Roughly in brief:

        Recovery = FFT( IFFT(Data_0) xor IFFT(Data_1) xor ... )

    It walks the original data M chunks at a time performing the IFFT.
    Each IFFT intermediate result is XORed together into the first M chunks of
    the data layout.  Finally the FFT is performed.

    Encoder optimizations:
    * The first IFFT can be performed directly in the first M chunks.
    * The zero padding can be skipped while performing the final IFFT.
    Unrolling is used in the code to accomplish both these optimizations.
    * The final FFT can be truncated also if recovery set is not a power of 2.
    It is easy to truncate the FFT by ending the inner loop early.
    * The FFT operations can be unrolled two layers at a time so that instead
    of writing the result of the first layer out and reading it back in for
    the second layer, those interactions can happen in registers immediately.
*/

/*
    Decoder algorithm:

    The decoder is described in {1}.  Operations are done O(N Log N), where N is up
    to twice the size of the original data as described below.

    Roughly in brief:

        Original = -ErrLocator * FFT( Derivative( IFFT( ErrLocator * ReceivedData ) ) )


    Precalculations:
    ---------------

    At startup initialization, FFTInitialize() precalculates FWT(L) as
    described by equation (92) in {1}, where L = Log[i] for i = 0..Order,
    Order = 256 or 65536 for FF8/16.  This is stored in the LogWalsh vector.

    It also precalculates the FFT skew factors (s_i) as described by
    equation (28).  This is stored in the FFTSkew vector.

    For memory workspace N data chunks are needed, where N is a power of two
    at or above M + K.  K is the original data size and M is the next power
    of two above the recovery data size.  For example for K = 200 pieces of
    data and 10% redundancy, there are 20 redundant pieces, which rounds up
    to 32 = M.  M + K = 232 pieces, so N rounds up to 256.


    Online calculations:
    -------------------

    At runtime, the error locator polynomial is evaluated using the
    Fast Walsh-Hadamard transform as described in {1} equation (92).

    At runtime the data is explicit laid out in workspace memory like this:
    [Recovery Data (Power of Two = M)] [Original Data (K)] [Zero Padding out to N]

    Data that was lost is replaced with zeroes.
    Data that was received, including recovery data, is multiplied by the error
    locator polynomial as it is copied into the workspace.

    The IFFT is applied to the entire workspace of N chunks.
    Since the IFFT starts with pairs of inputs and doubles in width at each
    iteration, the IFFT is optimized by skipping zero padding at the end until
    it starts mixing with non-zero data.

    The formal derivative is applied to the entire workspace of N chunks.
    This is a massive XOR loop that runs 4 columns in parallel for speed.

    The FFT is applied to the entire workspace of N chunks.
    The FFT is optimized by only performing intermediate calculations required
    to recover lost data.  Since it starts wide and ends up working on adjacent
    pairs, at some point the intermediate results are not needed for data that
    will not be read by the application.  This optimization is implemented by
    the ErrorBitfield class.

    Finally, only recovered data is multiplied by the negative of the
    error locator polynomial as it is copied into the front of the
    workspace for the application to retrieve.
*/

/*
    Finite field arithmetic optimizations:

    For faster finite field multiplication, large tables are precomputed and
    applied during encoding/decoding on 64 bytes of data at a time using
    SSSE3 or AVX2 vector instructions and the ALTMAP approach from Jerasure.

    Addition in this finite field is XOR, and a vectorized memory XOR routine
    is also used.
*/

#include "leopard.h"

#include <stdint.h>
#ifdef _WIN32
#include <malloc.h>
#endif //_WIN32
#include <vector>
#include <atomic>
#include <memory>
#include <mutex>
#include <condition_variable>


// Keep OpenMP-disabled builds warning-clean without relying on compilers to
// silently discard unknown pragmas.  These wrappers expand to the native
// pragma syntax only when the compiler has enabled OpenMP; otherwise they are
// deliberate no-ops and the following loop remains serial.
#if defined(_OPENMP)
    #include <omp.h>
    #if defined(_MSC_VER)
        #define LEO_OPENMP_PARALLEL __pragma(omp parallel)
        #define LEO_OPENMP_FOR_STATIC __pragma(omp for schedule(static))
        #define LEO_OPENMP_PARALLEL_FOR __pragma(omp parallel for)
        #define LEO_OPENMP_PARALLEL_FOR_IF(condition) \
            __pragma(omp parallel for if(condition))
    #else
        #define LEO_OPENMP_PRAGMA_IMPL(value) _Pragma(#value)
        #define LEO_OPENMP_PRAGMA(value) LEO_OPENMP_PRAGMA_IMPL(value)
        #define LEO_OPENMP_PARALLEL \
            LEO_OPENMP_PRAGMA(omp parallel)
        #define LEO_OPENMP_FOR_STATIC \
            LEO_OPENMP_PRAGMA(omp for schedule(static))
        #define LEO_OPENMP_PARALLEL_FOR \
            LEO_OPENMP_PRAGMA(omp parallel for)
        #define LEO_OPENMP_PARALLEL_FOR_IF(condition) \
            LEO_OPENMP_PRAGMA(omp parallel for if(condition))
    #endif
#else
    #define LEO_OPENMP_PARALLEL
    #define LEO_OPENMP_FOR_STATIC
    #define LEO_OPENMP_PARALLEL_FOR
    #define LEO_OPENMP_PARALLEL_FOR_IF(condition)
#endif


//------------------------------------------------------------------------------
// Constants

// Enable 8-bit and 16-bit fields by default.  Manual builds may define either
// NO_LEO_HAS_FF8 or NO_LEO_HAS_FF16; CMake's LEOPARD_ENABLE_GF8 and
// LEOPARD_ENABLE_GF16 options set the same controls target-locally.  Keeping
// the positive LEO_HAS_* definitions here preserves the historical internal
// contract for source files which select a field with #ifdef.
#if !defined(NO_LEO_HAS_FF8)
    #define LEO_HAS_FF8
#endif
#if !defined(NO_LEO_HAS_FF16)
    #define LEO_HAS_FF16
#endif
#if !defined(LEO_HAS_FF8) && !defined(LEO_HAS_FF16)
    #error "Leopard requires at least one finite field"
#endif

// Enable using SIMD instructions.  The LEO2_BACKEND_FORCE_* definitions are
// diagnostic build controls supplied target-locally by CMake.  With none set,
// preserve the historical build exactly.
#if (defined(LEO2_BACKEND_FORCE_SCALAR) + \
     defined(LEO2_BACKEND_FORCE_SSSE3) + \
     defined(LEO2_BACKEND_FORCE_AVX2)) > 1
    #error "Only one Leopard2 diagnostic backend may be forced"
#endif

#if defined(LEO2_BACKEND_FORCE_SCALAR)
    // The portable scalar diagnostic variant enables neither optional ISA.
#elif defined(LEO2_BACKEND_FORCE_SSSE3)
    #define LEO_USE_SSSE3_OPT
#else
    // auto uses an optional ISA only when the compiler invocation already has
    // a suitable ISA boundary.  The default CMake build intentionally does
    // not raise the whole-library target above the platform baseline.
    #define LEO_USE_SSSE3_OPT
    #define LEO_USE_AVX2_OPT
#endif

// Avoid calculating final FFT values in decoder using bitfield
#define LEO_ERROR_BITFIELD_OPT

// Interleave butterfly operations between layer pairs in FFT
#define LEO_INTERLEAVE_BUTTERFLY4_OPT

// Optimize M=1 case
#define LEO_M1_OPT

// Unroll inner loops 4 times
#define LEO_USE_VECTOR4_OPT

// MacOS M1
#if defined(__aarch64__)
  #define LEO_USE_SSE2NEON
  #define LEO_TARGET_MOBILE
#endif

//------------------------------------------------------------------------------
// Debug

// Some bugs only repro in release mode, so this can be helpful
//#define LEO_DEBUG_IN_RELEASE

#if defined(_DEBUG) || defined(DEBUG) || defined(LEO_DEBUG_IN_RELEASE)
    #define LEO_DEBUG
    #ifdef _WIN32
        #define LEO_DEBUG_BREAK __debugbreak()
    #else
        #define LEO_DEBUG_BREAK __builtin_trap()
    #endif
    #define LEO_DEBUG_ASSERT(cond) { if (!(cond)) { LEO_DEBUG_BREAK; } }
#else
    #define LEO_DEBUG_BREAK ;
    #define LEO_DEBUG_ASSERT(cond) ;
#endif


//------------------------------------------------------------------------------
// Windows Header

#ifdef _WIN32
    #define WIN32_LEAN_AND_MEAN

    #ifndef _WINSOCKAPI_
        #define DID_DEFINE_WINSOCKAPI
        #define _WINSOCKAPI_
    #endif
    #ifndef NOMINMAX
        #define NOMINMAX
    #endif
    #ifndef _WIN32_WINNT
        #define _WIN32_WINNT 0x0601 /* Windows 7+ */
    #endif

    #include <windows.h>
#endif

#ifdef DID_DEFINE_WINSOCKAPI
    #undef _WINSOCKAPI_
    #undef DID_DEFINE_WINSOCKAPI
#endif


//------------------------------------------------------------------------------
// Platform/Architecture

#ifdef _MSC_VER
    #include <intrin.h>
#endif

#if defined(ANDROID) || defined(IOS)
    #define LEO_TARGET_MOBILE
#endif // ANDROID

#if !defined(LEO2_DISABLE_SSSE3_CODEGEN) && \
    defined(LEO_USE_SSSE3_OPT) && \
    ((defined(_MSC_VER) && \
      (defined(LEO2_BACKEND_FORCE_SSSE3) || \
       defined(LEO2_BACKEND_FORCE_AVX2))) || \
     (!defined(_MSC_VER) && defined(__SSSE3__)) || \
     defined(LEO_USE_SSE2NEON))
    #define LEO_TRY_SSSE3 /* 128-bit nibble-table multiply */
#endif

#if !defined(LEO2_DISABLE_AVX2_CODEGEN) && defined(LEO_USE_AVX2_OPT) && \
    ((!defined(_MSC_VER) && defined(__AVX2__)) || \
     (defined(_MSC_VER) && defined(LEO2_BACKEND_FORCE_AVX2)))
    #define LEO_TRY_AVX2 /* 256-bit */
    #include <immintrin.h>
    #define LEO_ALIGN_BYTES 32
#else // __AVX2__
    #define LEO_ALIGN_BYTES 16
#endif // __AVX2__

#if !defined(LEO_TARGET_MOBILE)
    // MSVC optional intrinsics are enabled only by forced diagnostic builds.
    #if defined(LEO_TRY_SSSE3)
        #include <tmmintrin.h> // SSSE3: _mm_shuffle_epi8
    #endif
    #include <emmintrin.h> // SSE2
#elif defined(LEO_USE_SSE2NEON)
    #include "sse2neon/sse2neon.h"
#endif // LEO_TARGET_MOBILE

#if defined(HAVE_ARM_NEON_H)
    #include <arm_neon.h>
#endif // HAVE_ARM_NEON_H

#if defined(LEO_TARGET_MOBILE)

    #define LEO_ALIGNED_ACCESSES /* Inputs must be aligned to LEO_ALIGN_BYTES */

# if defined(HAVE_ARM_NEON_H)
    // Compiler-specific 128-bit SIMD register keyword
    #define LEO_M128 uint8x16_t
    #define LEO_TRY_NEON
#elif defined(LEO_USE_SSE2NEON)
    #define LEO_M128 __m128i
#else
    #define LEO_M128 uint64_t
# endif

#else // LEO_TARGET_MOBILE

    // Compiler-specific 128-bit SIMD register keyword
    #define LEO_M128 __m128i

#endif // LEO_TARGET_MOBILE

#ifdef LEO_TRY_AVX2
    // Compiler-specific 256-bit SIMD register keyword
    #define LEO_M256 __m256i
#endif

// Compiler-specific C++11 restrict keyword
#define LEO_RESTRICT __restrict

// Compiler-specific force inline keyword
#ifdef _MSC_VER
    #define LEO_FORCE_INLINE inline __forceinline
#else
    #define LEO_FORCE_INLINE inline __attribute__((always_inline))
#endif

// Compiler-specific alignment keyword
// Note: Alignment only matters for ARM NEON where it should be 16
#ifdef _MSC_VER
    #define LEO_ALIGNED __declspec(align(LEO_ALIGN_BYTES))
#else // _MSC_VER
    #define LEO_ALIGNED __attribute__((aligned(LEO_ALIGN_BYTES)))
#endif // _MSC_VER


namespace leopard {

namespace backend { struct Ops; }


//------------------------------------------------------------------------------
// Runtime CPU Architecture Check

// Initialize CPU architecture flags
void InitializeCPUArch();


#if defined(LEO_TRY_NEON)
# if defined(IOS) && defined(__ARM_NEON__)
    // Does device support NEON?
    static const bool CpuHasNeon = true;
    static const bool CpuHasNeon64 = true;
# else
    // Does device support NEON?
    // Remember to add LOCAL_STATIC_LIBRARIES := cpufeatures
    extern bool CpuHasNeon; // V6 / V7
    extern bool CpuHasNeon64; // 64-bit
# endif
#endif

#if !defined(LEO_TARGET_MOBILE)
# if defined(LEO_TRY_AVX2)
    // Does CPU support AVX2?
    extern bool CpuHasAVX2;
# endif
    // Does CPU support SSSE3?
    extern bool CpuHasSSSE3;
#elif defined(LEO_USE_SSE2NEON)
    extern bool CpuHasSSSE3;
#endif // LEO_TARGET_MOBILE


//------------------------------------------------------------------------------
// Portable Intrinsics

// Returns highest bit index 0..31 where the first non-zero bit is found
// Precondition: x != 0
LEO_FORCE_INLINE unsigned LastNonzeroBit32(unsigned x)
{
#ifdef _MSC_VER
    unsigned long index;
    // Note: Ignoring result because x != 0
    _BitScanReverse(&index, (uint32_t)x);
    return (unsigned)index;
#else
    // Note: Ignoring return value of 0 because x != 0
    static_assert(sizeof(unsigned) == 4, "Assuming 32 bit unsigneds in LastNonzeroBit32");
    return 31 - (unsigned)__builtin_clz(x);
#endif
}

// Returns the next power of two at or above the given value.
// The supported nonzero range is [1, 2^31].  Returns zero when n is zero or
// when the rounded result would not fit in a 32-bit unsigned integer.
LEO_FORCE_INLINE unsigned NextPow2(unsigned n)
{
    static_assert(sizeof(unsigned) == 4, "NextPow2 requires 32 bit unsigneds");
    if (n <= 1)
        return n;
    if (n > 0x80000000U)
        return 0;
    return 1U << (LastNonzeroBit32(n - 1) + 1);
}


//------------------------------------------------------------------------------
// XOR Memory
//
// This works for both 8-bit and 16-bit finite fields

// x[] ^= y[]
static inline bool ShouldOpenMPParallelize(
    uint64_t iterations,
    uint64_t bytes_per_iteration,
    uint64_t min_total_bytes = 262144ULL)
{
#if defined(_OPENMP)
    if (iterations < 2 || bytes_per_iteration == 0)
        return false;
    if (bytes_per_iteration < min_total_bytes &&
        iterations < (min_total_bytes + bytes_per_iteration - 1) /
            bytes_per_iteration)
        return false;
    const int max_threads = omp_get_max_threads();
    if (max_threads <= 1 || omp_in_parallel())
        return false;
    const uint64_t per_thread_floor =
        static_cast<uint64_t>(max_threads) * 16384ULL;
    const uint64_t threshold =
        per_thread_floor > min_total_bytes ? per_thread_floor : min_total_bytes;
    if (bytes_per_iteration < threshold &&
        iterations < (threshold + bytes_per_iteration - 1) /
            bytes_per_iteration)
        return false;
    return true;
#else
    (void)iterations;
    (void)bytes_per_iteration;
    (void)min_total_bytes;
    return false;
#endif
}

void xor_mem(
    void * LEO_RESTRICT x, const void * LEO_RESTRICT y,
    uint64_t bytes);
void xor_mem(
    const backend::Ops& ops,
    void * LEO_RESTRICT x, const void * LEO_RESTRICT y,
    uint64_t bytes);

#ifdef LEO_M1_OPT

// x[] ^= y[] ^ z[]
void xor_mem_2to1(
    void * LEO_RESTRICT x,
    const void * y,
    const void * z,
    uint64_t bytes);
void xor_mem_2to1(
    const backend::Ops& ops,
    void * LEO_RESTRICT x,
    const void * y,
    const void * z,
    uint64_t bytes);

#endif // LEO_M1_OPT

#ifdef LEO_USE_VECTOR4_OPT

// For i = {0, 1, 2, 3}: x_i[] ^= y_i[]
void xor_mem4(
    void * LEO_RESTRICT x_0, const void * LEO_RESTRICT y_0,
    void * LEO_RESTRICT x_1, const void * LEO_RESTRICT y_1,
    void * LEO_RESTRICT x_2, const void * LEO_RESTRICT y_2,
    void * LEO_RESTRICT x_3, const void * LEO_RESTRICT y_3,
    uint64_t bytes);
void xor_mem4(
    const backend::Ops& ops,
    void * LEO_RESTRICT x_0, const void * LEO_RESTRICT y_0,
    void * LEO_RESTRICT x_1, const void * LEO_RESTRICT y_1,
    void * LEO_RESTRICT x_2, const void * LEO_RESTRICT y_2,
    void * LEO_RESTRICT x_3, const void * LEO_RESTRICT y_3,
    uint64_t bytes);

#endif // LEO_USE_VECTOR4_OPT

// x[] ^= y[]
void VectorXOR(
    const uint64_t bytes,
    unsigned count,
    void** x,
    void** y);
void VectorXOR(
    const backend::Ops& ops,
    const uint64_t bytes,
    unsigned count,
    void** x,
    void** y);

// x[] ^= y[] (Multithreaded)
void VectorXOR_Threads(
    const uint64_t bytes,
    unsigned count,
    void** x,
    void** y);
void VectorXOR_Threads(
    const backend::Ops& ops,
    const uint64_t bytes,
    unsigned count,
    void** x,
    void** y);


//------------------------------------------------------------------------------
// XORSummer

class XORSummer
{
public:
    // Set the addition destination and byte count
    LEO_FORCE_INLINE void Initialize(void* dest)
    {
        DestBuffer = dest;
        Waiting = nullptr;
    }

    // Accumulate some source data
    LEO_FORCE_INLINE void Add(const void* src, const uint64_t bytes)
    {
#ifdef LEO_M1_OPT
        if (Waiting)
        {
            xor_mem_2to1(DestBuffer, src, Waiting, bytes);
            Waiting = nullptr;
        }
        else
            Waiting = src;
#else // LEO_M1_OPT
        xor_mem(DestBuffer, src, bytes);
#endif // LEO_M1_OPT
    }

    // Finalize in the destination buffer
    LEO_FORCE_INLINE void Finalize(const uint64_t bytes)
    {
#ifdef LEO_M1_OPT
        if (Waiting)
            xor_mem(DestBuffer, Waiting, bytes);
#endif // LEO_M1_OPT
    }

protected:
    void* DestBuffer;
    const void* Waiting;
};


//------------------------------------------------------------------------------
// SIMD-Safe Aligned Memory Allocations

// Legacy entry points expose a uint64_t byte count, while C library copy/fill
// primitives take size_t.  Keep this predicate parameterized so tests can
// exercise a 32-bit address ceiling on a 64-bit build.
static LEO_FORCE_INLINE bool LegacyBufferBytesValidForAddressLimit(
    uint64_t buffer_bytes,
    uint64_t addressable_limit)
{
    return buffer_bytes != 0 && (buffer_bytes & 63u) == 0 &&
        buffer_bytes <= addressable_limit;
}

static const unsigned kAlignmentBytes = LEO_ALIGN_BYTES;

#if defined(LEO2_ENABLE_TEST_HOOKS)
// One-based deterministic fault injection for the legacy aligned allocator.
// A zero index disables the fault and resets attempt accounting.
void TestSetSIMDSafeAllocationFailure(unsigned allocation_index);
unsigned TestSIMDSafeAllocationAttempts();
bool TestConsumeSIMDSafeAllocationFailure();
#endif

static LEO_FORCE_INLINE uint8_t* SIMDSafeAllocate(size_t size)
{
    if (size > SIZE_MAX - kAlignmentBytes)
        return nullptr;
#if defined(LEO2_ENABLE_TEST_HOOKS)
    if (TestConsumeSIMDSafeAllocationFailure())
        return nullptr;
#endif
    uint8_t* data = (uint8_t*)calloc(1, kAlignmentBytes + size);
    if (!data)
        return nullptr;
    unsigned offset = (unsigned)((uintptr_t)data % kAlignmentBytes);
    data += kAlignmentBytes - offset;
    data[-1] = (uint8_t)offset;
    return data;
}

static LEO_FORCE_INLINE void SIMDSafeFree(void* ptr)
{
    if (!ptr)
        return;
    uint8_t* data = (uint8_t*)ptr;
    unsigned offset = data[-1];
    if (offset >= kAlignmentBytes)
    {
        LEO_DEBUG_BREAK; // Should never happen
        return;
    }
    data -= kAlignmentBytes - offset;
    free(data);
}


} // namespace leopard
