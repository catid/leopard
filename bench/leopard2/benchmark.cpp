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

#include "leopard.h"
#include "leopard2.h"
#include "Leopard2Direct.h"
#include "Leopard2Dispatch.h"
#if defined(LEO2_BENCHMARK_SOURCE_ATTESTATION)
#if !defined(LEO2_BENCHMARK_SOURCE_ATTESTATION_HEADER)
#error "source-attested benchmark requires its exact generated header path"
#endif
#include LEO2_BENCHMARK_SOURCE_ATTESTATION_HEADER
#if !defined(LEO2_BENCHMARK_SOURCE_COMMIT) || \
    !defined(LEO2_BENCHMARK_SOURCE_TREE) || \
    !defined(LEO2_BENCHMARK_SOURCE_TRACKED_DIRTY)
#error "source-attested benchmark requires commit, tree, and dirty definitions"
#endif
#endif
#if defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION)
#include "LeopardFF8.h"
#include "LeopardFF16.h"
#endif

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#if defined(_MSC_VER)
#include <malloc.h>
#endif

namespace {

#define LEO2_STRINGIZE_DETAIL(value) #value
#define LEO2_STRINGIZE(value) LEO2_STRINGIZE_DETAIL(value)

static void AlignedFree(void* pointer)
{
#if defined(_MSC_VER)
    _aligned_free(pointer);
#else
    free(pointer);
#endif
}

static void* AlignedAllocate(size_t alignment, size_t bytes)
{
#if defined(_MSC_VER)
    return _aligned_malloc(bytes, alignment);
#else
    void* pointer = NULL;
    return posix_memalign(&pointer, alignment, bytes) == 0 ? pointer : NULL;
#endif
}

struct Options
{
    uint32_t k;
    uint32_t r;
    leo2_profile profile;
    leo2_field field;
    leo2_backend backend;
    uint64_t bytes;
    uint32_t losses;
    size_t batch;
    size_t reuse;
    size_t iterations;
    size_t warmup;
    uint32_t threads;
    uint64_t seed;
    bool force_generic_decode;
    bool force_specialized_decode;
    bool force_tiled_decode;
    bool force_materialized_decode;
    bool skip_legacy;
    bool retain_samples;
    bool report_decode_path;
    bool report_direct_executor;
    bool attest_source;
    bool measure_one_shot_encode;
    bool measure_one_shot_decode;
    int one_shot_plan_setup_mode;
    int low_p32_b64_terminal_mode;
    int low_p128_b64_terminal_mode;
    int low_p16_partial_direct_output_mode;
    int gf8_avx2_walsh_locator_mode;
    int small_dual_regular_fallback_mode;
    int r1_small_reduction_mode;
    int r1_fixed_avx2_mode;
    int k8r3r4_t4_terminal_mode;
    int balanced_b64_terminal_mode;
    int k65r65_b64_packed_terminal_mode;
    int k65r65_b64_avx512_gfni_mode;
    int k65r65_t128_avx512_gfni_mode;
    int k16r16_b64_avx512_gfni_mode;
    int auto_gf16_gfni_encode_mode;
    int k62r8_b64_fused_mode;
    int k66r16_b64_tail_mode;
    int high_t16_prepared_terminal_mode;
    int high_t8_two_block_b64_terminal_mode;
    int high_t8_two_block_b256_terminal_mode;
    int high_t8_two_block_b1024_terminal_mode;
    bool disable_t8_full_parity_terminal;
    bool disable_k16r8_b256_terminal;
    bool disable_k9r5_b256_terminal;
    bool disable_k9r5_b1024_terminal;
    bool disable_k9r6r8_b256_terminal;
#if LEO2_EXPERIMENT_HIGH_T16_Q2_B64_FUSED
    bool disable_high_t16_q2_b64_fused;
#endif
#if defined(LEO2_BENCHMARK_PREVALIDATED_BATCH)
    bool disable_high_t4_binding;
    bool prevalidated_binding;
#endif
#if defined(LEO2_HIGH_LOW_DUALITY_ATTRIBUTION)
    bool force_translated_low;
    bool force_native_high;
#endif
#if defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION)
    enum HighEvaluatorMode
    {
        HighEvaluatorUnset,
        HighEvaluatorNoCopy,
        HighEvaluatorCopyFallback
    } high_evaluator_mode;
#endif
    std::string output;

    Options()
        : k(240)
        , r(16)
        , profile(LEO2_PROFILE_AUTO)
        , field(LEO2_FIELD_AUTO)
        , backend(LEO2_BACKEND_AUTO)
        , bytes(65536)
        , losses(1)
        , batch(1)
        , reuse(8)
        , iterations(9)
        , warmup(2)
        , threads(1)
        , seed(1)
        , force_generic_decode(false)
        , force_specialized_decode(false)
        , force_tiled_decode(false)
        , force_materialized_decode(false)
        , skip_legacy(false)
        , retain_samples(false)
        , report_decode_path(false)
        , report_direct_executor(false)
        , attest_source(false)
        , measure_one_shot_encode(false)
        , measure_one_shot_decode(false)
        , one_shot_plan_setup_mode(-1)
        , low_p32_b64_terminal_mode(-1)
        , low_p128_b64_terminal_mode(-1)
        , low_p16_partial_direct_output_mode(-1)
        , gf8_avx2_walsh_locator_mode(-1)
        , small_dual_regular_fallback_mode(-1)
        , r1_small_reduction_mode(-1)
        , r1_fixed_avx2_mode(-1)
        , k8r3r4_t4_terminal_mode(-1)
        , balanced_b64_terminal_mode(-1)
        , k65r65_b64_packed_terminal_mode(-1)
        , k65r65_b64_avx512_gfni_mode(-1)
        , k65r65_t128_avx512_gfni_mode(-1)
        , k16r16_b64_avx512_gfni_mode(-1)
        , auto_gf16_gfni_encode_mode(-1)
        , k62r8_b64_fused_mode(-1)
        , k66r16_b64_tail_mode(-1)
        , high_t16_prepared_terminal_mode(-1)
        , high_t8_two_block_b64_terminal_mode(-1)
        , high_t8_two_block_b256_terminal_mode(-1)
        , high_t8_two_block_b1024_terminal_mode(-1)
        , disable_t8_full_parity_terminal(false)
        , disable_k16r8_b256_terminal(false)
        , disable_k9r5_b256_terminal(false)
        , disable_k9r5_b1024_terminal(false)
        , disable_k9r6r8_b256_terminal(false)
#if LEO2_EXPERIMENT_HIGH_T16_Q2_B64_FUSED
        , disable_high_t16_q2_b64_fused(false)
#endif
#if defined(LEO2_BENCHMARK_PREVALIDATED_BATCH)
        , disable_high_t4_binding(false)
        , prevalidated_binding(false)
#endif
#if defined(LEO2_HIGH_LOW_DUALITY_ATTRIBUTION)
        , force_translated_low(false)
        , force_native_high(false)
#endif
#if defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION)
        , high_evaluator_mode(HighEvaluatorUnset)
#endif
        , output("-")
    {}
};

class XorShift64
{
public:
    explicit XorShift64(uint64_t seed)
        : state_(seed ? seed : UINT64_C(0x9e3779b97f4a7c15))
    {}

    uint64_t Next()
    {
        uint64_t value = state_;
        value ^= value << 13;
        value ^= value >> 7;
        value ^= value << 17;
        state_ = value;
        return value;
    }

private:
    uint64_t state_;
};

class AlignedBuffer
{
public:
    AlignedBuffer()
        : data_(NULL)
        , size_(0)
    {}

    explicit AlignedBuffer(size_t bytes)
        : data_(NULL)
        , size_(0)
    {
        Reset(bytes);
    }

    ~AlignedBuffer()
    {
        AlignedFree(data_);
    }

    void Reset(size_t bytes)
    {
        AlignedFree(data_);
        data_ = NULL;
        size_ = 0;
        if (bytes == 0)
            return;
        const size_t alignment = std::max<size_t>(64, leo2_scratch_alignment());
        data_ = AlignedAllocate(alignment, bytes);
        if (!data_)
            throw std::bad_alloc();
        size_ = bytes;
        memset(data_, 0, bytes);
    }

    void* data() { return data_; }
    const void* data() const { return data_; }
    uint8_t* bytes() { return static_cast<uint8_t*>(data_); }
    const uint8_t* bytes() const { return static_cast<const uint8_t*>(data_); }
    size_t size() const { return size_; }

private:
    AlignedBuffer(const AlignedBuffer&);
    AlignedBuffer& operator=(const AlignedBuffer&);

    void* data_;
    size_t size_;
};

struct Stripe
{
    AlignedBuffer original_storage;
    AlignedBuffer recovery_storage;
    AlignedBuffer restored_storage;
    AlignedBuffer encode_scratch;
    AlignedBuffer decode_scratch;
    AlignedBuffer one_shot_decode_scratch;
    std::vector<const void*> original;
    std::vector<const void*> received_original;
    std::vector<void*> recovery_output;
    std::vector<const void*> received_recovery;
    std::vector<void*> restored;
};

struct LegacyStripe
{
    AlignedBuffer encode_storage;
    AlignedBuffer decode_storage;
    std::vector<void*> encode_work;
    std::vector<void*> decode_work;
    std::vector<const void*> received_original;
    std::vector<const void*> received_recovery;
};

struct Summary
{
    double median_us;
    double mad_us;
    double minimum_us;
    double maximum_us;
    std::vector<double> samples_us;
};

static void Fail(const std::string& message)
{
    throw std::runtime_error(message);
}

static void RequireLeo2(leo2_result result, const char* operation)
{
    if (result != LEO2_SUCCESS)
    {
        std::ostringstream stream;
        stream << operation << " failed: " << leo2_result_string(result)
               << " (" << static_cast<int>(result) << ')';
        Fail(stream.str());
    }
}

static size_t CheckedSize(uint64_t count, uint64_t bytes, const char* what)
{
    if (count != 0 && bytes > std::numeric_limits<size_t>::max() / count)
        Fail(std::string(what) + " size overflow");
    return static_cast<size_t>(count * bytes);
}

static uint64_t ParseUnsigned(const std::string& text, const char* option)
{
    if (text.empty() || text[0] == '-')
        Fail(std::string("invalid value for ") + option + ": " + text);
    errno = 0;
    char* end = NULL;
    const unsigned long long value = strtoull(text.c_str(), &end, 10);
    if (errno == ERANGE || end == text.c_str() || *end != '\0')
        Fail(std::string("invalid value for ") + option + ": " + text);
    return static_cast<uint64_t>(value);
}

static uint32_t ParseUint32(const std::string& text, const char* option)
{
    const uint64_t value = ParseUnsigned(text, option);
    if (value > std::numeric_limits<uint32_t>::max())
        Fail(std::string("value for ") + option + " exceeds uint32");
    return static_cast<uint32_t>(value);
}

static size_t ParseSize(const std::string& text, const char* option)
{
    const uint64_t value = ParseUnsigned(text, option);
    if (value > std::numeric_limits<size_t>::max())
        Fail(std::string("value for ") + option + " exceeds size_t");
    return static_cast<size_t>(value);
}

static uint64_t ParseBytes(const std::string& text)
{
    size_t digit_count = 0;
    while (digit_count < text.size() && text[digit_count] >= '0' && text[digit_count] <= '9')
        ++digit_count;
    if (digit_count == 0)
        Fail("invalid value for --bytes: " + text);
    const uint64_t base = ParseUnsigned(text.substr(0, digit_count), "--bytes");
    std::string suffix = text.substr(digit_count);
    std::transform(suffix.begin(), suffix.end(), suffix.begin(),
        [](unsigned char character) { return static_cast<char>(std::tolower(character)); });
    uint64_t multiplier = 1;
    if (suffix.empty() || suffix == "b")
        multiplier = 1;
    else if (suffix == "k" || suffix == "kb")
        multiplier = UINT64_C(1000);
    else if (suffix == "m" || suffix == "mb")
        multiplier = UINT64_C(1000000);
    else if (suffix == "g" || suffix == "gb")
        multiplier = UINT64_C(1000000000);
    else if (suffix == "ki" || suffix == "kib")
        multiplier = UINT64_C(1024);
    else if (suffix == "mi" || suffix == "mib")
        multiplier = UINT64_C(1024) * 1024;
    else if (suffix == "gi" || suffix == "gib")
        multiplier = UINT64_C(1024) * 1024 * 1024;
    else
        Fail("invalid suffix for --bytes: " + suffix);
    if (base > std::numeric_limits<uint64_t>::max() / multiplier)
        Fail("--bytes overflows uint64");
    return base * multiplier;
}

static leo2_profile ParseProfile(const std::string& text)
{
    if (text == "auto") return LEO2_PROFILE_AUTO;
    if (text == "high" || text == "legacy-high") return LEO2_PROFILE_LEGACY_HIGH_V1;
    if (text == "low") return LEO2_PROFILE_LOW_V1;
    if (text == "exact") return LEO2_PROFILE_EXACT_EXPERIMENTAL_V1;
    Fail("invalid --profile: " + text);
    return LEO2_PROFILE_AUTO;
}

static leo2_field ParseField(const std::string& text)
{
    if (text == "auto") return LEO2_FIELD_AUTO;
    if (text == "gf8") return LEO2_FIELD_GF8;
    if (text == "gf16") return LEO2_FIELD_GF16;
    Fail("invalid --field: " + text);
    return LEO2_FIELD_AUTO;
}

static leo2_backend ParseBackend(const std::string& text)
{
    if (text == "auto") return LEO2_BACKEND_AUTO;
    if (text == "scalar") return LEO2_BACKEND_SCALAR;
    if (text == "ssse3") return LEO2_BACKEND_SSSE3;
    if (text == "avx2") return LEO2_BACKEND_AVX2;
    if (text == "avx512" || text == "avx512vl")
        return LEO2_BACKEND_AVX512;
    if (text == "gfni" || text == "avx2-gfni")
        return LEO2_BACKEND_GFNI;
    if (text == "neon") return LEO2_BACKEND_NEON;
    Fail("invalid --backend: " + text);
    return LEO2_BACKEND_AUTO;
}

static const char* NeedValue(int argc, char** argv, int& index)
{
    if (++index >= argc)
        Fail(std::string("missing value after ") + argv[index - 1]);
    return argv[index];
}

static void Usage(std::ostream& output, const char* program)
{
    output
        << "Usage: " << program << " [options]\n"
        << "  --k N                 Original shard count (default 240)\n"
        << "  --r N                 Recovery shard count (default 16)\n"
        << "  --profile NAME        auto, high, low, exact (default auto)\n"
        << "  --field NAME          auto, gf8, gf16 (default auto)\n"
        << "  --backend NAME        auto, scalar, ssse3, avx2, avx512, gfni,\n"
        << "                        neon\n"
        << "  --bytes N[KiB|MiB]    Bytes per shard (default 64KiB)\n"
        << "  --loss N              Missing original shards (default 1)\n"
        << "  --batch N             Independent stripes per call (default 1)\n"
        << "  --reuse N             Calls per timing sample (default 8)\n"
        << "  --iterations N        Timing samples (default 9)\n"
        << "  --warmup N            Untimed calls (default 2)\n"
        << "  --threads N           Context thread count (default 1)\n"
        << "  --seed N              Deterministic seed (default 1)\n"
        << "  --force-generic       Use the retained O(N log N) decoder\n"
        << "  --force-specialized   Use the profile-specific transform decoder\n"
        << "  --force-tiled         Use the side-sized specialized kernel\n"
        << "  --force-materialized  Use the retained N-slot specialized kernel\n"
        << "  --skip-legacy         Do not run the in-tree legacy comparison\n"
        << "  --retain-samples      Emit raw timing samples (base schema v2; later\n"
        << "                         diagnostic schemas take precedence)\n"
        << "  --report-decode-path  Emit selected-path metadata (base schema v3; later\n"
        << "                         diagnostic schemas take precedence)\n"
        << "  --measure-one-shot-encode\n"
        << "                         Also time the public leo2_encode entry point\n"
        << "  --measure-one-shot-decode\n"
        << "                         Time the public one-shot decode wrapper using schema v9\n"
        << "  --one-shot-plan-setup-mode 0|1|2|3\n"
        << "                         Attribution-only: time internal transform-plan setup and\n"
        << "                         execution (not public one-shot dispatch) using schema v15\n"
        << "  --low-p32-b64-terminal-mode 0|1\n"
         << "                         Attribution-only: mature or fused exact P32 terminal\n"
         << "                         in identical executable text using schema v18\n"
        << "  --low-p128-b64-terminal-mode 0|1\n"
         << "                         Attribution-only: mature or generated exact P128 terminal\n"
         << "                         in identical executable text using schema v20\n"
        << "  --low-p16-partial-direct-output-mode 0|1\n"
         << "                         Attribution-only: mature scatter or direct partial output\n"
         << "                         in identical executable text using schema v21\n"
        << "  --gf8-avx2-walsh-locator-mode 0|1\n"
        << "                         Attribution-only: disable or enable the dense setup kernel\n"
        << "                         within one-shot setup mode 3 using schema v16\n"
        << "  --small-dual-regular-fallback-mode 0|1\n"
        << "                         Attribution-only: pruned or regular small-dual transform\n"
        << "                         in identical executable text using schema v27\n"
        << "  --r1-small-reduction-mode 0|1\n"
        << "                         Attribution-only: snapshot the small R=1 AVX2 policy\n"
        << "  --r1-fixed-avx2-mode 0|1\n"
        << "                         Attribution-only: disable or enable the fixed-size\n"
        << "                         R=1 AVX2 reducer in identical executable text\n"
        << "                         using schema v23; off-region K/byte cells are\n"
        << "                         admitted as inert selector controls\n"
        << "  --k8r3r4-t4-terminal-mode 0|1\n"
        << "                         Attribution-only: disable or enable the terminal\n"
        << "  --balanced-b64-terminal-mode 0|1\n"
        << "                         Attribution-only: mature or packed balanced path\n"
        << "                         in identical executable text using schema v22\n"
        << "  --k65r65-b64-packed-terminal-mode 0|1\n"
        << "                         Attribution-only: mature or packed exact K65/R65/B64\n"
        << "                         path in identical executable text using schema v31\n"
        << "  --k65r65-b64-avx512-gfni-mode 0|1\n"
        << "                         Attribution-only: mature packed execution or the\n"
        << "                         AUTO-only AVX-512/GFNI leaf using schema v32\n"
        << "  --k65r65-t128-avx512-gfni-mode 0|1\n"
        << "                         Attribution-only: mature execution or the exact\n"
        << "                         larger-shard T128 GFNI leaf using schema v33\n"
        << "  --k16r16-b64-avx512-gfni-mode 0|1\n"
        << "                         Attribution-only: mature packed execution or the\n"
        << "                         exact K16/R16/B64 GFNI leaf using schema v34\n"
        << "  --auto-gf16-gfni-encode-mode 0|1\n"
        << "                         Attribution-only: keep the AUTO GF16 encode route\n"
        << "                         disabled or enable it using schema v35\n"
        << "  --k62r8-b64-fused-mode 0|1\n"
        << "                         Attribution-only: mature or fused exact K62/R8/B64\n"
        << "                         arithmetic in identical text using schema v29\n"
        << "  --k66r16-b64-tail-mode 0|1\n"
        << "                         Attribution-only: mature or fused exact K66/R16/B64\n"
        << "                         second-tail arithmetic using schema v30\n"
        << "  --high-t8-two-block-b64-terminal-mode 0|1\n"
        << "                         Attribution-only: mature or packed two-block T8 B64\n"
        << "                         path in identical executable text using schema v25\n"
        << "  --high-t8-two-block-b256-terminal-mode 0|1\n"
        << "                         Attribution-only: mature or packed two-block T8 B256\n"
        << "                         path in identical executable text using schema v26\n"
        << "  --high-t8-two-block-b1024-terminal-mode 0|1\n"
        << "                         Attribution-only: ordinary or packed exact-neighbor T8 B1024\n"
        << "                         path in identical executable text using schema v28\n"
        << "  --disable-t8-full-parity-terminal\n"
        << "                         Attribution-only: retain the prior ordinary encode path\n"
        << "  --disable-k16r8-b256-terminal\n"
        << "                         Attribution-only: retain the prior ordinary encode path\n"
        << "  --disable-k9r5-b256-terminal\n"
        << "                         Attribution-only: retain the prior ordinary encode path\n"
        << "  --disable-k9r5-b1024-terminal\n"
        << "                         Attribution-only: retain the prior 1-KiB encode path\n"
        << "  --disable-k9r6r8-b256-terminal\n"
        << "                         Attribution-only: retain the prior path using schema v10\n"
#if LEO2_EXPERIMENT_HIGH_T16_Q2_B64_FUSED
        << "  --disable-high-t16-q2-b64-fused\n"
        << "                         Attribution-only: disable fused B1..64/256 encode paths\n"
#endif
#if !defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION) && \
    !defined(LEO2_HIGH_LOW_DUALITY_ATTRIBUTION)
        << "  --report-direct-executor\n"
        << "                         Add direct loop-order metadata using schema v6\n"
#endif
#if defined(LEO2_BENCHMARK_SOURCE_ATTESTATION)
        << "  --attest-source       Embed committed source identity using schema v5\n"
#endif
#if defined(LEO2_BENCHMARK_PREVALIDATED_BATCH)
        << "  --disable-high-t4-binding\n"
        << "                         Attribution-only: retain the prior T=4 path\n"
        << "  --prevalidated-binding\n"
        << "                         Attribute R=1 fixed-AVX2 execution through reusable\n"
        << "                         prevalidated encode/decode bindings; setup remains separate\n"
#endif
#if defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION)
        << "  --high-evaluator-mode NAME\n"
        << "                         Attribution-only: no-copy or copy-fallback\n"
#endif
#if defined(LEO2_HIGH_LOW_DUALITY_ATTRIBUTION)
        << "  --force-translated-low\n"
        << "                         Attribution-only: run high wire through Algorithm 4\n"
        << "  --force-native-high\n"
        << "                         Attribution-only: run high wire through Algorithm 5\n"
#endif
        << "  --json PATH           JSON output path, or - for stdout\n"
        << "  --help                 Show this message\n";
}

static bool IsK65R65T128AVX512GFNITargetBytes(uint64_t bytes);

static Options ParseOptions(int argc, char** argv)
{
    Options options;
    for (int i = 1; i < argc; ++i)
    {
        const std::string argument(argv[i]);
        if (argument == "--help" || argument == "-h")
        {
            Usage(std::cout, argv[0]);
            exit(0);
        }
        else if (argument == "--k") options.k = ParseUint32(NeedValue(argc, argv, i), "--k");
        else if (argument == "--r") options.r = ParseUint32(NeedValue(argc, argv, i), "--r");
        else if (argument == "--profile") options.profile = ParseProfile(NeedValue(argc, argv, i));
        else if (argument == "--field") options.field = ParseField(NeedValue(argc, argv, i));
        else if (argument == "--backend") options.backend = ParseBackend(NeedValue(argc, argv, i));
        else if (argument == "--bytes") options.bytes = ParseBytes(NeedValue(argc, argv, i));
        else if (argument == "--loss" || argument == "--losses") options.losses = ParseUint32(NeedValue(argc, argv, i), "--loss");
        else if (argument == "--batch") options.batch = ParseSize(NeedValue(argc, argv, i), "--batch");
        else if (argument == "--reuse") options.reuse = ParseSize(NeedValue(argc, argv, i), "--reuse");
        else if (argument == "--iterations") options.iterations = ParseSize(NeedValue(argc, argv, i), "--iterations");
        else if (argument == "--warmup") options.warmup = ParseSize(NeedValue(argc, argv, i), "--warmup");
        else if (argument == "--threads" || argument == "--thread-count") options.threads = ParseUint32(NeedValue(argc, argv, i), "--threads");
        else if (argument == "--seed") options.seed = ParseUnsigned(NeedValue(argc, argv, i), "--seed");
        else if (argument == "--force-generic") options.force_generic_decode = true;
        else if (argument == "--force-specialized") options.force_specialized_decode = true;
        else if (argument == "--force-tiled") options.force_tiled_decode = true;
        else if (argument == "--force-materialized") options.force_materialized_decode = true;
        else if (argument == "--skip-legacy") options.skip_legacy = true;
        else if (argument == "--retain-samples") options.retain_samples = true;
        else if (argument == "--report-decode-path") options.report_decode_path = true;
        else if (argument == "--measure-one-shot-encode")
            options.measure_one_shot_encode = true;
        else if (argument == "--measure-one-shot-decode")
            options.measure_one_shot_decode = true;
        else if (argument == "--one-shot-plan-setup-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.one_shot_plan_setup_mode = 0;
            else if (mode == "1")
                options.one_shot_plan_setup_mode = 1;
            else if (mode == "2")
                options.one_shot_plan_setup_mode = 2;
            else if (mode == "3")
                options.one_shot_plan_setup_mode = 3;
            else
                Fail("--one-shot-plan-setup-mode must be 0, 1, 2, or 3");
        }
        else if (argument == "--low-p32-b64-terminal-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.low_p32_b64_terminal_mode = 0;
            else if (mode == "1")
                options.low_p32_b64_terminal_mode = 1;
            else
                Fail("--low-p32-b64-terminal-mode must be exactly 0 or 1");
        }
        else if (argument == "--low-p128-b64-terminal-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.low_p128_b64_terminal_mode = 0;
            else if (mode == "1")
                options.low_p128_b64_terminal_mode = 1;
            else
                Fail("--low-p128-b64-terminal-mode must be exactly 0 or 1");
        }
        else if (argument == "--low-p16-partial-direct-output-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.low_p16_partial_direct_output_mode = 0;
            else if (mode == "1")
                options.low_p16_partial_direct_output_mode = 1;
            else
                Fail("--low-p16-partial-direct-output-mode must be exactly 0 or 1");
        }
        else if (argument == "--gf8-avx2-walsh-locator-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.gf8_avx2_walsh_locator_mode = 0;
            else if (mode == "1")
                options.gf8_avx2_walsh_locator_mode = 1;
            else
                Fail("--gf8-avx2-walsh-locator-mode must be exactly 0 or 1");
        }
        else if (argument == "--small-dual-regular-fallback-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.small_dual_regular_fallback_mode = 0;
            else if (mode == "1")
                options.small_dual_regular_fallback_mode = 1;
            else
            {
                Fail("--small-dual-regular-fallback-mode must be exactly "
                     "0 or 1");
            }
        }
        else if (argument == "--r1-small-reduction-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.r1_small_reduction_mode = 0;
            else if (mode == "1")
                options.r1_small_reduction_mode = 1;
            else
                Fail("--r1-small-reduction-mode must be exactly 0 or 1");
        }
        else if (argument == "--r1-fixed-avx2-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.r1_fixed_avx2_mode = 0;
            else if (mode == "1")
                options.r1_fixed_avx2_mode = 1;
            else
                Fail("--r1-fixed-avx2-mode must be exactly 0 or 1");
        }
        else if (argument == "--k8r3r4-t4-terminal-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.k8r3r4_t4_terminal_mode = 0;
            else if (mode == "1")
                options.k8r3r4_t4_terminal_mode = 1;
            else
                Fail("--k8r3r4-t4-terminal-mode must be exactly 0 or 1");
        }
        else if (argument == "--balanced-b64-terminal-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.balanced_b64_terminal_mode = 0;
            else if (mode == "1")
                options.balanced_b64_terminal_mode = 1;
            else
                Fail("--balanced-b64-terminal-mode must be exactly 0 or 1");
        }
        else if (argument == "--k65r65-b64-packed-terminal-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.k65r65_b64_packed_terminal_mode = 0;
            else if (mode == "1")
                options.k65r65_b64_packed_terminal_mode = 1;
            else
            {
                Fail("--k65r65-b64-packed-terminal-mode must be exactly "
                     "0 or 1");
            }
        }
        else if (argument == "--k65r65-b64-avx512-gfni-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.k65r65_b64_avx512_gfni_mode = 0;
            else if (mode == "1")
                options.k65r65_b64_avx512_gfni_mode = 1;
            else
            {
                Fail("--k65r65-b64-avx512-gfni-mode must be exactly "
                     "0 or 1");
            }
        }
        else if (argument == "--k65r65-t128-avx512-gfni-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.k65r65_t128_avx512_gfni_mode = 0;
            else if (mode == "1")
                options.k65r65_t128_avx512_gfni_mode = 1;
            else
            {
                Fail("--k65r65-t128-avx512-gfni-mode must be exactly "
                     "0 or 1");
            }
        }
        else if (argument == "--k16r16-b64-avx512-gfni-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.k16r16_b64_avx512_gfni_mode = 0;
            else if (mode == "1")
                options.k16r16_b64_avx512_gfni_mode = 1;
            else
            {
                Fail("--k16r16-b64-avx512-gfni-mode must be exactly "
                     "0 or 1");
            }
        }
        else if (argument == "--auto-gf16-gfni-encode-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.auto_gf16_gfni_encode_mode = 0;
            else if (mode == "1")
                options.auto_gf16_gfni_encode_mode = 1;
            else
            {
                Fail("--auto-gf16-gfni-encode-mode must be exactly 0 or 1");
            }
        }
        else if (argument == "--k62r8-b64-fused-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.k62r8_b64_fused_mode = 0;
            else if (mode == "1")
                options.k62r8_b64_fused_mode = 1;
            else
                Fail("--k62r8-b64-fused-mode must be exactly 0 or 1");
        }
        else if (argument == "--k66r16-b64-tail-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.k66r16_b64_tail_mode = 0;
            else if (mode == "1")
                options.k66r16_b64_tail_mode = 1;
            else
                Fail("--k66r16-b64-tail-mode must be exactly 0 or 1");
        }
        else if (argument == "--high-t16-prepared-terminal-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.high_t16_prepared_terminal_mode = 0;
            else if (mode == "1")
                options.high_t16_prepared_terminal_mode = 1;
            else
                Fail("--high-t16-prepared-terminal-mode must be exactly 0 or 1");
        }
        else if (argument == "--high-t8-two-block-b64-terminal-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.high_t8_two_block_b64_terminal_mode = 0;
            else if (mode == "1")
                options.high_t8_two_block_b64_terminal_mode = 1;
            else
            {
                Fail("--high-t8-two-block-b64-terminal-mode must be "
                     "exactly 0 or 1");
            }
        }
        else if (argument == "--high-t8-two-block-b256-terminal-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.high_t8_two_block_b256_terminal_mode = 0;
            else if (mode == "1")
                options.high_t8_two_block_b256_terminal_mode = 1;
            else
            {
                Fail("--high-t8-two-block-b256-terminal-mode must be "
                     "exactly 0 or 1");
            }
        }
        else if (argument == "--high-t8-two-block-b1024-terminal-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "0")
                options.high_t8_two_block_b1024_terminal_mode = 0;
            else if (mode == "1")
                options.high_t8_two_block_b1024_terminal_mode = 1;
            else
            {
                Fail("--high-t8-two-block-b1024-terminal-mode must be "
                     "exactly 0 or 1");
            }
        }
        else if (argument == "--disable-t8-full-parity-terminal")
            options.disable_t8_full_parity_terminal = true;
        else if (argument == "--disable-k16r8-b256-terminal")
            options.disable_k16r8_b256_terminal = true;
        else if (argument == "--disable-k9r5-b256-terminal")
            options.disable_k9r5_b256_terminal = true;
        else if (argument == "--disable-k9r5-b1024-terminal")
            options.disable_k9r5_b1024_terminal = true;
        else if (argument == "--disable-k9r6r8-b256-terminal")
            options.disable_k9r6r8_b256_terminal = true;
#if LEO2_EXPERIMENT_HIGH_T16_Q2_B64_FUSED
        else if (argument == "--disable-high-t16-q2-b64-fused")
            options.disable_high_t16_q2_b64_fused = true;
#endif
        else if (argument == "--report-direct-executor")
        {
#if defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION) || \
    defined(LEO2_HIGH_LOW_DUALITY_ATTRIBUTION)
            Fail("--report-direct-executor is unavailable in the "
                 "attribution benchmark");
#else
            options.report_direct_executor = true;
            options.report_decode_path = true;
#endif
        }
#if defined(LEO2_BENCHMARK_SOURCE_ATTESTATION)
        else if (argument == "--attest-source") options.attest_source = true;
#endif
#if defined(LEO2_BENCHMARK_PREVALIDATED_BATCH)
        else if (argument == "--disable-high-t4-binding")
            options.disable_high_t4_binding = true;
        else if (argument == "--prevalidated-binding")
            options.prevalidated_binding = true;
#endif
#if defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION)
        else if (argument == "--high-evaluator-mode")
        {
            const std::string mode = NeedValue(argc, argv, i);
            if (mode == "no-copy")
                options.high_evaluator_mode = Options::HighEvaluatorNoCopy;
            else if (mode == "copy-fallback")
                options.high_evaluator_mode = Options::HighEvaluatorCopyFallback;
            else
                Fail("invalid --high-evaluator-mode: " + mode);
        }
#endif
#if defined(LEO2_HIGH_LOW_DUALITY_ATTRIBUTION)
        else if (argument == "--force-translated-low")
            options.force_translated_low = true;
        else if (argument == "--force-native-high")
            options.force_native_high = true;
#endif
        else if (argument == "--json" || argument == "--output") options.output = NeedValue(argc, argv, i);
        else Fail("unknown argument: " + argument);
    }

    if (options.measure_one_shot_decode &&
        (options.report_decode_path || options.report_direct_executor ||
         (options.attest_source &&
          options.low_p32_b64_terminal_mode < 0 &&
          options.low_p128_b64_terminal_mode < 0)))
    {
        Fail("--measure-one-shot-decode currently uses a standalone schema "
             "and cannot be combined with path attestation or unrelated "
             "source-attestation modes");
    }
    if (options.k == 0 || options.r == 0)
        Fail("--k and --r must be positive and fit in uint32");
    if (options.bytes == 0 || options.bytes > std::numeric_limits<size_t>::max())
        Fail("--bytes must be positive and fit in size_t");
    if (options.batch == 0 || options.reuse == 0 || options.iterations == 0 || options.threads == 0)
        Fail("--batch, --reuse, --iterations, and --threads must be positive");
    if (options.losses > options.k)
        Fail("--loss cannot exceed K");
    if (options.losses > options.r)
        Fail("--loss cannot exceed R when only transmitted recovery shards are used");
    const bool auto_gf16_gfni_encode_identity_admitted =
        (options.profile == LEO2_PROFILE_LEGACY_HIGH_V1 &&
         options.field == LEO2_FIELD_GF16 &&
         (options.backend == LEO2_BACKEND_AUTO ||
          options.backend == LEO2_BACKEND_AVX2 ||
          options.backend == LEO2_BACKEND_GFNI)) ||
        (options.profile == LEO2_PROFILE_LOW_V1 &&
         options.field == LEO2_FIELD_GF16 &&
         options.backend == LEO2_BACKEND_AUTO) ||
        (options.profile == LEO2_PROFILE_LEGACY_HIGH_V1 &&
         options.field == LEO2_FIELD_GF8 &&
         options.backend == LEO2_BACKEND_AUTO);
    if (options.auto_gf16_gfni_encode_mode >= 0 &&
        (options.batch != 1 || options.threads != 1 ||
         !auto_gf16_gfni_encode_identity_admitted ||
         !options.skip_legacy || !options.retain_samples ||
         !options.measure_one_shot_encode))
    {
        Fail("--auto-gf16-gfni-encode-mode requires an admitted target or "
             "inert identity, batch=1, one thread, --skip-legacy, "
             "--retain-samples, and --measure-one-shot-encode");
    }
    if (options.auto_gf16_gfni_encode_mode >= 0 &&
        (options.force_generic_decode || options.force_specialized_decode ||
         options.force_tiled_decode || options.force_materialized_decode ||
         options.report_decode_path || options.report_direct_executor ||
         options.measure_one_shot_decode ||
         options.one_shot_plan_setup_mode >= 0 ||
         options.low_p32_b64_terminal_mode >= 0 ||
         options.low_p128_b64_terminal_mode >= 0 ||
         options.low_p16_partial_direct_output_mode >= 0 ||
         options.gf8_avx2_walsh_locator_mode >= 0 ||
         options.small_dual_regular_fallback_mode >= 0 ||
         options.r1_small_reduction_mode >= 0 ||
         options.r1_fixed_avx2_mode >= 0 ||
         options.k8r3r4_t4_terminal_mode >= 0 ||
         options.balanced_b64_terminal_mode >= 0 ||
         options.k65r65_b64_packed_terminal_mode >= 0 ||
         options.k65r65_b64_avx512_gfni_mode >= 0 ||
         options.k65r65_t128_avx512_gfni_mode >= 0 ||
         options.k16r16_b64_avx512_gfni_mode >= 0 ||
         options.k62r8_b64_fused_mode >= 0 ||
         options.k66r16_b64_tail_mode >= 0 ||
         options.high_t16_prepared_terminal_mode >= 0 ||
         options.high_t8_two_block_b64_terminal_mode >= 0 ||
         options.high_t8_two_block_b256_terminal_mode >= 0 ||
         options.high_t8_two_block_b1024_terminal_mode >= 0 ||
         options.disable_t8_full_parity_terminal ||
         options.disable_k16r8_b256_terminal ||
         options.disable_k9r5_b256_terminal ||
         options.disable_k9r5_b1024_terminal ||
         options.disable_k9r6r8_b256_terminal
#if LEO2_EXPERIMENT_HIGH_T16_Q2_B64_FUSED
         || options.disable_high_t16_q2_b64_fused
#endif
         ))
    {
        Fail("--auto-gf16-gfni-encode-mode cannot be combined with "
             "another diagnostic mode, terminal-disable control, or decode-"
             "path override");
    }
    if (options.k65r65_b64_packed_terminal_mode >= 0 &&
        options.k65r65_b64_avx512_gfni_mode >= 0)
    {
        Fail("K65/R65/B64 diagnostic modes are mutually exclusive");
    }
    if (options.k65r65_t128_avx512_gfni_mode >= 0 &&
        (options.k65r65_b64_packed_terminal_mode >= 0 ||
         options.k65r65_b64_avx512_gfni_mode >= 0))
    {
        Fail("K65/R65/T128 diagnostic mode is mutually exclusive with "
             "the B64 diagnostic modes");
    }
    if (options.k16r16_b64_avx512_gfni_mode >= 0 &&
        (options.force_generic_decode || options.force_specialized_decode ||
         options.force_tiled_decode || options.force_materialized_decode ||
         options.report_decode_path || options.report_direct_executor ||
         options.measure_one_shot_decode ||
         options.one_shot_plan_setup_mode >= 0 ||
         options.low_p32_b64_terminal_mode >= 0 ||
         options.low_p128_b64_terminal_mode >= 0 ||
         options.low_p16_partial_direct_output_mode >= 0 ||
         options.gf8_avx2_walsh_locator_mode >= 0 ||
         options.small_dual_regular_fallback_mode >= 0 ||
         options.r1_small_reduction_mode >= 0 ||
         options.r1_fixed_avx2_mode >= 0 ||
         options.k8r3r4_t4_terminal_mode >= 0 ||
         options.balanced_b64_terminal_mode >= 0 ||
         options.k65r65_b64_packed_terminal_mode >= 0 ||
         options.k65r65_b64_avx512_gfni_mode >= 0 ||
         options.k65r65_t128_avx512_gfni_mode >= 0 ||
         options.k62r8_b64_fused_mode >= 0 ||
         options.k66r16_b64_tail_mode >= 0 ||
         options.high_t16_prepared_terminal_mode >= 0 ||
         options.high_t8_two_block_b64_terminal_mode >= 0 ||
         options.high_t8_two_block_b256_terminal_mode >= 0 ||
         options.high_t8_two_block_b1024_terminal_mode >= 0 ||
         options.disable_t8_full_parity_terminal ||
         options.disable_k16r8_b256_terminal ||
         options.disable_k9r5_b256_terminal ||
         options.disable_k9r5_b1024_terminal ||
         options.disable_k9r6r8_b256_terminal
#if LEO2_EXPERIMENT_HIGH_T16_Q2_B64_FUSED
         || options.disable_high_t16_q2_b64_fused
#endif
         ))
    {
        Fail("--k16r16-b64-avx512-gfni-mode cannot be combined with "
             "another diagnostic mode, terminal-disable control, or decode-"
             "path override");
    }
    const bool k16r16_b64_avx512_gfni_identity_admitted =
        (options.profile == LEO2_PROFILE_LEGACY_HIGH_V1 &&
         options.field == LEO2_FIELD_GF8 &&
         (options.backend == LEO2_BACKEND_AUTO ||
          options.backend == LEO2_BACKEND_AVX2)) ||
        (options.profile == LEO2_PROFILE_LOW_V1 &&
         options.field == LEO2_FIELD_GF8 &&
         options.backend == LEO2_BACKEND_AUTO) ||
        (options.profile == LEO2_PROFILE_LEGACY_HIGH_V1 &&
         options.field == LEO2_FIELD_GF16 &&
         options.backend == LEO2_BACKEND_AUTO);
    if (options.k16r16_b64_avx512_gfni_mode >= 0 &&
        (options.batch != 1 || options.threads != 1 ||
         !k16r16_b64_avx512_gfni_identity_admitted ||
         !options.skip_legacy || !options.retain_samples ||
         !options.measure_one_shot_encode))
    {
        Fail("--k16r16-b64-avx512-gfni-mode requires an admitted target or "
             "inert identity, batch=1, one thread, --skip-legacy, "
             "--retain-samples, and --measure-one-shot-encode");
    }
    if (options.k65r65_b64_packed_terminal_mode >= 0 &&
        (options.batch != 1 || options.threads != 1 ||
         options.profile != LEO2_PROFILE_LEGACY_HIGH_V1 ||
         options.field != LEO2_FIELD_GF8 ||
         options.backend != LEO2_BACKEND_AVX2 ||
         !options.skip_legacy || !options.retain_samples))
    {
        Fail("--k65r65-b64-packed-terminal-mode requires explicit "
             "high/GF8/AVX2, batch=1, one thread, --skip-legacy, and "
             "--retain-samples");
    }
    if (options.k65r65_b64_packed_terminal_mode >= 0 &&
        (options.force_generic_decode || options.force_specialized_decode ||
         options.force_tiled_decode || options.force_materialized_decode ||
         options.report_decode_path || options.report_direct_executor ||
         options.measure_one_shot_decode ||
         options.one_shot_plan_setup_mode >= 0 ||
         options.low_p32_b64_terminal_mode >= 0 ||
         options.low_p128_b64_terminal_mode >= 0 ||
         options.low_p16_partial_direct_output_mode >= 0 ||
         options.gf8_avx2_walsh_locator_mode >= 0 ||
         options.small_dual_regular_fallback_mode >= 0 ||
         options.r1_small_reduction_mode >= 0 ||
         options.r1_fixed_avx2_mode >= 0 ||
         options.k8r3r4_t4_terminal_mode >= 0 ||
         options.balanced_b64_terminal_mode >= 0 ||
         options.k62r8_b64_fused_mode >= 0 ||
         options.k66r16_b64_tail_mode >= 0 ||
         options.high_t16_prepared_terminal_mode >= 0 ||
         options.high_t8_two_block_b64_terminal_mode >= 0 ||
         options.high_t8_two_block_b256_terminal_mode >= 0 ||
         options.high_t8_two_block_b1024_terminal_mode >= 0 ||
         options.disable_t8_full_parity_terminal ||
         options.disable_k16r8_b256_terminal ||
         options.disable_k9r5_b256_terminal ||
         options.disable_k9r5_b1024_terminal ||
         options.disable_k9r6r8_b256_terminal
#if LEO2_EXPERIMENT_HIGH_T16_Q2_B64_FUSED
         || options.disable_high_t16_q2_b64_fused
#endif
         ))
    {
        Fail("--k65r65-b64-packed-terminal-mode cannot be combined with "
             "another diagnostic mode, terminal-disable control, or decode-"
             "path override");
    }
    if (options.k65r65_b64_avx512_gfni_mode >= 0 &&
        (options.batch != 1 || options.threads != 1 ||
         options.profile != LEO2_PROFILE_LEGACY_HIGH_V1 ||
         options.field != LEO2_FIELD_GF8 ||
         options.backend != LEO2_BACKEND_AUTO ||
         !options.skip_legacy || !options.retain_samples ||
         !options.measure_one_shot_encode))
    {
        Fail("--k65r65-b64-avx512-gfni-mode requires explicit high/GF8/"
             "AUTO, batch=1, one thread, --skip-legacy, --retain-samples, "
             "and --measure-one-shot-encode");
    }
    if (options.k65r65_b64_avx512_gfni_mode >= 0 &&
        IsK65R65T128AVX512GFNITargetBytes(options.bytes))
    {
        Fail("--k65r65-b64-avx512-gfni-mode excludes promoted larger "
             "T128 byte counts; use the T128 diagnostic mode");
    }
    if (options.k65r65_b64_avx512_gfni_mode >= 0 &&
        (options.force_generic_decode || options.force_specialized_decode ||
         options.force_tiled_decode || options.force_materialized_decode ||
         options.report_decode_path || options.report_direct_executor ||
         options.measure_one_shot_decode ||
         options.one_shot_plan_setup_mode >= 0 ||
         options.low_p32_b64_terminal_mode >= 0 ||
         options.low_p128_b64_terminal_mode >= 0 ||
         options.low_p16_partial_direct_output_mode >= 0 ||
         options.gf8_avx2_walsh_locator_mode >= 0 ||
         options.small_dual_regular_fallback_mode >= 0 ||
         options.r1_small_reduction_mode >= 0 ||
         options.r1_fixed_avx2_mode >= 0 ||
         options.k8r3r4_t4_terminal_mode >= 0 ||
         options.balanced_b64_terminal_mode >= 0 ||
         options.k65r65_b64_packed_terminal_mode >= 0 ||
         options.k62r8_b64_fused_mode >= 0 ||
         options.k66r16_b64_tail_mode >= 0 ||
         options.high_t16_prepared_terminal_mode >= 0 ||
         options.high_t8_two_block_b64_terminal_mode >= 0 ||
         options.high_t8_two_block_b256_terminal_mode >= 0 ||
         options.high_t8_two_block_b1024_terminal_mode >= 0 ||
         options.disable_t8_full_parity_terminal ||
         options.disable_k16r8_b256_terminal ||
         options.disable_k9r5_b256_terminal ||
         options.disable_k9r5_b1024_terminal ||
         options.disable_k9r6r8_b256_terminal
#if LEO2_EXPERIMENT_HIGH_T16_Q2_B64_FUSED
         || options.disable_high_t16_q2_b64_fused
#endif
         ))
    {
        Fail("--k65r65-b64-avx512-gfni-mode cannot be combined with "
             "another diagnostic mode, terminal-disable control, or decode-"
             "path override");
    }
    if (options.k65r65_t128_avx512_gfni_mode >= 0 &&
        (options.batch != 1 || options.threads != 1 ||
         options.profile != LEO2_PROFILE_LEGACY_HIGH_V1 ||
         options.field != LEO2_FIELD_GF8 ||
         options.backend != LEO2_BACKEND_AUTO ||
         !options.skip_legacy || !options.retain_samples ||
         !options.measure_one_shot_encode))
    {
        Fail("--k65r65-t128-avx512-gfni-mode requires explicit high/GF8/"
             "AUTO, batch=1, one thread, --skip-legacy, --retain-samples, "
             "and --measure-one-shot-encode");
    }
    if (options.k65r65_t128_avx512_gfni_mode >= 0 &&
        options.bytes == 64)
    {
        Fail("--k65r65-t128-avx512-gfni-mode excludes B=64; use the "
             "B64 diagnostic mode");
    }
    if (options.k65r65_t128_avx512_gfni_mode >= 0 &&
        (options.force_generic_decode || options.force_specialized_decode ||
         options.force_tiled_decode || options.force_materialized_decode ||
         options.report_decode_path || options.report_direct_executor ||
         options.measure_one_shot_decode ||
         options.one_shot_plan_setup_mode >= 0 ||
         options.low_p32_b64_terminal_mode >= 0 ||
         options.low_p128_b64_terminal_mode >= 0 ||
         options.low_p16_partial_direct_output_mode >= 0 ||
         options.gf8_avx2_walsh_locator_mode >= 0 ||
         options.small_dual_regular_fallback_mode >= 0 ||
         options.r1_small_reduction_mode >= 0 ||
         options.r1_fixed_avx2_mode >= 0 ||
         options.k8r3r4_t4_terminal_mode >= 0 ||
         options.balanced_b64_terminal_mode >= 0 ||
         options.k65r65_b64_packed_terminal_mode >= 0 ||
         options.k65r65_b64_avx512_gfni_mode >= 0 ||
         options.k62r8_b64_fused_mode >= 0 ||
         options.k66r16_b64_tail_mode >= 0 ||
         options.high_t16_prepared_terminal_mode >= 0 ||
         options.high_t8_two_block_b64_terminal_mode >= 0 ||
         options.high_t8_two_block_b256_terminal_mode >= 0 ||
         options.high_t8_two_block_b1024_terminal_mode >= 0 ||
         options.disable_t8_full_parity_terminal ||
         options.disable_k16r8_b256_terminal ||
         options.disable_k9r5_b256_terminal ||
         options.disable_k9r5_b1024_terminal ||
         options.disable_k9r6r8_b256_terminal
#if LEO2_EXPERIMENT_HIGH_T16_Q2_B64_FUSED
         || options.disable_high_t16_q2_b64_fused
#endif
         ))
    {
        Fail("--k65r65-t128-avx512-gfni-mode cannot be combined with "
             "another diagnostic mode, terminal-disable control, or decode-"
             "path override");
    }
    if (options.k62r8_b64_fused_mode >= 0 &&
        (options.batch != 1 || options.threads != 1 ||
         options.profile != LEO2_PROFILE_LEGACY_HIGH_V1 ||
         options.field != LEO2_FIELD_GF8 ||
         options.backend != LEO2_BACKEND_AVX2 ||
         !options.skip_legacy || !options.retain_samples))
    {
        Fail("--k62r8-b64-fused-mode requires explicit high/GF8/AVX2, "
             "batch=1, one thread, --skip-legacy, and --retain-samples");
    }
    if (options.k66r16_b64_tail_mode >= 0 &&
        (options.batch != 1 || options.threads != 1 ||
         options.profile != LEO2_PROFILE_LEGACY_HIGH_V1 ||
         options.field != LEO2_FIELD_GF8 ||
         options.backend != LEO2_BACKEND_AVX2 ||
         !options.skip_legacy || !options.retain_samples))
    {
        Fail("--k66r16-b64-tail-mode requires explicit high/GF8/AVX2, "
             "batch=1, one thread, --skip-legacy, and --retain-samples");
    }
    if (options.r1_small_reduction_mode >= 0 &&
        (options.r != 1 || options.batch != 1 || options.losses != 1 ||
         options.threads != 1 ||
         options.profile != LEO2_PROFILE_LEGACY_HIGH_V1 ||
         options.field != LEO2_FIELD_GF8 ||
         options.backend != LEO2_BACKEND_AVX2 ||
         !options.skip_legacy || !options.retain_samples ||
         !options.measure_one_shot_decode ||
         options.r1_fixed_avx2_mode >= 0 ||
         options.low_p32_b64_terminal_mode >= 0 ||
         options.low_p128_b64_terminal_mode >= 0 ||
         options.k8r3r4_t4_terminal_mode >= 0 ||
         options.disable_k16r8_b256_terminal ||
         options.disable_k9r5_b256_terminal ||
         options.disable_k9r5_b1024_terminal ||
         options.disable_k9r6r8_b256_terminal))
    {
        Fail("--r1-small-reduction-mode requires explicit high/GF8/AVX2, "
             "R=1, one loss, batch=1, one thread, --skip-legacy, "
             "--retain-samples, and --measure-one-shot-decode");
    }
    if (options.r1_fixed_avx2_mode >= 0 &&
        (options.r != 1 || options.batch != 1 || options.losses != 1 ||
         options.threads != 1 ||
         options.profile != LEO2_PROFILE_LEGACY_HIGH_V1 ||
         options.field != LEO2_FIELD_GF8 ||
         options.backend != LEO2_BACKEND_AVX2 ||
         !options.skip_legacy || !options.retain_samples ||
         !options.measure_one_shot_decode ||
         options.r1_small_reduction_mode >= 0 ||
         options.one_shot_plan_setup_mode >= 0 ||
         options.gf8_avx2_walsh_locator_mode >= 0 ||
         options.low_p32_b64_terminal_mode >= 0 ||
         options.low_p128_b64_terminal_mode >= 0 ||
         options.low_p16_partial_direct_output_mode >= 0 ||
         options.k8r3r4_t4_terminal_mode >= 0 ||
         options.balanced_b64_terminal_mode >= 0 ||
         options.disable_k16r8_b256_terminal ||
         options.disable_k9r5_b256_terminal ||
         options.disable_k9r5_b1024_terminal ||
         options.disable_k9r6r8_b256_terminal))
    {
        Fail("--r1-fixed-avx2-mode requires explicit high/GF8/AVX2, "
             "R=1, one loss, batch=1, one thread, --skip-legacy, "
             "--retain-samples, and --measure-one-shot-decode");
    }
    if (options.one_shot_plan_setup_mode >= 0 &&
        (options.batch != 1 || options.threads != 1 ||
         options.profile != LEO2_PROFILE_LEGACY_HIGH_V1 ||
         options.field != LEO2_FIELD_GF8 ||
         options.backend != LEO2_BACKEND_AVX2 ||
         !options.skip_legacy || !options.retain_samples ||
         !options.measure_one_shot_decode ||
         options.r1_small_reduction_mode >= 0 ||
         options.r1_fixed_avx2_mode >= 0 ||
         options.low_p32_b64_terminal_mode >= 0 ||
         options.low_p128_b64_terminal_mode >= 0 ||
         options.k8r3r4_t4_terminal_mode >= 0 ||
         options.disable_k16r8_b256_terminal ||
         options.disable_k9r5_b256_terminal ||
         options.disable_k9r5_b1024_terminal ||
         options.disable_k9r6r8_b256_terminal))
    {
        Fail("--one-shot-plan-setup-mode requires explicit high/GF8/AVX2, "
             "batch=1, one thread, --skip-legacy, --retain-samples, and "
             "--measure-one-shot-decode without another setup-attribution mode");
    }
    if (options.gf8_avx2_walsh_locator_mode >= 0 &&
        (options.batch != 1 || options.threads != 1 ||
         options.field != LEO2_FIELD_GF8 ||
         options.backend != LEO2_BACKEND_AVX2 ||
         !options.skip_legacy || !options.retain_samples ||
         !options.measure_one_shot_decode ||
         options.one_shot_plan_setup_mode != 3 ||
         options.r1_small_reduction_mode >= 0 ||
         options.r1_fixed_avx2_mode >= 0 ||
         options.low_p32_b64_terminal_mode >= 0 ||
         options.low_p128_b64_terminal_mode >= 0 ||
         options.k8r3r4_t4_terminal_mode >= 0 ||
         options.disable_k16r8_b256_terminal ||
         options.disable_k9r5_b256_terminal ||
         options.disable_k9r5_b1024_terminal ||
         options.disable_k9r6r8_b256_terminal))
    {
        Fail("--gf8-avx2-walsh-locator-mode requires explicit GF8/AVX2, "
             "one-shot plan setup mode 3, batch=1, one thread, "
             "--skip-legacy, --retain-samples, and --measure-one-shot-decode");
    }
    if (options.small_dual_regular_fallback_mode >= 0 &&
        (options.batch != 1 || options.threads != 1 ||
         options.profile != LEO2_PROFILE_LEGACY_HIGH_V1 ||
         options.field != LEO2_FIELD_GF8 ||
         options.backend != LEO2_BACKEND_AVX2 ||
         !options.skip_legacy || !options.retain_samples ||
         !options.report_decode_path || !options.report_direct_executor ||
         options.measure_one_shot_decode ||
         options.one_shot_plan_setup_mode >= 0 ||
         options.gf8_avx2_walsh_locator_mode >= 0 ||
         options.r1_small_reduction_mode >= 0 ||
         options.r1_fixed_avx2_mode >= 0 ||
         options.low_p32_b64_terminal_mode >= 0 ||
         options.low_p128_b64_terminal_mode >= 0 ||
         options.low_p16_partial_direct_output_mode >= 0))
    {
        Fail("--small-dual-regular-fallback-mode requires explicit "
             "high/GF8/AVX2, batch=1, one thread, --skip-legacy, "
             "--retain-samples, --report-decode-path, and "
             "--report-direct-executor");
    }
    if (options.low_p32_b64_terminal_mode >= 0 &&
        (options.batch != 1 || options.threads != 1 ||
         options.profile != LEO2_PROFILE_LEGACY_HIGH_V1 ||
         options.field != LEO2_FIELD_GF8 ||
         options.backend != LEO2_BACKEND_AVX2 ||
         !options.skip_legacy || !options.retain_samples ||
         !options.measure_one_shot_decode ||
         options.one_shot_plan_setup_mode >= 0 ||
         options.low_p128_b64_terminal_mode >= 0 ||
         options.gf8_avx2_walsh_locator_mode >= 0 ||
         options.r1_small_reduction_mode >= 0 ||
         options.r1_fixed_avx2_mode >= 0 ||
         options.k8r3r4_t4_terminal_mode >= 0 ||
         options.disable_k16r8_b256_terminal ||
         options.disable_k9r5_b256_terminal ||
         options.disable_k9r5_b1024_terminal ||
         options.disable_k9r6r8_b256_terminal))
    {
        Fail("--low-p32-b64-terminal-mode requires explicit high/GF8/AVX2, "
             "batch=1, one thread, --skip-legacy, "
             "--retain-samples, and --measure-one-shot-decode");
    }
    if (options.low_p128_b64_terminal_mode >= 0 &&
        (options.batch != 1 || options.threads != 1 ||
         options.profile != LEO2_PROFILE_LEGACY_HIGH_V1 ||
         options.field != LEO2_FIELD_GF8 ||
         options.backend != LEO2_BACKEND_AVX2 ||
         !options.skip_legacy || !options.retain_samples ||
         !options.measure_one_shot_decode ||
         options.one_shot_plan_setup_mode >= 0 ||
         options.gf8_avx2_walsh_locator_mode >= 0 ||
         options.r1_small_reduction_mode >= 0 ||
         options.r1_fixed_avx2_mode >= 0 ||
         options.low_p32_b64_terminal_mode >= 0 ||
         options.k8r3r4_t4_terminal_mode >= 0 ||
         options.disable_k16r8_b256_terminal ||
         options.disable_k9r5_b256_terminal ||
         options.disable_k9r5_b1024_terminal ||
         options.disable_k9r6r8_b256_terminal))
    {
        Fail("--low-p128-b64-terminal-mode requires explicit high/GF8/AVX2, "
             "batch=1, one thread, --skip-legacy, "
             "--retain-samples, and --measure-one-shot-decode");
    }
    if (options.low_p16_partial_direct_output_mode >= 0 &&
        (options.batch != 1 || options.threads != 1 ||
         options.profile != LEO2_PROFILE_LOW_V1 ||
         options.field != LEO2_FIELD_GF8 ||
         options.backend != LEO2_BACKEND_AVX2 ||
         !options.skip_legacy || !options.retain_samples ||
         !options.measure_one_shot_encode || options.measure_one_shot_decode ||
         options.one_shot_plan_setup_mode >= 0 ||
         options.gf8_avx2_walsh_locator_mode >= 0 ||
         options.r1_small_reduction_mode >= 0 ||
         options.r1_fixed_avx2_mode >= 0 ||
         options.low_p32_b64_terminal_mode >= 0 ||
         options.low_p128_b64_terminal_mode >= 0 ||
         options.k8r3r4_t4_terminal_mode >= 0 ||
         options.disable_k16r8_b256_terminal ||
         options.disable_k9r5_b256_terminal ||
         options.disable_k9r5_b1024_terminal ||
         options.disable_k9r6r8_b256_terminal))
    {
        Fail("--low-p16-partial-direct-output-mode requires explicit "
             "low/GF8/AVX2, batch=1, one thread, --skip-legacy, "
             "--retain-samples, and --measure-one-shot-encode");
    }
#if defined(LEO2_BENCHMARK_PREVALIDATED_BATCH)
    if (options.auto_gf16_gfni_encode_mode >= 0)
    {
        Fail("--auto-gf16-gfni-encode-mode requires the ordinary "
             "benchmark");
    }
    if (options.k16r16_b64_avx512_gfni_mode >= 0)
    {
        Fail("--k16r16-b64-avx512-gfni-mode requires the ordinary "
             "benchmark");
    }
    if (options.k65r65_t128_avx512_gfni_mode >= 0)
    {
        Fail("--k65r65-t128-avx512-gfni-mode requires the ordinary "
             "benchmark");
    }
    if (options.k65r65_b64_avx512_gfni_mode >= 0)
    {
        Fail("--k65r65-b64-avx512-gfni-mode requires the ordinary "
             "benchmark");
    }
    if (options.k65r65_b64_packed_terminal_mode >= 0)
    {
        Fail("--k65r65-b64-packed-terminal-mode requires the ordinary "
             "benchmark");
    }
    if (options.r1_small_reduction_mode >= 0)
        Fail("--r1-small-reduction-mode requires the ordinary benchmark");
    if (options.r1_fixed_avx2_mode >= 0 &&
        !options.prevalidated_binding)
    {
        Fail("--r1-fixed-avx2-mode in the prevalidated benchmark requires "
             "--prevalidated-binding");
    }
    if (options.prevalidated_binding && options.r1_fixed_avx2_mode < 0)
    {
        Fail("--prevalidated-binding requires --r1-fixed-avx2-mode in the "
             "prevalidated benchmark");
    }
    if (options.one_shot_plan_setup_mode >= 0)
        Fail("--one-shot-plan-setup-mode requires the ordinary benchmark");
    if (options.low_p32_b64_terminal_mode >= 0)
        Fail("--low-p32-b64-terminal-mode requires the ordinary benchmark");
    if (options.low_p128_b64_terminal_mode >= 0)
        Fail("--low-p128-b64-terminal-mode requires the ordinary benchmark");
    if (options.low_p16_partial_direct_output_mode >= 0)
        Fail("--low-p16-partial-direct-output-mode requires the ordinary benchmark");
#elif defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION) || \
    defined(LEO2_HIGH_LOW_DUALITY_ATTRIBUTION)
    if (options.auto_gf16_gfni_encode_mode >= 0)
    {
        Fail("--auto-gf16-gfni-encode-mode requires the ordinary "
             "benchmark");
    }
    if (options.k16r16_b64_avx512_gfni_mode >= 0)
    {
        Fail("--k16r16-b64-avx512-gfni-mode requires the ordinary "
             "benchmark");
    }
    if (options.k65r65_t128_avx512_gfni_mode >= 0)
    {
        Fail("--k65r65-t128-avx512-gfni-mode requires the ordinary "
             "benchmark");
    }
    if (options.k65r65_b64_avx512_gfni_mode >= 0)
    {
        Fail("--k65r65-b64-avx512-gfni-mode requires the ordinary "
             "benchmark");
    }
    if (options.k65r65_b64_packed_terminal_mode >= 0)
    {
        Fail("--k65r65-b64-packed-terminal-mode requires the ordinary "
             "benchmark");
    }
    if (options.r1_small_reduction_mode >= 0)
        Fail("--r1-small-reduction-mode requires the ordinary benchmark");
    if (options.r1_fixed_avx2_mode >= 0)
        Fail("--r1-fixed-avx2-mode requires the ordinary benchmark");
    if (options.one_shot_plan_setup_mode >= 0)
        Fail("--one-shot-plan-setup-mode requires the ordinary benchmark");
    if (options.low_p32_b64_terminal_mode >= 0)
        Fail("--low-p32-b64-terminal-mode requires the ordinary benchmark");
    if (options.low_p128_b64_terminal_mode >= 0)
        Fail("--low-p128-b64-terminal-mode requires the ordinary benchmark");
    if (options.low_p16_partial_direct_output_mode >= 0)
        Fail("--low-p16-partial-direct-output-mode requires the ordinary benchmark");
#endif
    if (options.force_generic_decode && options.force_specialized_decode)
        Fail("--force-generic and --force-specialized are mutually exclusive");
    if (options.force_tiled_decode && options.force_materialized_decode)
        Fail("--force-tiled and --force-materialized are mutually exclusive");
    if (options.force_generic_decode &&
        (options.force_tiled_decode || options.force_materialized_decode))
        Fail("--force-generic cannot select a specialized workspace kernel");
#if defined(LEO2_BENCHMARK_SOURCE_ATTESTATION)
    if (options.attest_source && options.report_decode_path &&
        !options.report_direct_executor)
        Fail("--attest-source and --report-decode-path use distinct JSON schemas");
#endif
#if defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION)
    if (options.attest_source)
        Fail("the attribution benchmark does not support --attest-source");
    if (options.high_evaluator_mode == Options::HighEvaluatorUnset)
        Fail("the attribution benchmark requires --high-evaluator-mode");
    if (options.profile != LEO2_PROFILE_LEGACY_HIGH_V1 ||
        (options.field != LEO2_FIELD_GF8 && options.field != LEO2_FIELD_GF16) ||
        !options.force_specialized_decode || options.force_generic_decode ||
        options.force_tiled_decode == options.force_materialized_decode ||
        !options.skip_legacy || !options.retain_samples ||
        !options.report_decode_path || options.threads != 1)
        Fail("the attribution benchmark requires explicit high profile/field, "
             "one forced specialized workspace, --skip-legacy, "
             "--retain-samples, --report-decode-path, and one thread");
#endif
#if defined(LEO2_HIGH_LOW_DUALITY_ATTRIBUTION)
    if (options.attest_source)
        Fail("the high/low duality benchmark does not support --attest-source");
    if (options.force_translated_low && options.force_native_high)
        Fail("translated-low and native-high controls are mutually exclusive");
    if ((options.force_translated_low || options.force_native_high) &&
        (options.profile != LEO2_PROFILE_LEGACY_HIGH_V1 ||
         (options.field != LEO2_FIELD_GF8 &&
          options.field != LEO2_FIELD_GF16) ||
         options.force_generic_decode ||
         options.force_tiled_decode == options.force_materialized_decode ||
         !options.retain_samples || !options.report_decode_path ||
         options.threads != 1))
    {
        Fail("translated-low attribution requires explicit high profile/field, "
             "one forced workspace, --retain-samples, "
             "--report-decode-path, and one thread");
    }
#endif
    return options;
}

#if defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION)
static const char* HighEvaluatorModeName(Options::HighEvaluatorMode mode)
{
    switch (mode)
    {
    case Options::HighEvaluatorNoCopy: return "no-copy";
    case Options::HighEvaluatorCopyFallback: return "copy-fallback";
    case Options::HighEvaluatorUnset: break;
    }
    return "unset";
}

struct HighEvaluatorAttribution
{
    uint64_t output_blocks;
    uint64_t butterfly2_out_of_place;
    uint64_t butterfly4_out_of_place;
    uint64_t compatibility_copy_fallbacks;
    uint64_t pruned_output_blocks;
    uint64_t mature_output_blocks;
};

static void PrepareHighEvaluatorAttribution(const Options& options)
{
    const bool copy = options.high_evaluator_mode ==
        Options::HighEvaluatorCopyFallback;
    leopard::ff8::TestOnlySetHighDecodeCopyFallback(copy);
    leopard::ff16::TestOnlySetHighDecodeCopyFallback(copy);
    leopard::ff8::TestOnlyResetHighDecodeCounts();
    leopard::ff16::TestOnlyResetHighDecodeCounts();
    if (leopard::ff8::TestOnlyHighDecodeCopyFallbackEnabled() != copy ||
        leopard::ff16::TestOnlyHighDecodeCopyFallbackEnabled() != copy)
        Fail("high evaluator attribution selector did not latch");
}

static HighEvaluatorAttribution ReadHighEvaluatorAttribution(
    leo2_field field,
    const Options& options)
{
    const leopard::ff8::TestOnlyHighDecodeCounts ff8 =
        leopard::ff8::TestOnlyGetHighDecodeCounts();
    const leopard::ff16::TestOnlyHighDecodeCounts ff16 =
        leopard::ff16::TestOnlyGetHighDecodeCounts();
    const bool selected_ff8 = field == LEO2_FIELD_GF8;
    const uint64_t inactive_output_blocks = selected_ff8
        ? ff16.output_blocks : ff8.output_blocks;
    const uint64_t inactive_copy_fallbacks = selected_ff8
        ? ff16.compatibility_copy_fallbacks
        : ff8.compatibility_copy_fallbacks;
    const uint64_t inactive_out_of_place = selected_ff8
        ? ff16.fft_butterfly2_out_of_place +
            ff16.fft_butterfly4_out_of_place
        : ff8.fft_butterfly2_out_of_place +
            ff8.fft_butterfly4_out_of_place;
    const uint64_t inactive_classified_blocks = selected_ff8
        ? ff16.pruned_output_blocks + ff16.mature_output_blocks
        : ff8.pruned_output_blocks + ff8.mature_output_blocks;
    if (inactive_output_blocks != 0 || inactive_copy_fallbacks != 0 ||
        inactive_out_of_place != 0 || inactive_classified_blocks != 0)
        Fail("inactive field recorded high evaluator work");

    HighEvaluatorAttribution result;
    if (selected_ff8)
    {
        result.output_blocks = ff8.output_blocks;
        result.butterfly2_out_of_place = ff8.fft_butterfly2_out_of_place;
        result.butterfly4_out_of_place = ff8.fft_butterfly4_out_of_place;
        result.compatibility_copy_fallbacks =
            ff8.compatibility_copy_fallbacks;
        result.pruned_output_blocks = ff8.pruned_output_blocks;
        result.mature_output_blocks = ff8.mature_output_blocks;
    }
    else
    {
        result.output_blocks = ff16.output_blocks;
        result.butterfly2_out_of_place = ff16.fft_butterfly2_out_of_place;
        result.butterfly4_out_of_place = ff16.fft_butterfly4_out_of_place;
        result.compatibility_copy_fallbacks =
            ff16.compatibility_copy_fallbacks;
        result.pruned_output_blocks = ff16.pruned_output_blocks;
        result.mature_output_blocks = ff16.mature_output_blocks;
    }
    const uint64_t out_of_place = result.butterfly2_out_of_place +
        result.butterfly4_out_of_place;
    if (result.output_blocks == 0)
        Fail("attribution benchmark executed no Algorithm 5 output blocks");
    if (result.pruned_output_blocks + result.mature_output_blocks !=
        result.output_blocks)
        Fail("Algorithm 5 output-block classification is incomplete");
    if (options.high_evaluator_mode == Options::HighEvaluatorNoCopy)
    {
        if (result.compatibility_copy_fallbacks != 0 || out_of_place == 0)
            Fail("no-copy attribution did not exclusively use out-of-place evaluation");
    }
    else if (result.compatibility_copy_fallbacks != result.output_blocks ||
             out_of_place != 0)
        Fail("copy attribution did not force one fallback per output block");
    return result;
}
#endif

static const char* ProfileName(leo2_profile profile)
{
    switch (profile)
    {
    case LEO2_PROFILE_AUTO: return "auto";
    case LEO2_PROFILE_LEGACY_HIGH_V1: return "legacy_high_v1";
    case LEO2_PROFILE_LOW_V1: return "low_v1";
    case LEO2_PROFILE_EXACT_EXPERIMENTAL_V1: return "exact_experimental_v1";
    }
    return "unknown";
}

static const char* FieldName(leo2_field field)
{
    switch (field)
    {
    case LEO2_FIELD_AUTO: return "auto";
    case LEO2_FIELD_GF8: return "gf8";
    case LEO2_FIELD_GF16: return "gf16";
    }
    return "unknown";
}

static const char* BackendName(leo2_backend backend)
{
    switch (backend)
    {
    case LEO2_BACKEND_AUTO: return "auto";
    case LEO2_BACKEND_SCALAR: return "scalar";
    case LEO2_BACKEND_SSSE3: return "ssse3";
    case LEO2_BACKEND_AVX2: return "avx2";
    case LEO2_BACKEND_NEON: return "neon";
    case LEO2_BACKEND_AVX512: return "avx512";
    case LEO2_BACKEND_GFNI: return "avx2-gfni";
    }
    return "unknown";
}

static bool IsK65R65T128AVX512GFNITargetBytes(uint64_t bytes)
{
    switch (bytes)
    {
    case 128:
    case 256:
    case 512:
    case 1024:
    case 2048:
    case 4096:
        return true;
    default:
        return false;
    }
}

static const char* R1ReductionPathName(
    leopard2_internal::R1ReductionPath path)
{
    using namespace leopard2_internal;
    switch (path)
    {
    case kR1ReductionNotApplicable: return "not_applicable";
    case kR1ReductionK1Copy: return "k1_copy";
    case kR1ReductionK2Terminal: return "k2_terminal";
    case kR1ReductionPairwise: return "pairwise";
    case kR1ReductionDense: return "dense";
    case kR1ReductionCoarse: return "coarse";
    case kR1ReductionFusedFinal: return "fused_final";
    case kR1ReductionGroup4: return "group4";
    case kR1ReductionFixedAVX2: return "fixed_avx2";
    }
    return "unknown";
}

static const char* CompilerName()
{
#if defined(__clang__)
    return "clang";
#elif defined(__GNUC__)
    return "gcc";
#elif defined(_MSC_VER)
    return "msvc";
#else
    return "unknown";
#endif
}

static const char* CompilerVersion()
{
#if defined(__clang__)
    return __clang_version__;
#elif defined(__GNUC__)
    return __VERSION__;
#elif defined(_MSC_FULL_VER)
    return LEO2_STRINGIZE(_MSC_FULL_VER);
#else
    return "unknown";
#endif
}

static std::string JsonEscape(const std::string& input)
{
    std::ostringstream output;
    for (size_t i = 0; i < input.size(); ++i)
    {
        const unsigned char character = static_cast<unsigned char>(input[i]);
        switch (character)
        {
        case '\\': output << "\\\\"; break;
        case '"': output << "\\\""; break;
        case '\b': output << "\\b"; break;
        case '\f': output << "\\f"; break;
        case '\n': output << "\\n"; break;
        case '\r': output << "\\r"; break;
        case '\t': output << "\\t"; break;
        default:
            if (character < 0x20)
                output << "\\u" << std::hex << std::setw(4) << std::setfill('0')
                       << static_cast<unsigned>(character) << std::dec;
            else
                output << input[i];
        }
    }
    return output.str();
}

static double Median(std::vector<double> values)
{
    const size_t middle = values.size() / 2;
    std::nth_element(values.begin(), values.begin() + middle, values.end());
    const double upper = values[middle];
    if ((values.size() & 1u) != 0)
        return upper;
    std::nth_element(values.begin(), values.begin() + middle - 1, values.begin() + middle);
    return (values[middle - 1] + upper) * 0.5;
}

static Summary Summarize(
    const std::vector<double>& samples,
    bool retain_samples)
{
    Summary summary;
    if (retain_samples)
        summary.samples_us = samples;
    summary.median_us = Median(samples);
    std::vector<double> deviations(samples.size());
    for (size_t i = 0; i < samples.size(); ++i)
        deviations[i] = std::fabs(samples[i] - summary.median_us);
    summary.mad_us = Median(deviations);
    summary.minimum_us = *std::min_element(samples.begin(), samples.end());
    summary.maximum_us = *std::max_element(samples.begin(), samples.end());
    return summary;
}

template<class Callable>
static Summary Measure(
    size_t iterations,
    size_t inner_calls,
    bool retain_samples,
    const Callable& callable)
{
    typedef std::chrono::steady_clock Clock;
    std::vector<double> samples;
    samples.reserve(iterations);
    for (size_t sample = 0; sample < iterations; ++sample)
    {
        const Clock::time_point begin = Clock::now();
        for (size_t call = 0; call < inner_calls; ++call)
            callable();
        const Clock::time_point end = Clock::now();
        const double microseconds = std::chrono::duration_cast<
            std::chrono::duration<double, std::micro> >(end - begin).count();
        samples.push_back(microseconds / static_cast<double>(inner_calls));
    }
    return Summarize(samples, retain_samples);
}

static void FillOriginals(Stripe& stripe, const Options& options, size_t stripe_index)
{
    XorShift64 random(options.seed ^
        (UINT64_C(0x9e3779b97f4a7c15) * (stripe_index + 1)));
    uint8_t* output = stripe.original_storage.bytes();
    const size_t total = CheckedSize(options.k, options.bytes, "original data");
    for (size_t i = 0; i < total; ++i)
        output[i] = static_cast<uint8_t>(random.Next() >> 56);
}

static std::vector<uint32_t> SelectLosses(const Options& options)
{
    std::vector<uint32_t> order(options.k);
    for (uint32_t i = 0; i < options.k; ++i)
        order[i] = i;
    XorShift64 random(options.seed ^ UINT64_C(0xd1b54a32d192ed03));
    for (size_t remaining = order.size(); remaining > 1; --remaining)
    {
        const size_t selected = static_cast<size_t>(random.Next() % remaining);
        std::swap(order[remaining - 1], order[selected]);
    }
    order.resize(options.losses);
    std::sort(order.begin(), order.end());
    return order;
}

static bool IsLost(const std::vector<uint32_t>& losses, uint32_t index)
{
    return std::binary_search(losses.begin(), losses.end(), index);
}

static void InitializeStripe(
    Stripe& stripe,
    const Options& options,
    const std::vector<uint32_t>& losses,
    size_t stripe_index,
    size_t encode_scratch_bytes,
    size_t decode_scratch_bytes)
{
    stripe.original_storage.Reset(CheckedSize(options.k, options.bytes, "original data"));
    stripe.recovery_storage.Reset(CheckedSize(options.r, options.bytes, "recovery data"));
    stripe.restored_storage.Reset(CheckedSize(options.k, options.bytes, "restored data"));
    stripe.encode_scratch.Reset(encode_scratch_bytes);
    stripe.decode_scratch.Reset(decode_scratch_bytes);
    stripe.original.resize(options.k);
    stripe.received_original.resize(options.k);
    stripe.recovery_output.resize(options.r);
    stripe.received_recovery.resize(options.r);
    stripe.restored.assign(options.k, static_cast<void*>(NULL));
    FillOriginals(stripe, options, stripe_index);

    for (uint32_t i = 0; i < options.k; ++i)
    {
        uint8_t* data = stripe.original_storage.bytes() +
            static_cast<size_t>(i) * static_cast<size_t>(options.bytes);
        stripe.original[i] = data;
        stripe.received_original[i] = IsLost(losses, i) ? NULL : data;
        if (IsLost(losses, i))
            stripe.restored[i] = stripe.restored_storage.bytes() +
                static_cast<size_t>(i) * static_cast<size_t>(options.bytes);
    }
    for (uint32_t i = 0; i < options.r; ++i)
    {
        uint8_t* data = stripe.recovery_storage.bytes() +
            static_cast<size_t>(i) * static_cast<size_t>(options.bytes);
        stripe.recovery_output[i] = data;
        stripe.received_recovery[i] = data;
    }
}

static void CheckRestored(
    const Stripe& stripe,
    const Options& options,
    const std::vector<uint32_t>& losses,
    const char* implementation)
{
    for (size_t loss_i = 0; loss_i < losses.size(); ++loss_i)
    {
        const uint32_t index = losses[loss_i];
        const uint8_t* expected = stripe.original_storage.bytes() +
            static_cast<size_t>(index) * static_cast<size_t>(options.bytes);
        const uint8_t* actual = stripe.restored_storage.bytes() +
            static_cast<size_t>(index) * static_cast<size_t>(options.bytes);
        if (memcmp(expected, actual, static_cast<size_t>(options.bytes)) != 0)
        {
            std::ostringstream message;
            message << implementation << " restored shard " << index << " incorrectly";
            Fail(message.str());
        }
    }
}

static void PoisonRestored(
    Stripe& stripe,
    const Options& options,
    const std::vector<uint32_t>& losses)
{
    for (size_t loss_i = 0; loss_i < losses.size(); ++loss_i)
    {
        const uint32_t index = losses[loss_i];
        const uint8_t* const expected = stripe.original_storage.bytes() +
            static_cast<size_t>(index) * static_cast<size_t>(options.bytes);
        uint8_t* const restored = stripe.restored_storage.bytes() +
            static_cast<size_t>(index) * static_cast<size_t>(options.bytes);
        for (uint64_t byte = 0; byte < options.bytes; ++byte)
            restored[byte] = static_cast<uint8_t>(expected[byte] ^ 0xffU);
    }
}

static void InitializeLegacyStripe(
    LegacyStripe& legacy,
    const Stripe& stripe,
    const Options& options,
    unsigned encode_work_count,
    unsigned decode_work_count)
{
    legacy.encode_storage.Reset(CheckedSize(encode_work_count, options.bytes, "legacy encode work"));
    legacy.decode_storage.Reset(CheckedSize(decode_work_count, options.bytes, "legacy decode work"));
    legacy.encode_work.resize(encode_work_count);
    legacy.decode_work.resize(decode_work_count);
    legacy.received_original = stripe.received_original;
    legacy.received_recovery.resize(options.r);
    for (unsigned i = 0; i < encode_work_count; ++i)
        legacy.encode_work[i] = legacy.encode_storage.bytes() +
            static_cast<size_t>(i) * static_cast<size_t>(options.bytes);
    for (unsigned i = 0; i < decode_work_count; ++i)
        legacy.decode_work[i] = legacy.decode_storage.bytes() +
            static_cast<size_t>(i) * static_cast<size_t>(options.bytes);
    for (uint32_t i = 0; i < options.r; ++i)
        legacy.received_recovery[i] = legacy.encode_work[i];
}

static void RequireLegacy(LeopardResult result, const char* operation)
{
    if (result != Leopard_Success)
    {
        std::ostringstream stream;
        stream << operation << " failed: " << leo_result_string(result)
               << " (" << static_cast<int>(result) << ')';
        Fail(stream.str());
    }
}

static double GigabytesPerSecond(uint64_t bytes, double microseconds)
{
    if (bytes == 0 || microseconds <= 0)
        return 0;
    return static_cast<double>(bytes) / (microseconds * 1000.0);
}

static uint64_t Fnv1a64Update(uint64_t digest, const void* data, size_t bytes)
{
    static const uint64_t kPrime = UINT64_C(1099511628211);
    const uint8_t* input = static_cast<const uint8_t*>(data);
    for (size_t i = 0; i < bytes; ++i)
    {
        digest ^= input[i];
        digest *= kPrime;
    }
    return digest;
}

static std::string HexU64(uint64_t value)
{
    std::ostringstream output;
    output << std::hex << std::nouppercase << std::setw(16)
           << std::setfill('0') << value;
    return output.str();
}

static uint64_t CheckedU64Product(uint64_t left, uint64_t right, const char* what)
{
    if (left != 0 && right > std::numeric_limits<uint64_t>::max() / left)
        Fail(std::string(what) + " overflows uint64");
    return left * right;
}

static uint64_t CheckedU64Sum(uint64_t left, uint64_t right, const char* what)
{
    if (right > std::numeric_limits<uint64_t>::max() - left)
        Fail(std::string(what) + " overflows uint64");
    return left + right;
}

static void WriteOptionalRate(std::ostream& output, uint64_t bytes, double microseconds)
{
    if (bytes == 0)
        output << "null";
    else
        output << GigabytesPerSecond(bytes, microseconds);
}

static void WriteSummary(
    std::ostream& output,
    const Summary& summary,
    uint64_t input_bytes,
    const char* input_name,
    uint64_t output_bytes,
    const char* output_name,
    unsigned indent,
    bool retain_samples)
{
    const std::string spaces(indent, ' ');
    output << "{\n"
           << spaces << "  \"median_us_per_batch_call\": " << summary.median_us << ",\n"
           << spaces << "  \"mad_us_per_batch_call\": " << summary.mad_us << ",\n"
           << spaces << "  \"minimum_us_per_batch_call\": " << summary.minimum_us << ",\n"
           << spaces << "  \"maximum_us_per_batch_call\": " << summary.maximum_us << ",\n";
    if (retain_samples)
    {
        output << spaces << "  \"samples_us_per_batch_call\": [";
        for (size_t i = 0; i < summary.samples_us.size(); ++i)
        {
            if (i != 0)
                output << ", ";
            output << summary.samples_us[i];
        }
        output << "],\n";
    }
    output << spaces << "  \"" << input_name << "\": ";
    WriteOptionalRate(output, input_bytes, summary.median_us);
    output << ",\n" << spaces << "  \"" << output_name << "\": ";
    WriteOptionalRate(output, output_bytes, summary.median_us);
    output << "\n" << spaces << '}';
}

static void WriteSetupSummary(
    std::ostream& output,
    const Summary& summary,
    unsigned indent,
    bool retain_samples)
{
    const std::string spaces(indent, ' ');
    output << "{\n"
           << spaces << "  \"median_us\": " << summary.median_us << ",\n"
           << spaces << "  \"mad_us\": " << summary.mad_us << ",\n"
           << spaces << "  \"minimum_us\": " << summary.minimum_us << ",\n"
           << spaces << "  \"maximum_us\": " << summary.maximum_us;
    if (retain_samples)
    {
        output << ",\n" << spaces << "  \"samples_us\": [";
        for (size_t i = 0; i < summary.samples_us.size(); ++i)
        {
            if (i != 0)
                output << ", ";
            output << summary.samples_us[i];
        }
        output << ']';
    }
    output << "\n" << spaces << '}';
}

static void WriteAmortizedDecodeSummary(
    std::ostream& output,
    const Summary& setup,
    const Summary& execution,
    size_t reuse,
    uint64_t offered_input_bytes,
    uint64_t repaired_output_bytes,
    unsigned indent)
{
    const std::string spaces(indent, ' ');
    const double microseconds = execution.median_us +
        setup.median_us / static_cast<double>(reuse);
    output << "{\n"
           << spaces << "  \"reuse_count\": " << reuse << ",\n"
           << spaces << "  \"derived_median_us_per_batch_call\": " << microseconds << ",\n"
           << spaces << "  \"offered_received_GB_per_s\": ";
    WriteOptionalRate(output, offered_input_bytes, microseconds);
    output << ",\n" << spaces << "  \"repaired_output_GB_per_s\": ";
    WriteOptionalRate(output, repaired_output_bytes, microseconds);
    output << "\n" << spaces << '}';
}

static std::string LegacyUnavailableReason(
    const Options& options,
    const leo2_codec* codec)
{
    if (leo2_codec_profile(codec) != LEO2_PROFILE_LEGACY_HIGH_V1)
        return "old Leopard only defines the legacy high wire profile";
    if ((options.bytes & 63u) != 0)
        return "old Leopard requires shard bytes divisible by 64";
    if (options.r > options.k)
        return "old Leopard requires R <= K";
    const leo2_field legacy_field = leo2_codec_parent_count(codec) <= 256
        ? LEO2_FIELD_GF8 : LEO2_FIELD_GF16;
    if (leo2_codec_field(codec) != legacy_field)
        return "the selected field differs from old Leopard's automatic field";
    if (leo_encode_work_count(options.k, options.r) == 0 ||
        leo_decode_work_count(options.k, options.r) == 0)
        return "old Leopard rejected the requested counts";
    return std::string();
}

static bool LowP32B64TerminalRouteExpected(const Options& options)
{
    return options.low_p32_b64_terminal_mode == 1 &&
        options.k == 32 && options.r == 32 && options.bytes == 64 &&
        options.losses >= 9 && options.losses <= 32;
}

static bool LowP128B64TerminalRouteExpected(const Options& options)
{
    if (options.low_p128_b64_terminal_mode != 1 || options.bytes != 64)
        return false;
    return (options.k == 95 && options.r == 95 &&
               (options.losses == 47 || options.losses == 94 ||
                options.losses == 95)) ||
           (options.k == 128 && options.r == 128 &&
               (options.losses == 64 || options.losses == 127 ||
                options.losses == 128));
}

static bool LowP16PartialDirectOutputRouteExpected(
    const Options& options,
    const leo2_codec* codec)
{
    const uint32_t partial = options.r & 15U;
    return options.low_p16_partial_direct_output_mode == 1 &&
        leo2_codec_profile(codec) == LEO2_PROFILE_LOW_V1 &&
        leo2_codec_field(codec) == LEO2_FIELD_GF8 &&
        leo2_codec_padded_side(codec) == 16 &&
        (partial == 4 || partial == 8 || partial == 12);
}

static int Run(const Options& options)
{
    if (options.low_p16_partial_direct_output_mode >= 0 &&
        !leopard2_internal::
            SetLowP16PartialDirectOutputEnabledForDiagnostics(
                options.low_p16_partial_direct_output_mode == 1))
        Fail("cannot set the low P16 partial-output attribution mode");
    if (options.low_p32_b64_terminal_mode >= 0 &&
        !leopard2_internal::SetLowP32B64TerminalEnabledForDiagnostics(
            options.low_p32_b64_terminal_mode == 1))
        Fail("cannot set the low P32/B64 terminal attribution mode");
    if (options.low_p128_b64_terminal_mode >= 0 &&
        !leopard2_internal::SetLowP128B64TerminalEnabledForDiagnostics(
            options.low_p128_b64_terminal_mode == 1))
        Fail("cannot set the low P128/B64 terminal attribution mode");
    if (options.one_shot_plan_setup_mode >= 0 &&
        !leopard2_internal::SetOneShotPlanSetupModeForDiagnostics(
            static_cast<unsigned>(options.one_shot_plan_setup_mode)))
        Fail("cannot set the one-shot plan-setup attribution mode");
    if (options.r1_small_reduction_mode >= 0 &&
        !leopard2_internal::SetR1FixedAVX2XorModeForDiagnostics(0))
    {
        Fail("cannot disable the fixed AVX2 R=1 reducer for "
             "small-reduction attribution");
    }
    if (options.r1_small_reduction_mode >= 0 &&
        !leopard2_internal::SetR1SmallReductionModeForDiagnostics(
            static_cast<unsigned>(options.r1_small_reduction_mode)))
        Fail("cannot set the R=1 small-reduction attribution mode");
    if (options.r1_fixed_avx2_mode >= 0 &&
        !leopard2_internal::SetR1SmallReductionModeForDiagnostics(0))
        Fail("cannot disable R=1 small-reduction attribution");
    if (options.r1_fixed_avx2_mode >= 0 &&
        !leopard2_internal::SetR1FixedAVX2XorModeForDiagnostics(
            static_cast<unsigned>(options.r1_fixed_avx2_mode)))
        Fail("cannot set the fixed AVX2 R=1 attribution mode");
    if (options.k8r3r4_t4_terminal_mode >= 0 &&
        !leopard2_internal::
            SetK8R3R4T4TerminalEnabledForDiagnostics(
                options.k8r3r4_t4_terminal_mode == 1))
        Fail("cannot set the K8/R=3..4 T=4 terminal attribution mode");
    if (options.balanced_b64_terminal_mode >= 0 &&
        !leopard2_internal::SetBalancedB64TerminalEnabledForDiagnostics(
            options.balanced_b64_terminal_mode == 1))
        Fail("cannot set the balanced B64 terminal attribution mode");
    if (options.k65r65_b64_packed_terminal_mode >= 0 &&
        !leopard2_internal::
            SetK65R65B64PackedTerminalEnabledForDiagnostics(
                options.k65r65_b64_packed_terminal_mode == 1))
    {
        Fail("cannot set the K65/R65/B64 packed-terminal attribution mode");
    }
    if (options.k65r65_b64_avx512_gfni_mode >= 0 &&
        !leopard2_internal::
            SetK65R65B64AVX512GFNIEnabledForDiagnostics(
                options.k65r65_b64_avx512_gfni_mode == 1))
    {
        Fail("cannot set the K65/R65/B64 AVX-512/GFNI attribution mode");
    }
    if (options.k65r65_t128_avx512_gfni_mode >= 0 &&
        !leopard2_internal::
            SetK65R65T128AVX512GFNIEnabledForDiagnostics(
                options.k65r65_t128_avx512_gfni_mode == 1))
    {
        Fail("cannot set the K65/R65/T128 AVX-512/GFNI attribution mode");
    }
    if (options.k16r16_b64_avx512_gfni_mode >= 0 &&
        !leopard2_internal::
            SetK16R16B64AVX512GFNIEnabledForDiagnostics(
                options.k16r16_b64_avx512_gfni_mode == 1))
    {
        Fail("cannot set the K16/R16/B64 AVX-512/GFNI attribution mode");
    }
    if (options.auto_gf16_gfni_encode_mode >= 0 &&
        !leopard2_internal::SetAutoGF16GFNIEncodeEnabledForDiagnostics(
            options.auto_gf16_gfni_encode_mode == 1))
    {
        Fail("cannot set the AUTO GF16 GFNI encode attribution mode");
    }
    if (options.k62r8_b64_fused_mode >= 0 &&
        !leopard2_internal::SetK62R8B64FusedEnabledForDiagnostics(
            options.k62r8_b64_fused_mode == 1))
        Fail("cannot set the K62/R8/B64 fused attribution mode");
    if (options.k66r16_b64_tail_mode >= 0 &&
        !leopard2_internal::SetK66R16B64TailEnabledForDiagnostics(
            options.k66r16_b64_tail_mode == 1))
        Fail("cannot set the K66/R16/B64 tail attribution mode");
    if (options.high_t16_prepared_terminal_mode >= 0 &&
        !leopard2_internal::SetHighT16PreparedTerminalEnabledForDiagnostics(
            options.high_t16_prepared_terminal_mode == 1))
        Fail("cannot set the high T16 prepared terminal attribution mode");
    if (options.high_t8_two_block_b64_terminal_mode >= 0 &&
        !leopard2_internal::
            SetHighT8TwoBlockB64PackedTerminalEnabledForDiagnostics(
                options.high_t8_two_block_b64_terminal_mode == 1))
    {
        Fail("cannot set the high T8 two-block B64 packed terminal "
             "attribution mode");
    }
    if (options.high_t8_two_block_b256_terminal_mode >= 0 &&
        !leopard2_internal::
            SetHighT8TwoBlockB256PackedTerminalEnabledForDiagnostics(
                options.high_t8_two_block_b256_terminal_mode == 1))
    {
        Fail("cannot set the high T8 two-block B256 packed terminal "
             "attribution mode");
    }
    if (options.high_t8_two_block_b1024_terminal_mode >= 0 &&
        !leopard2_internal::
            SetHighT8TwoBlockB1024PackedTerminalEnabledForDiagnostics(
                options.high_t8_two_block_b1024_terminal_mode == 1))
    {
        Fail("cannot set the high T8 exact-neighbor B1024 packed terminal "
             "attribution mode");
    }
    if (options.disable_t8_full_parity_terminal &&
        !leopard2_internal::
            SetT8FullParityTerminalEnabledForDiagnostics(false))
        Fail("cannot disable the T=8 full-parity terminal for attribution");
    if (options.disable_k16r8_b256_terminal &&
        !leopard2_internal::SetK16R8B256TerminalEnabledForDiagnostics(false))
        Fail("cannot disable the K16/R8/256-byte terminal for attribution");
    if (options.disable_k9r5_b256_terminal &&
        !leopard2_internal::SetK9R5B256TerminalEnabledForDiagnostics(false))
        Fail("cannot disable the K9/R5/256-byte terminal for attribution");
    if (options.disable_k9r5_b1024_terminal &&
        !leopard2_internal::SetK9R5B1024TerminalEnabledForDiagnostics(false))
        Fail("cannot disable the K9/R5/1024-byte terminal for attribution");
    if (options.disable_k9r6r8_b256_terminal &&
        !leopard2_internal::SetK9R6R8B256TerminalEnabledForDiagnostics(false))
        Fail("cannot disable the K9/R=6..8/256-byte terminal for attribution");
#if LEO2_EXPERIMENT_HIGH_T16_Q2_B64_FUSED
    if (options.disable_high_t16_q2_b64_fused &&
        !leopard2_internal::
            SetHighT16Q2B64FusedEnabledForDiagnostics(false))
        Fail("cannot disable the high T16 q=2 B1..64/256 fused path for attribution");
#endif
    leo2_context_options context_options;
    memset(&context_options, 0, sizeof(context_options));
    context_options.struct_size = sizeof(context_options);
    context_options.backend = options.backend;
    context_options.thread_count = options.threads;
    leo2_context* context = NULL;
    RequireLeo2(leo2_context_create(&context_options, &context), "context create");
    if (options.gf8_avx2_walsh_locator_mode >= 0 &&
        !leopard2_internal::
            SetContextGF8AVX2WalshLocatorEnabledForDiagnostics(
                context, options.gf8_avx2_walsh_locator_mode == 1))
        Fail("cannot set the GF8 AVX2 Walsh-locator attribution mode");
    if (options.small_dual_regular_fallback_mode >= 0 &&
        !leopard2_internal::
            SetContextSmallDualRegularFallbackEnabledForDiagnostics(
                context,
                options.small_dual_regular_fallback_mode == 1))
    {
        Fail("cannot set the small-dual regular-fallback attribution mode");
    }
#if defined(LEO2_BENCHMARK_PREVALIDATED_BATCH)
    if (options.disable_high_t4_binding)
    {
        const bool disabled =
            leopard2_internal::
                SetContextHighT4BatchBindingEnabledForDiagnostics(
                    context, false);
        if (!disabled)
            Fail("cannot disable the T=4 binding for attribution");
    }
#endif

    leo2_codec* codec = NULL;
    leo2_codec_options codec_options;
    memset(&codec_options, 0, sizeof(codec_options));
    codec_options.struct_size = sizeof(codec_options);
    codec_options.flags = 0;
    if (options.force_generic_decode)
        codec_options.flags |= LEO2_CODEC_FORCE_GENERIC_DECODE;
    if (options.force_specialized_decode)
        codec_options.flags |= LEO2_CODEC_FORCE_SPECIALIZED_DECODE;
    if (options.force_tiled_decode)
        codec_options.flags |= LEO2_CODEC_FORCE_TILED_DECODE;
    if (options.force_materialized_decode)
        codec_options.flags |= LEO2_CODEC_FORCE_MATERIALIZED_DECODE;
    RequireLeo2(leo2_codec_create(
        context, options.k, options.r, options.profile, options.field,
        &codec_options, &codec),
        "codec create");
    unsigned k65r65_b64_packed_terminal_mode_latched = 0;
    bool k65r65_b64_packed_terminal_selector_expected_selected = false;
    bool k65r65_b64_packed_terminal_selector_selected = false;
    if (options.k65r65_b64_packed_terminal_mode >= 0)
    {
        const unsigned mode_word = leopard2_internal::
            K65R65B64PackedTerminalModeForDiagnostics();
        if (mode_word != 1U && mode_word != 2U)
            Fail("K65/R65/B64 packed-terminal selector did not latch a "
                 "normalized mode");
        k65r65_b64_packed_terminal_mode_latched =
            mode_word == 1U ? 1U : 0U;
        if (k65r65_b64_packed_terminal_mode_latched !=
            static_cast<unsigned>(options.k65r65_b64_packed_terminal_mode))
        {
            Fail("K65/R65/B64 packed-terminal selector did not latch the "
                 "requested mode");
        }
        k65r65_b64_packed_terminal_selector_expected_selected =
            options.k65r65_b64_packed_terminal_mode == 1 &&
            options.k == 65 && options.r == 65 && options.bytes == 64;
        k65r65_b64_packed_terminal_selector_selected = leopard2_internal::
            K65R65B64PackedTerminalSelectedForDiagnostics(
                codec, options.bytes);
        if (k65r65_b64_packed_terminal_selector_selected !=
            k65r65_b64_packed_terminal_selector_expected_selected)
        {
            Fail("K65/R65/B64 packed-terminal production selector differs "
                 "from the requested diagnostic mode");
        }
    }
    unsigned k65r65_b64_avx512_gfni_mode_latched = 0;
    bool k65r65_b64_avx512_gfni_kernel_qualified = false;
    bool k65r65_b64_avx512_gfni_selector_expected_selected = false;
    bool k65r65_b64_avx512_gfni_selector_selected = false;
    unsigned k65r65_b64_avx512_gfni_observed_call_count = 0;
    if (options.k65r65_b64_avx512_gfni_mode >= 0)
    {
        const unsigned mode_word = leopard2_internal::
            K65R65B64AVX512GFNIModeForDiagnostics();
        if (mode_word != 1U && mode_word != 2U)
        {
            Fail("K65/R65/B64 AVX-512/GFNI selector did not latch a "
                 "normalized mode");
        }
        k65r65_b64_avx512_gfni_mode_latched =
            mode_word == 1U ? 1U : 0U;
        if (k65r65_b64_avx512_gfni_mode_latched !=
            static_cast<unsigned>(options.k65r65_b64_avx512_gfni_mode))
        {
            Fail("K65/R65/B64 AVX-512/GFNI selector did not latch the "
                 "requested mode");
        }
        k65r65_b64_avx512_gfni_kernel_qualified = leopard2_internal::
            K65R65B64AVX512GFNIAvailableForDiagnostics(
                codec, options.bytes);
        const bool packed_terminal_selected = leopard2_internal::
            K65R65B64PackedTerminalSelectedForDiagnostics(
                codec, options.bytes);
        k65r65_b64_avx512_gfni_selector_expected_selected =
            options.k65r65_b64_avx512_gfni_mode == 1 &&
            k65r65_b64_avx512_gfni_kernel_qualified &&
            packed_terminal_selected;
        k65r65_b64_avx512_gfni_selector_selected = leopard2_internal::
            K65R65B64AVX512GFNISelectedForDiagnostics(
                codec, options.bytes);
        if (k65r65_b64_avx512_gfni_selector_selected !=
            k65r65_b64_avx512_gfni_selector_expected_selected)
        {
            Fail("K65/R65/B64 AVX-512/GFNI production selector differs "
                 "from the requested diagnostic mode and runtime gate");
        }
    }
    unsigned k65r65_t128_avx512_gfni_mode_latched = 0;
    bool k65r65_t128_avx512_gfni_kernel_qualified = false;
    bool k65r65_t128_avx512_gfni_selector_expected_selected = false;
    bool k65r65_t128_avx512_gfni_selector_selected = false;
    unsigned k65r65_t128_avx512_gfni_observed_call_count = 0;
    size_t k65r65_t128_avx512_gfni_observed_vector_tile_count = 0;
    if (options.k65r65_t128_avx512_gfni_mode >= 0)
    {
        const unsigned mode_word = leopard2_internal::
            K65R65T128AVX512GFNIModeForDiagnostics();
        if (mode_word != 1U && mode_word != 2U)
        {
            Fail("K65/R65/T128 AVX-512/GFNI selector did not latch a "
                 "normalized mode");
        }
        k65r65_t128_avx512_gfni_mode_latched =
            mode_word == 1U ? 1U : 0U;
        if (k65r65_t128_avx512_gfni_mode_latched !=
            static_cast<unsigned>(options.k65r65_t128_avx512_gfni_mode))
        {
            Fail("K65/R65/T128 AVX-512/GFNI selector did not latch the "
                 "requested mode");
        }
        k65r65_t128_avx512_gfni_kernel_qualified = leopard2_internal::
            K65R65T128AVX512GFNILargerAvailableForDiagnostics(codec);
        k65r65_t128_avx512_gfni_selector_expected_selected =
            options.k65r65_t128_avx512_gfni_mode == 1 &&
            k65r65_t128_avx512_gfni_kernel_qualified &&
            options.k == 65 && options.r == 65 &&
            leo2_context_backend(context) == LEO2_BACKEND_AVX2 &&
            IsK65R65T128AVX512GFNITargetBytes(options.bytes);
        k65r65_t128_avx512_gfni_selector_selected = leopard2_internal::
            K65R65T128AVX512GFNILargerSelectedForDiagnostics(
                codec, options.bytes);
        if (k65r65_t128_avx512_gfni_selector_selected !=
            k65r65_t128_avx512_gfni_selector_expected_selected)
        {
            Fail("K65/R65/T128 AVX-512/GFNI production selector differs "
                 "from the requested diagnostic mode and runtime gate");
        }
    }
    unsigned k16r16_b64_avx512_gfni_mode_latched = 0;
    bool k16r16_b64_avx512_gfni_kernel_available = false;
    bool k16r16_b64_avx512_gfni_kernel_qualified = false;
    bool k16r16_b64_avx512_gfni_selector_expected_selected = false;
    bool k16r16_b64_avx512_gfni_selector_selected = false;
    unsigned k16r16_b64_avx512_gfni_observed_call_count = 0;
    if (options.k16r16_b64_avx512_gfni_mode >= 0)
    {
        const unsigned mode_word = leopard2_internal::
            K16R16B64AVX512GFNIModeForDiagnostics();
        if (mode_word != 1U && mode_word != 2U)
        {
            Fail("K16/R16/B64 AVX-512/GFNI selector did not latch a "
                 "normalized mode");
        }
        k16r16_b64_avx512_gfni_mode_latched =
            mode_word == 1U ? 1U : 0U;
        if (k16r16_b64_avx512_gfni_mode_latched !=
            static_cast<unsigned>(options.k16r16_b64_avx512_gfni_mode))
        {
            Fail("K16/R16/B64 AVX-512/GFNI selector did not latch the "
                 "requested mode");
        }
        k16r16_b64_avx512_gfni_kernel_available = leopard2_internal::
            K16R16B64AVX512GFNIAvailableForDiagnostics(codec);
        k16r16_b64_avx512_gfni_kernel_qualified =
            k16r16_b64_avx512_gfni_kernel_available;
        k16r16_b64_avx512_gfni_selector_expected_selected =
            options.k16r16_b64_avx512_gfni_mode == 1 &&
            k16r16_b64_avx512_gfni_kernel_qualified &&
            options.k == 16 && options.r == 16 && options.bytes == 64 &&
            leo2_codec_profile(codec) == LEO2_PROFILE_LEGACY_HIGH_V1 &&
            leo2_codec_field(codec) == LEO2_FIELD_GF8 &&
            leo2_codec_padded_side(codec) == 16 &&
            leo2_context_backend(context) == LEO2_BACKEND_AVX2;
        k16r16_b64_avx512_gfni_selector_selected = leopard2_internal::
            K16R16B64AVX512GFNISelectedForDiagnostics(
                codec, options.bytes);
        if (k16r16_b64_avx512_gfni_selector_selected !=
            k16r16_b64_avx512_gfni_selector_expected_selected)
        {
            Fail("K16/R16/B64 AVX-512/GFNI production selector differs "
                 "from the requested diagnostic mode and runtime gate");
        }
    }
    unsigned auto_gf16_gfni_encode_mode_latched = 0;
    bool auto_gf16_gfni_encode_kernel_available = false;
    bool auto_gf16_gfni_encode_kernel_qualified = false;
    bool auto_gf16_gfni_encode_selector_expected_selected = false;
    bool auto_gf16_gfni_encode_selector_selected = false;
    unsigned auto_gf16_gfni_encode_observed_call_count = 0;
    leo2_backend auto_gf16_gfni_encode_backend =
        leo2_context_backend(context);
    if (options.auto_gf16_gfni_encode_mode >= 0)
    {
        const unsigned mode_word = leopard2_internal::
            AutoGF16GFNIEncodeModeForDiagnostics();
        if (mode_word != 1U && mode_word != 2U)
        {
            Fail("AUTO GF16 GFNI encode selector did not latch a "
                 "normalized mode");
        }
        auto_gf16_gfni_encode_mode_latched =
            mode_word == 1U ? 1U : 0U;
        if (auto_gf16_gfni_encode_mode_latched !=
            static_cast<unsigned>(options.auto_gf16_gfni_encode_mode))
        {
            Fail("AUTO GF16 GFNI encode selector did not latch the "
                 "requested mode");
        }
        auto_gf16_gfni_encode_kernel_available =
            options.auto_gf16_gfni_encode_mode == 1 &&
            leopard2_internal::
                AutoGF16GFNIEncodeAvailableForDiagnostics(codec);
        auto_gf16_gfni_encode_kernel_qualified =
            auto_gf16_gfni_encode_kernel_available;
        const bool auto_gf16_gfni_boundaries_enabled =
            leopard2_internal::AutoGF16GFNIBoundariesEnabledForDiagnostics();
        const bool auto_gf16_gfni_r19932_enabled =
            leopard2_internal::AutoGF16GFNIR19932EnabledForDiagnostics();
        const bool auto_gf16_gfni_cell_selected =
            (options.r == 200U && options.bytes == 64U * 1024U) ||
            (auto_gf16_gfni_boundaries_enabled &&
             ((options.r == 199U && options.bytes == 64U * 1024U) ||
              (options.r == 200U && options.bytes == 32U * 1024U) ||
              (auto_gf16_gfni_r19932_enabled &&
               options.r == 199U && options.bytes == 32U * 1024U)));
        auto_gf16_gfni_encode_selector_expected_selected =
            options.auto_gf16_gfni_encode_mode == 1 &&
            auto_gf16_gfni_encode_kernel_qualified &&
            options.k == 1000 && auto_gf16_gfni_cell_selected &&
            options.profile == LEO2_PROFILE_LEGACY_HIGH_V1 &&
            options.field == LEO2_FIELD_GF16 &&
            options.backend == LEO2_BACKEND_AUTO &&
            leo2_codec_profile(codec) == LEO2_PROFILE_LEGACY_HIGH_V1 &&
            leo2_codec_field(codec) == LEO2_FIELD_GF16 &&
            leo2_codec_padded_side(codec) == 256U &&
            leo2_context_backend(context) == LEO2_BACKEND_AVX2;
        auto_gf16_gfni_encode_selector_selected = leopard2_internal::
            AutoGF16GFNIEncodeSelectedForDiagnostics(codec, options.bytes);
        if (auto_gf16_gfni_encode_selector_selected !=
            auto_gf16_gfni_encode_selector_expected_selected)
        {
            Fail("AUTO GF16 GFNI encode production selector differs from "
                 "the requested diagnostic mode and runtime gate");
        }
        if (auto_gf16_gfni_encode_selector_selected)
            auto_gf16_gfni_encode_backend = LEO2_BACKEND_GFNI;
    }
    leopard2_internal::CodecR1ReductionPathInfo r1_reduction_path_info = {};
    if ((options.r1_small_reduction_mode >= 0 ||
         options.r1_fixed_avx2_mode >= 0) &&
        !leopard2_internal::GetCodecR1ReductionPathInfo(
            codec, options.bytes, &r1_reduction_path_info))
        Fail("R=1 reduction-path introspection failed");
#if defined(LEO2_HIGH_LOW_DUALITY_ATTRIBUTION)
    if (options.force_translated_low || options.force_native_high)
    {
        RequireLeo2(leo2_test_codec_set_decode_mode(
            codec, options.force_translated_low
                ? LEO2_TEST_DECODE_FORCE_TRANSLATED_LOW
                : LEO2_TEST_DECODE_FORCE_NATIVE_HIGH),
            "force attributed decoder");
    }
#endif
#if defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION)
    if (leo2_test_codec_translated_low_capable(codec))
    {
        RequireLeo2(leo2_test_codec_set_decode_mode(
            codec, LEO2_TEST_DECODE_FORCE_NATIVE_HIGH),
            "force native high evaluator attribution");
    }
#endif

    size_t encode_scratch_bytes = 0;
    size_t decode_scratch_bytes = 0;
    size_t one_shot_decode_scratch_bytes = 0;
    RequireLeo2(leo2_encode_scratch_size(codec, options.bytes, &encode_scratch_bytes),
        "encode scratch query");
    if (options.measure_one_shot_decode)
    {
        RequireLeo2(leo2_decode_scratch_size(
            codec, options.bytes, &one_shot_decode_scratch_bytes),
            "one-shot decode scratch query");
    }

    const std::vector<uint32_t> losses = SelectLosses(options);
    std::vector<uint8_t> original_present(options.k, 1);
    std::vector<uint8_t> recovery_present(options.r, 1);
    for (size_t i = 0; i < losses.size(); ++i)
        original_present[losses[i]] = 0;

    leo2_decode_plan* plan = NULL;
    RequireLeo2(leo2_decode_plan_create(
        codec, &original_present[0], &recovery_present[0], &plan), "decode plan create");
    leopard2_internal::DecodePlanPrunedScheduleInfo
        reusable_plan_schedule_info = {};
    if ((options.small_dual_regular_fallback_mode >= 0 ||
         options.report_decode_path) &&
        !leopard2_internal::GetDecodePlanPrunedScheduleInfo(
            plan, &reusable_plan_schedule_info))
    {
        Fail("reusable small-dual schedule introspection failed");
    }
#if defined(LEO2_HIGH_LOW_DUALITY_ATTRIBUTION)
    if ((options.force_translated_low || options.force_native_high) &&
        leo2_test_decode_plan_uses_translated_low(plan) !=
            (options.force_translated_low ? 1 : 0))
        Fail("decode plan did not capture translated-low attribution mode");
#endif
    RequireLeo2(leo2_decode_plan_scratch_size(plan, options.bytes, &decode_scratch_bytes),
        "decode scratch query");

    leo2_decode_plan* one_shot_transient_plan = NULL;
    size_t one_shot_transient_scratch_bytes = 0;
    AlignedBuffer one_shot_transient_scratch;
    leopard2_internal::DecodePathInfo one_shot_transient_path_info = {};
    leopard2_internal::DecodePlanPrunedScheduleInfo
        one_shot_transient_schedule_info = {};
    if (options.one_shot_plan_setup_mode >= 0)
    {
        RequireLeo2(
            leopard2_internal::CreateOneShotTransformPlanForDiagnostics(
                codec, options.bytes, &original_present[0],
                &recovery_present[0], &one_shot_transient_plan),
            "one-shot transient decode plan create");
        RequireLeo2(leo2_decode_plan_scratch_size(
            one_shot_transient_plan, options.bytes,
            &one_shot_transient_scratch_bytes),
            "one-shot transient decode scratch query");
        if (one_shot_transient_scratch_bytes > one_shot_decode_scratch_bytes)
            Fail("transient one-shot plan exceeds public scratch query");
        one_shot_transient_scratch.Reset(one_shot_transient_scratch_bytes);
        RequireLeo2(leopard2_internal::GetDecodePlanPathInfo(
            one_shot_transient_plan, options.bytes, false,
            &one_shot_transient_path_info),
            "one-shot transient decode path introspection");
        if (!leopard2_internal::GetDecodePlanPrunedScheduleInfo(
                one_shot_transient_plan,
                &one_shot_transient_schedule_info))
            Fail("one-shot transient schedule introspection failed");
    }

    leopard2_internal::DecodePathInfo decode_path_info;
    if (options.report_decode_path)
    {
        RequireLeo2(leopard2_internal::GetDecodePlanPathInfo(
            plan, options.bytes, options.batch > 1, &decode_path_info),
            "decode path introspection");
    }

#if defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION)
    PrepareHighEvaluatorAttribution(options);
#endif

    std::vector<std::unique_ptr<Stripe> > stripes;
    stripes.reserve(options.batch);
    std::vector<leo2_encode_batch_item> encode_items(options.batch);
    std::vector<leo2_decode_batch_item> decode_items(options.batch);
    for (size_t i = 0; i < options.batch; ++i)
    {
        stripes.push_back(std::unique_ptr<Stripe>(new Stripe));
        InitializeStripe(*stripes.back(), options, losses, i,
            encode_scratch_bytes, decode_scratch_bytes);
        Stripe& stripe = *stripes.back();
        stripe.one_shot_decode_scratch.Reset(
            one_shot_decode_scratch_bytes);
        encode_items[i].shard_bytes = options.bytes;
        encode_items[i].original = &stripe.original[0];
        encode_items[i].recovery = &stripe.recovery_output[0];
        encode_items[i].scratch = stripe.encode_scratch.data();
        encode_items[i].scratch_bytes = stripe.encode_scratch.size();
        decode_items[i].shard_bytes = options.bytes;
        decode_items[i].original = &stripe.received_original[0];
        decode_items[i].recovery = &stripe.received_recovery[0];
        decode_items[i].restored_original = &stripe.restored[0];
        decode_items[i].scratch = stripe.decode_scratch.data();
        decode_items[i].scratch_bytes = stripe.decode_scratch.size();
    }

    size_t encode_batch_preflight_bytes = 0;
    size_t decode_batch_preflight_bytes = 0;
    RequireLeo2(leo2_encode_batch_preflight_scratch_size(
        codec, encode_items.size(), &encode_batch_preflight_bytes),
        "encode batch preflight scratch query");
    RequireLeo2(leo2_decode_plan_batch_preflight_scratch_size(
        plan, decode_items.size(), &decode_batch_preflight_bytes),
        "decode batch preflight scratch query");
    if ((options.r1_small_reduction_mode >= 0 ||
         options.r1_fixed_avx2_mode >= 0) &&
        (encode_batch_preflight_bytes != 0 ||
         decode_batch_preflight_bytes != 0))
    {
        Fail("R=1 attribution requires the ordinary one-item batch APIs "
             "without batch-preflight scratch");
    }
    if ((options.k65r65_b64_packed_terminal_mode >= 0 ||
         options.k65r65_b64_avx512_gfni_mode >= 0) &&
        encode_batch_preflight_bytes != 0)
    {
        Fail("K65/R65/B64 attribution requires the ordinary one-item encode "
             "batch API without batch-preflight scratch");
    }
    if (options.k65r65_t128_avx512_gfni_mode >= 0 &&
        encode_batch_preflight_bytes != 0)
    {
        Fail("K65/R65/T128 attribution requires the ordinary one-item "
             "encode batch API without batch-preflight scratch");
    }
    if (options.k16r16_b64_avx512_gfni_mode >= 0 &&
        encode_batch_preflight_bytes != 0)
    {
        Fail("K16/R16/B64 attribution requires the ordinary one-item "
             "encode batch API without batch-preflight scratch");
    }
    if (options.auto_gf16_gfni_encode_mode >= 0 &&
        encode_batch_preflight_bytes != 0)
    {
        Fail("AUTO GF16 GFNI encode attribution requires the ordinary "
             "one-item encode batch API without batch-preflight scratch");
    }
    AlignedBuffer encode_batch_preflight(encode_batch_preflight_bytes);
    AlignedBuffer decode_batch_preflight(decode_batch_preflight_bytes);
    leo2_encode_batch_binding* encode_batch_binding = NULL;
    leo2_decode_batch_binding* decode_batch_binding = NULL;
#if defined(LEO2_BENCHMARK_PREVALIDATED_BATCH)
    const Summary encode_binding_setup = Measure(
        options.iterations, 1, options.retain_samples, [&]() {
        leo2_encode_batch_binding* temporary = NULL;
        RequireLeo2(leo2_encode_batch_binding_create(
            codec, &encode_items[0], encode_items.size(), &temporary),
            "timed encode batch binding create");
        leo2_encode_batch_binding_destroy(temporary);
    });
    const Summary decode_binding_setup = Measure(
        options.iterations, 1, options.retain_samples, [&]() {
        leo2_decode_batch_binding* temporary = NULL;
        RequireLeo2(leo2_decode_batch_binding_create(
            plan, &decode_items[0], decode_items.size(), &temporary),
            "timed decode batch binding create");
        leo2_decode_batch_binding_destroy(temporary);
    });
    RequireLeo2(leo2_encode_batch_binding_create(
        codec, &encode_items[0], encode_items.size(),
        &encode_batch_binding), "encode batch binding create");
    RequireLeo2(leo2_decode_batch_binding_create(
        plan, &decode_items[0], decode_items.size(),
        &decode_batch_binding), "decode batch binding create");
#endif
    const auto run_encode_batch = [&]() {
        const leo2_result result = encode_batch_preflight_bytes == 0
            ? leo2_encode_batch(
                codec, &encode_items[0], encode_items.size())
            : leo2_encode_batch_with_preflight_scratch(
                codec, &encode_items[0], encode_items.size(),
                encode_batch_preflight.data(),
                encode_batch_preflight.size());
        RequireLeo2(result, "encode batch");
    };
    const auto run_one_shot_encode = [&]() {
        for (size_t i = 0; i < stripes.size(); ++i)
        {
            Stripe& stripe = *stripes[i];
            RequireLeo2(leo2_encode(
                codec, options.bytes,
                &stripe.original[0], &stripe.recovery_output[0],
                stripe.encode_scratch.data(),
                stripe.encode_scratch.size()),
                "one-shot encode");
        }
    };
    const auto run_decode_batch = [&]() {
#if defined(LEO2_BENCHMARK_PREVALIDATED_BATCH)
        const leo2_result result =
            leo2_decode_batch_binding_execute(decode_batch_binding);
#else
        const leo2_result result = decode_batch_preflight_bytes == 0
            ? leo2_decode_plan_execute_batch(
                plan, &decode_items[0], decode_items.size())
            : leo2_decode_plan_execute_batch_with_preflight_scratch(
                plan, &decode_items[0], decode_items.size(),
                decode_batch_preflight.data(),
                decode_batch_preflight.size());
#endif
        RequireLeo2(result, "decode batch");
    };
    const auto run_one_shot_decode = [&]() {
        for (size_t i = 0; i < stripes.size(); ++i)
        {
            Stripe& stripe = *stripes[i];
            RequireLeo2(leo2_decode(
                codec, options.bytes,
                &original_present[0], &recovery_present[0],
                &stripe.received_original[0],
                &stripe.received_recovery[0],
                &stripe.restored[0],
                stripe.one_shot_decode_scratch.data(),
                stripe.one_shot_decode_scratch.size()),
                "one-shot decode");
        }
    };
    const auto run_one_shot_transient_execution = [&]() {
        if (!one_shot_transient_plan || stripes.size() != 1)
            Fail("transient one-shot execution requires its one-stripe plan");
        Stripe& stripe = *stripes[0];
        RequireLeo2(
            leopard2_internal::ExecuteOneShotTransformPlanForDiagnostics(
                one_shot_transient_plan, options.bytes,
                &original_present[0], &recovery_present[0],
                &stripe.received_original[0], &stripe.received_recovery[0],
                &stripe.restored[0], one_shot_transient_scratch.data(),
                one_shot_transient_scratch.size()),
            "one-shot transient decode execution");
    };
    const auto run_encode_batch_execution = [&]() {
#if defined(LEO2_BENCHMARK_PREVALIDATED_BATCH)
        RequireLeo2(leo2_encode_batch_binding_execute(
            encode_batch_binding), "encode batch binding execute");
#else
        run_encode_batch();
#endif
    };

    const bool extended_schema = options.skip_legacy || options.retain_samples ||
        options.report_decode_path || options.report_direct_executor ||
        options.attest_source || options.measure_one_shot_encode ||
        options.measure_one_shot_decode ||
        options.one_shot_plan_setup_mode >= 0 ||
        options.low_p32_b64_terminal_mode >= 0 ||
        options.low_p128_b64_terminal_mode >= 0 ||
        options.low_p16_partial_direct_output_mode >= 0 ||
        options.small_dual_regular_fallback_mode >= 0 ||
        options.r1_small_reduction_mode >= 0 ||
        options.r1_fixed_avx2_mode >= 0 ||
        options.balanced_b64_terminal_mode >= 0 ||
        options.k65r65_b64_packed_terminal_mode >= 0 ||
        options.k65r65_b64_avx512_gfni_mode >= 0 ||
        options.k65r65_t128_avx512_gfni_mode >= 0 ||
        options.k16r16_b64_avx512_gfni_mode >= 0 ||
        options.auto_gf16_gfni_encode_mode >= 0 ||
        options.k62r8_b64_fused_mode >= 0 ||
        options.k66r16_b64_tail_mode >= 0 ||
        options.high_t16_prepared_terminal_mode >= 0 ||
        options.high_t8_two_block_b64_terminal_mode >= 0 ||
        options.high_t8_two_block_b256_terminal_mode >= 0 ||
        options.high_t8_two_block_b1024_terminal_mode >= 0 ||
        options.disable_k9r6r8_b256_terminal ||
        options.k8r3r4_t4_terminal_mode == 0;
    const unsigned schema_version =
#if defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION)
        4;
#else
        options.auto_gf16_gfni_encode_mode >= 0 ? 35 :
        options.k16r16_b64_avx512_gfni_mode >= 0 ? 34 :
        options.k65r65_t128_avx512_gfni_mode >= 0 ? 33 :
        options.k65r65_b64_avx512_gfni_mode >= 0 ? 32 :
        options.k65r65_b64_packed_terminal_mode >= 0 ? 31 :
        options.k66r16_b64_tail_mode >= 0 ? 30 :
        options.k62r8_b64_fused_mode >= 0 ? 29 :
        options.high_t8_two_block_b1024_terminal_mode >= 0 ? 28 :
        options.small_dual_regular_fallback_mode >= 0 ? 27 :
        options.high_t8_two_block_b256_terminal_mode >= 0 ? 26 :
        options.high_t8_two_block_b64_terminal_mode >= 0 ? 25 :
        options.high_t16_prepared_terminal_mode >= 0 ? 24 :
        options.balanced_b64_terminal_mode >= 0 ? 22 :
        options.low_p16_partial_direct_output_mode >= 0 ? 21 :
        options.low_p128_b64_terminal_mode >= 0 ? 20 :
        options.low_p32_b64_terminal_mode >= 0 ? 18 :
        options.gf8_avx2_walsh_locator_mode >= 0 ? 16 :
        options.one_shot_plan_setup_mode >= 0 ? 15 :
        options.r1_fixed_avx2_mode >= 0 ? 23 :
        options.r1_small_reduction_mode >= 0 ? 12 :
        options.k8r3r4_t4_terminal_mode == 0 ? 11 :
        options.disable_k9r6r8_b256_terminal ? 10 :
        options.measure_one_shot_decode ? 9 :
        (options.report_direct_executor && options.attest_source) ? 7 :
        options.report_direct_executor ? 6 :
        options.attest_source ? 5 :
        (options.report_decode_path ? 3 : (extended_schema ? 2 : 1));
#endif
    static const uint64_t kFnv1a64Offset = UINT64_C(14695981039346656037);
    uint64_t original_digest = kFnv1a64Offset;
    uint64_t parity_digest = kFnv1a64Offset;
    uint64_t recovered_digest = kFnv1a64Offset;
    bool low_p32_b64_terminal_route_selected = false;
    bool low_p128_b64_terminal_route_selected = false;
    bool low_p16_partial_direct_output_route_selected = false;

    run_encode_batch();
    if (extended_schema)
    {
        for (size_t stripe_index = 0; stripe_index < stripes.size(); ++stripe_index)
        {
            const Stripe& stripe = *stripes[stripe_index];
            original_digest = Fnv1a64Update(original_digest,
                stripe.original_storage.data(),
                CheckedSize(options.k, options.bytes, "original digest"));
            parity_digest = Fnv1a64Update(parity_digest,
                stripe.recovery_storage.data(),
                CheckedSize(options.r, options.bytes, "parity digest"));
        }
    }
    if (options.measure_one_shot_encode ||
        options.r1_small_reduction_mode >= 0 ||
        options.r1_fixed_avx2_mode >= 0)
    {
        for (size_t stripe_index = 0;
             stripe_index < stripes.size(); ++stripe_index)
        {
            Stripe& stripe = *stripes[stripe_index];
            memset(stripe.recovery_storage.data(), 0xa5,
                CheckedSize(options.r, options.bytes,
                    "one-shot parity reset"));
        }
        run_one_shot_encode();
        uint64_t one_shot_parity_digest = kFnv1a64Offset;
        for (size_t stripe_index = 0;
             stripe_index < stripes.size(); ++stripe_index)
        {
            const Stripe& stripe = *stripes[stripe_index];
            one_shot_parity_digest = Fnv1a64Update(
                one_shot_parity_digest,
                stripe.recovery_storage.data(),
                CheckedSize(options.r, options.bytes,
                    "one-shot parity digest"));
        }
        if (one_shot_parity_digest != parity_digest)
            Fail("one-shot and ordinary batch encode parity differ");
    }

    if (options.k65r65_b64_avx512_gfni_mode >= 0)
    {
        k65r65_b64_avx512_gfni_observed_call_count = leopard2_internal::
            K65R65B64AVX512GFNICallCountForDiagnostics();
        if (!leopard2_internal::
                FinishK65R65B64AVX512GFNIRouteProbeForDiagnostics())
        {
            Fail("K65/R65/B64 AVX-512/GFNI route probe did not finish");
        }
        const unsigned expected_call_count =
            k65r65_b64_avx512_gfni_selector_selected ? 2U : 0U;
        if (k65r65_b64_avx512_gfni_observed_call_count !=
            expected_call_count)
        {
            Fail("K65/R65/B64 AVX-512/GFNI actual call count differs "
                 "from the selector contract");
        }
    }
    if (options.k65r65_t128_avx512_gfni_mode >= 0)
    {
        k65r65_t128_avx512_gfni_observed_call_count = leopard2_internal::
            K65R65T128AVX512GFNICallCountForDiagnostics();
        k65r65_t128_avx512_gfni_observed_vector_tile_count =
            leopard2_internal::
                K65R65T128AVX512GFNITileCountForDiagnostics();
        if (!leopard2_internal::
                FinishK65R65T128AVX512GFNIRouteProbeForDiagnostics())
        {
            Fail("K65/R65/T128 AVX-512/GFNI route probe did not finish");
        }
        const unsigned expected_call_count =
            k65r65_t128_avx512_gfni_selector_selected ? 2U : 0U;
        const size_t expected_vector_tile_count =
            k65r65_t128_avx512_gfni_selector_selected
                ? 2U * static_cast<size_t>(options.bytes / 64U)
                : 0U;
        if (k65r65_t128_avx512_gfni_observed_call_count !=
                expected_call_count ||
            k65r65_t128_avx512_gfni_observed_vector_tile_count !=
                expected_vector_tile_count)
        {
            Fail("K65/R65/T128 AVX-512/GFNI actual call/tile counts differ "
                 "from the selector contract");
        }
    }
    if (options.k16r16_b64_avx512_gfni_mode >= 0)
    {
        k16r16_b64_avx512_gfni_observed_call_count = leopard2_internal::
            K16R16B64AVX512GFNICallCountForDiagnostics();
        if (!leopard2_internal::
                FinishK16R16B64AVX512GFNIRouteProbeForDiagnostics())
        {
            Fail("K16/R16/B64 AVX-512/GFNI route probe did not finish");
        }
        const unsigned expected_call_count =
            k16r16_b64_avx512_gfni_selector_selected ? 2U : 0U;
        if (k16r16_b64_avx512_gfni_observed_call_count !=
            expected_call_count)
        {
            Fail("K16/R16/B64 AVX-512/GFNI actual call count differs "
                 "from the selector contract");
        }
    }
    if (options.auto_gf16_gfni_encode_mode >= 0)
    {
        auto_gf16_gfni_encode_observed_call_count = leopard2_internal::
            AutoGF16GFNIEncodeCallCountForDiagnostics();
        if (!leopard2_internal::
                FinishAutoGF16GFNIEncodeRouteProbeForDiagnostics())
        {
            Fail("AUTO GF16 GFNI encode route probe did not finish");
        }
        const unsigned expected_call_count =
            auto_gf16_gfni_encode_selector_selected ? 2U : 0U;
        if (auto_gf16_gfni_encode_observed_call_count !=
            expected_call_count)
        {
            Fail("AUTO GF16 GFNI encode actual call count differs from "
                 "the selector contract");
        }
    }

    for (size_t i = 0; i < stripes.size(); ++i)
        PoisonRestored(*stripes[i], options, losses);
    run_decode_batch();
    for (size_t i = 0; i < stripes.size(); ++i)
        CheckRestored(*stripes[i], options, losses, "Leopard2");
    if (options.measure_one_shot_decode)
    {
        for (size_t i = 0; i < stripes.size(); ++i)
            PoisonRestored(*stripes[i], options, losses);
        run_one_shot_decode();
        for (size_t i = 0; i < stripes.size(); ++i)
            CheckRestored(*stripes[i], options, losses,
                "Leopard2 one-shot");
    }
    if (options.low_p16_partial_direct_output_mode >= 0)
    {
        low_p16_partial_direct_output_route_selected = leopard2_internal::
            LowP16PartialDirectOutputRouteSelectedForDiagnostics();
        if (!leopard2_internal::
                FinishLowP16PartialDirectOutputRouteProbeForDiagnostics())
            Fail("low P16 partial-output route probe did not finish");
        if (low_p16_partial_direct_output_route_selected !=
            LowP16PartialDirectOutputRouteExpected(options, codec))
        {
            Fail("low P16 partial-output actual route differs from selector contract");
        }
    }
    if (options.low_p32_b64_terminal_mode >= 0)
    {
        low_p32_b64_terminal_route_selected = leopard2_internal::
            LowP32B64TerminalRouteSelectedForDiagnostics();
        if (!leopard2_internal::
                FinishLowP32B64TerminalRouteProbeForDiagnostics())
            Fail("low P32/B64 route probe did not finish");
        if (low_p32_b64_terminal_route_selected !=
            LowP32B64TerminalRouteExpected(options))
            Fail("low P32/B64 actual route differs from selector contract");
    }
    if (options.low_p128_b64_terminal_mode >= 0)
    {
        low_p128_b64_terminal_route_selected = leopard2_internal::
            LowP128B64TerminalRouteSelectedForDiagnostics();
        if (!leopard2_internal::
                FinishLowP128B64TerminalRouteProbeForDiagnostics())
            Fail("low P128/B64 route probe did not finish");
        if (low_p128_b64_terminal_route_selected !=
            LowP128B64TerminalRouteExpected(options))
            Fail("low P128/B64 actual route differs from selector contract");
    }
    if (one_shot_transient_plan)
    {
        PoisonRestored(*stripes[0], options, losses);
        run_one_shot_transient_execution();
        CheckRestored(*stripes[0], options, losses,
            "Leopard2 one-shot transient plan");
    }
    if (extended_schema)
    {
        for (size_t stripe_index = 0; stripe_index < stripes.size(); ++stripe_index)
        {
            const Stripe& stripe = *stripes[stripe_index];
            for (size_t loss_i = 0; loss_i < losses.size(); ++loss_i)
            {
                const uint32_t index = losses[loss_i];
                const uint8_t* restored = stripe.restored_storage.bytes() +
                    static_cast<size_t>(index) * static_cast<size_t>(options.bytes);
                recovered_digest = Fnv1a64Update(recovered_digest, restored,
                    static_cast<size_t>(options.bytes));
            }
        }
    }

    const Summary codec_setup = Measure(
        options.iterations, 1, options.retain_samples, [&]() {
        leo2_codec* temporary = NULL;
        RequireLeo2(leo2_codec_create(
            context, options.k, options.r, options.profile, options.field,
            &codec_options, &temporary),
            "timed codec create");
#if defined(LEO2_HIGH_LOW_DUALITY_ATTRIBUTION)
        if (options.force_translated_low || options.force_native_high)
        {
            RequireLeo2(leo2_test_codec_set_decode_mode(
                temporary, options.force_translated_low
                    ? LEO2_TEST_DECODE_FORCE_TRANSLATED_LOW
                    : LEO2_TEST_DECODE_FORCE_NATIVE_HIGH),
                "timed force attributed decoder");
        }
#endif
#if defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION)
        if (leo2_test_codec_translated_low_capable(temporary))
        {
            RequireLeo2(leo2_test_codec_set_decode_mode(
                temporary, LEO2_TEST_DECODE_FORCE_NATIVE_HIGH),
                "timed force native high evaluator attribution");
        }
#endif
        leo2_codec_destroy(temporary);
    });

    const Summary plan_setup = Measure(
        options.iterations, 1, options.retain_samples, [&]() {
        leo2_decode_plan* temporary = NULL;
        RequireLeo2(leo2_decode_plan_create(codec,
            &original_present[0], &recovery_present[0], &temporary),
            "timed decode plan create");
        leo2_decode_plan_destroy(temporary);
    });
    Summary one_shot_transient_plan_setup = Summary();
    if (options.one_shot_plan_setup_mode >= 0)
    {
        one_shot_transient_plan_setup = Measure(
            options.iterations, 1, options.retain_samples, [&]() {
            leo2_decode_plan* temporary = NULL;
            RequireLeo2(
                leopard2_internal::CreateOneShotTransformPlanForDiagnostics(
                    codec, options.bytes, &original_present[0],
                    &recovery_present[0], &temporary),
                "timed one-shot transient decode plan create");
            leo2_decode_plan_destroy(temporary);
        });
    }

    for (size_t i = 0; i < options.warmup; ++i)
    {
        run_encode_batch_execution();
        if (options.measure_one_shot_encode ||
            options.r1_small_reduction_mode >= 0 ||
            options.r1_fixed_avx2_mode >= 0)
            run_one_shot_encode();
        run_decode_batch();
        if (options.measure_one_shot_decode)
            run_one_shot_decode();
        if (one_shot_transient_plan)
            run_one_shot_transient_execution();
    }

    const Summary encode_execution = Measure(
        options.iterations, options.reuse, options.retain_samples, [&]() {
        run_encode_batch_execution();
    });
    Summary one_shot_encode = Summary();
    if (options.measure_one_shot_encode ||
        options.r1_small_reduction_mode >= 0 ||
        options.r1_fixed_avx2_mode >= 0)
    {
        one_shot_encode = Measure(
            options.iterations, options.reuse, options.retain_samples, [&]() {
            run_one_shot_encode();
        });
    }
    const Summary decode_execution = Measure(
        options.iterations, options.reuse, options.retain_samples, [&]() {
        run_decode_batch();
    });
    Summary one_shot_decode = Summary();
    if (options.measure_one_shot_decode)
    {
        one_shot_decode = Measure(
            options.iterations, options.reuse, options.retain_samples, [&]() {
            run_one_shot_decode();
        });
    }
    Summary one_shot_transient_execution = Summary();
    if (one_shot_transient_plan)
    {
        one_shot_transient_execution = Measure(
            options.iterations, options.reuse, options.retain_samples, [&]() {
            run_one_shot_transient_execution();
        });
    }

    const std::string legacy_reason = options.skip_legacy
        ? "disabled by --skip-legacy"
        : LegacyUnavailableReason(options, codec);
    const bool legacy_available = legacy_reason.empty();
    Summary legacy_encode = Summary();
    Summary legacy_decode = Summary();
    if (legacy_available)
    {
        const unsigned encode_work_count = leo_encode_work_count(options.k, options.r);
        const unsigned decode_work_count = leo_decode_work_count(options.k, options.r);
        std::vector<std::unique_ptr<LegacyStripe> > legacy;
        legacy.reserve(options.batch);
        for (size_t i = 0; i < options.batch; ++i)
        {
            legacy.push_back(std::unique_ptr<LegacyStripe>(new LegacyStripe));
            InitializeLegacyStripe(*legacy.back(), *stripes[i], options,
                encode_work_count, decode_work_count);
            RequireLegacy(leo_encode(options.bytes, options.k, options.r,
                encode_work_count, &stripes[i]->original[0], &legacy.back()->encode_work[0]),
                "legacy correctness encode");
            for (uint32_t parity = 0; parity < options.r; ++parity)
            {
                if (memcmp(legacy.back()->encode_work[parity],
                    stripes[i]->recovery_output[parity], static_cast<size_t>(options.bytes)) != 0)
                    Fail("legacy parity differs from Leopard2 legacy-high parity");
            }
            RequireLegacy(leo_decode(options.bytes, options.k, options.r,
                decode_work_count, &legacy.back()->received_original[0],
                &legacy.back()->received_recovery[0], &legacy.back()->decode_work[0]),
                "legacy correctness decode");
            for (size_t loss_i = 0; loss_i < losses.size(); ++loss_i)
            {
                const uint32_t index = losses[loss_i];
                const uint8_t* expected = stripes[i]->original_storage.bytes() +
                    static_cast<size_t>(index) * static_cast<size_t>(options.bytes);
                if (memcmp(expected, legacy.back()->decode_work[index],
                    static_cast<size_t>(options.bytes)) != 0)
                    Fail("legacy decode restored a shard incorrectly");
            }
        }
        for (size_t warmup = 0; warmup < options.warmup; ++warmup)
        {
            for (size_t i = 0; i < legacy.size(); ++i)
            {
                RequireLegacy(leo_encode(options.bytes, options.k, options.r,
                    encode_work_count, &stripes[i]->original[0], &legacy[i]->encode_work[0]),
                    "legacy encode warmup");
                RequireLegacy(leo_decode(options.bytes, options.k, options.r,
                    decode_work_count, &legacy[i]->received_original[0],
                    &legacy[i]->received_recovery[0], &legacy[i]->decode_work[0]),
                    "legacy decode warmup");
            }
        }
        legacy_encode = Measure(
            options.iterations, options.reuse, options.retain_samples, [&]() {
            for (size_t i = 0; i < legacy.size(); ++i)
                RequireLegacy(leo_encode(options.bytes, options.k, options.r,
                    encode_work_count, &stripes[i]->original[0], &legacy[i]->encode_work[0]),
                    "timed legacy encode");
        });
        legacy_decode = Measure(
            options.iterations, options.reuse, options.retain_samples, [&]() {
            for (size_t i = 0; i < legacy.size(); ++i)
                RequireLegacy(leo_decode(options.bytes, options.k, options.r,
                    decode_work_count, &legacy[i]->received_original[0],
                    &legacy[i]->received_recovery[0], &legacy[i]->decode_work[0]),
                    "timed legacy decode");
        });
    }

#if defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION)
    const HighEvaluatorAttribution high_evaluator =
        ReadHighEvaluatorAttribution(leo2_codec_field(codec), options);
#endif

    const uint64_t batch = static_cast<uint64_t>(options.batch);
    const uint64_t encode_input_bytes = CheckedU64Product(
        CheckedU64Product(options.k, options.bytes, "encode input byte count"),
        batch, "encode input byte count");
    const uint64_t encode_output_bytes = CheckedU64Product(
        CheckedU64Product(options.r, options.bytes, "encode output byte count"),
        batch, "encode output byte count");
    const uint64_t decode_input_shards = static_cast<uint64_t>(options.k - options.losses) + options.r;
    const uint64_t decode_input_bytes = CheckedU64Product(
        CheckedU64Product(decode_input_shards, options.bytes, "decode input byte count"),
        batch, "decode input byte count");
    const uint64_t decode_output_bytes = CheckedU64Product(
        CheckedU64Product(options.losses, options.bytes, "decode output byte count"),
        batch, "decode output byte count");
    const uint64_t encode_scratch_batch = CheckedU64Sum(
        CheckedU64Product(
            static_cast<uint64_t>(encode_scratch_bytes), batch,
            "batch encode scratch byte count"),
        static_cast<uint64_t>(encode_batch_preflight_bytes),
        "batch encode scratch byte count");
    const uint64_t decode_scratch_batch = CheckedU64Sum(
        CheckedU64Product(
            static_cast<uint64_t>(decode_scratch_bytes), batch,
            "batch decode scratch byte count"),
        static_cast<uint64_t>(decode_batch_preflight_bytes),
        "batch decode scratch byte count");
    const uint64_t one_shot_decode_scratch_batch = CheckedU64Product(
        static_cast<uint64_t>(one_shot_decode_scratch_bytes), batch,
        "batch one-shot decode scratch byte count");

#if defined(LEO2_BENCHMARK_PREVALIDATED_BATCH)
    leopard2_internal::CodecEncodePathInfo encode_path_info = {};
    if (!leopard2_internal::GetCodecEncodePathInfo(
            codec, options.bytes, options.r, &encode_path_info))
        Fail("prevalidated benchmark encode-path introspection failed");
    const bool high_t4_batch_selected =
        encode_path_info.high_t4_batch_binding_selected;
    const bool high_t8_one_block_selected =
        encode_path_info.high_t8_vector_selected ||
        encode_path_info.high_t8_partial_binding_selected;
    const bool high_t8_two_block_selected =
        encode_path_info.high_t8_two_block_binding_selected;
#endif

    std::ostringstream json;
    json << std::fixed << std::setprecision(6);
    json << "{\n"
         << "  \"schema\": \"leopard2-benchmark-v"
         << schema_version << "\",\n"
         << "  \"build\": {\n"
         << "    \"compiler\": \"" << CompilerName() << "\",\n"
         << "    \"compiler_version\": \"" << JsonEscape(CompilerVersion()) << "\",\n"
         << "    \"cplusplus\": " << __cplusplus;
#if defined(LEO2_BENCHMARK_PREVALIDATED_BATCH)
    json << ",\n"
         << "    \"prevalidated_batch_experiment\": true,\n"
         << "    \"high_t4_batch_diagnostic_disabled\": "
         << (options.disable_high_t4_binding ? "true" : "false")
         << ",\n"
         << "    \"high_t4_batch_selected\": "
         << (high_t4_batch_selected ? "true" : "false") << ",\n"
         << "    \"high_t8_one_block_extended_enabled\": "
         << (leopard2_internal::HighT8OneBlockExtendedEnabled() ?
                "true" : "false") << ",\n"
         << "    \"high_t8_one_block_beyond_512_enabled\": "
         << (leopard2_internal::HighT8OneBlockBeyond512Enabled() ?
                "true" : "false") << ",\n"
         << "    \"high_t8_one_kilobyte_extension_enabled\": "
         << (leopard2_internal::HighT8OneKilobyteExtensionEnabled() ?
                "true" : "false") << ",\n"
         << "    \"high_t8_tiny_binding_enabled\": "
         << (leopard2_internal::HighT8TinyBindingEnabled() ?
                "true" : "false") << ",\n"
         << "    \"high_t8_ragged_binding_enabled\": "
         << (leopard2_internal::HighT8RaggedBindingEnabled() ?
                "true" : "false") << ",\n"
         << "    \"high_t8_one_block_selected\": "
         << (high_t8_one_block_selected ? "true" : "false") << ",\n"
         << "    \"high_t8_two_block_128_192_enabled\": "
         << (leopard2_internal::HighT8TwoBlock128192Enabled() ?
                "true" : "false") << ",\n"
         << "    \"high_t8_two_block_320_enabled\": "
         << (leopard2_internal::HighT8TwoBlock320Enabled() ?
                "true" : "false") << ",\n"
         << "    \"high_t8_two_block_extended_enabled\": "
         << (leopard2_internal::HighT8TwoBlockExtendedEnabled() ?
                "true" : "false") << ",\n"
         << "    \"high_t8_two_block_selected\": "
         << (high_t8_two_block_selected ? "true" : "false");
#endif
    json << ",\n"
         << "    \"k8r3r4_t4_terminal_diagnostic_disabled\": "
         << (options.k8r3r4_t4_terminal_mode == 0 ? "true" : "false")
         << ",\n"
         << "    \"t8_full_parity_terminal_diagnostic_disabled\": "
         << (options.disable_t8_full_parity_terminal ? "true" : "false")
         << ",\n"
         << "    \"k16r8_b256_terminal_diagnostic_disabled\": "
         << (options.disable_k16r8_b256_terminal ? "true" : "false")
         << ",\n"
         << "    \"k9r5_b256_terminal_diagnostic_disabled\": "
         << (options.disable_k9r5_b256_terminal ? "true" : "false")
         << ",\n"
         << "    \"k9r5_b1024_terminal_diagnostic_disabled\": "
         << (options.disable_k9r5_b1024_terminal ? "true" : "false");
    if (options.balanced_b64_terminal_mode >= 0)
    {
        json << ",\n"
             << "    \"balanced_b64_terminal_diagnostic_mode\": "
             << options.balanced_b64_terminal_mode << ",\n"
             << "    \"balanced_b64_terminal_enabled\": "
             << (options.balanced_b64_terminal_mode == 1
                    ? "true" : "false");
    }
    if (options.k65r65_b64_packed_terminal_mode >= 0)
    {
        json << ",\n"
             << "    \"k65r65_b64_packed_terminal_diagnostic_mode\": "
             << options.k65r65_b64_packed_terminal_mode << ",\n"
             << "    \"k65r65_b64_packed_terminal_diagnostic_disabled\": "
             << (options.k65r65_b64_packed_terminal_mode == 0
                    ? "true" : "false") << ",\n"
             << "    \"k65r65_b64_packed_terminal_mode_latched\": "
             << k65r65_b64_packed_terminal_mode_latched << ",\n"
             << "    \"k65r65_b64_packed_terminal_selector_expected_selected\": "
             << (k65r65_b64_packed_terminal_selector_expected_selected
                    ? "true" : "false") << ",\n"
             << "    \"k65r65_b64_packed_terminal_selector_selected\": "
             << (k65r65_b64_packed_terminal_selector_selected
                    ? "true" : "false") << ",\n"
             << "    \"k65r65_b64_packed_terminal_selector_contract\": "
                "\"LEGACY_HIGH_V1,GF8,AVX2,K=65,R=65,T=128,B=64,"
                "native_layout,auto_encode,one_shot_and_one_item_batch\",\n"
             << "    \"k65r65_b64_packed_terminal_timed_ordinary_encode_api\": "
                "\"leo2_encode_batch:item_count=1:no_preflight_scratch\"";
        if (options.measure_one_shot_encode)
        {
            json << ",\n"
                 << "    \"k65r65_b64_packed_terminal_timed_one_shot_encode_api\": "
                    "\"leo2_encode\"";
        }
    }
    if (options.k65r65_b64_avx512_gfni_mode >= 0)
    {
        json << ",\n"
             << "    \"k65r65_b64_avx512_gfni_diagnostic_mode\": "
             << options.k65r65_b64_avx512_gfni_mode << ",\n"
             << "    \"k65r65_b64_avx512_gfni_diagnostic_disabled\": "
             << (options.k65r65_b64_avx512_gfni_mode == 0
                    ? "true" : "false") << ",\n"
             << "    \"k65r65_b64_avx512_gfni_mode_latched\": "
             << k65r65_b64_avx512_gfni_mode_latched << ",\n"
             << "    \"k65r65_b64_avx512_gfni_kernel_qualified\": "
             << (k65r65_b64_avx512_gfni_kernel_qualified
                    ? "true" : "false") << ",\n"
             << "    \"k65r65_b64_avx512_gfni_selector_expected_selected\": "
             << (k65r65_b64_avx512_gfni_selector_expected_selected
                    ? "true" : "false") << ",\n"
             << "    \"k65r65_b64_avx512_gfni_selector_selected\": "
             << (k65r65_b64_avx512_gfni_selector_selected
                    ? "true" : "false") << ",\n"
             << "    \"k65r65_b64_avx512_gfni_observed_call_count\": "
             << k65r65_b64_avx512_gfni_observed_call_count << ",\n"
             << "    \"k65r65_b64_avx512_gfni_selector_contract\": "
                "\"LEGACY_HIGH_V1,GF8,AUTO,K=65,R=65,T=128,B=64,"
                "native_layout,packed_terminal,runtime_AVX512F_BW_VL_GFNI,"
                "startup_KAT,calibrated_AMD_1A_08,"
                "one_shot_and_one_item_batch\",\n"
             << "    \"k65r65_b64_avx512_gfni_timed_ordinary_encode_api\": "
                "\"leo2_encode_batch:item_count=1:no_preflight_scratch\",\n"
             << "    \"k65r65_b64_avx512_gfni_timed_one_shot_encode_api\": "
                "\"leo2_encode\"";
    }
    if (options.k65r65_t128_avx512_gfni_mode >= 0)
    {
        json << ",\n"
             << "    \"k65r65_t128_avx512_gfni_diagnostic_mode\": "
             << options.k65r65_t128_avx512_gfni_mode << ",\n"
             << "    \"k65r65_t128_avx512_gfni_diagnostic_disabled\": "
             << (options.k65r65_t128_avx512_gfni_mode == 0
                    ? "true" : "false") << ",\n"
             << "    \"k65r65_t128_avx512_gfni_mode_latched\": "
             << k65r65_t128_avx512_gfni_mode_latched << ",\n"
             << "    \"k65r65_t128_avx512_gfni_kernel_qualified\": "
             << (k65r65_t128_avx512_gfni_kernel_qualified
                    ? "true" : "false") << ",\n"
             << "    \"k65r65_t128_avx512_gfni_selector_expected_selected\": "
             << (k65r65_t128_avx512_gfni_selector_expected_selected
                    ? "true" : "false") << ",\n"
             << "    \"k65r65_t128_avx512_gfni_selector_selected\": "
             << (k65r65_t128_avx512_gfni_selector_selected
                    ? "true" : "false") << ",\n"
             << "    \"k65r65_t128_avx512_gfni_observed_call_count\": "
             << k65r65_t128_avx512_gfni_observed_call_count << ",\n"
             << "    \"k65r65_t128_avx512_gfni_observed_vector_tile_count\": "
             << k65r65_t128_avx512_gfni_observed_vector_tile_count << ",\n"
             << "    \"k65r65_t128_avx512_gfni_selector_contract\": "
                "\"LEGACY_HIGH_V1,GF8,AUTO,K=65,R=65,T=128,"
                "B=128|256|512|1024|2048|4096,native_layout,"
                "native_cantor_affine,dense_packed_full,"
                "64_byte_vector_tiles,max_microtile_bytes=256,"
                "runtime_AVX512F_BW_VL_GFNI,startup_KAT_B128_B320,"
                "calibrated_AMD_1A_08,one_shot_and_one_item_batch\",\n"
             << "    \"k65r65_t128_avx512_gfni_timed_ordinary_encode_api\": "
                "\"leo2_encode_batch:item_count=1:no_preflight_scratch\",\n"
             << "    \"k65r65_t128_avx512_gfni_timed_one_shot_encode_api\": "
                "\"leo2_encode\"";
    }
    if (options.k16r16_b64_avx512_gfni_mode >= 0)
    {
        json << ",\n"
             << "    \"k16r16_b64_avx512_gfni_diagnostic_mode\": "
             << options.k16r16_b64_avx512_gfni_mode << ",\n"
             << "    \"k16r16_b64_avx512_gfni_diagnostic_disabled\": "
             << (options.k16r16_b64_avx512_gfni_mode == 0
                    ? "true" : "false") << ",\n"
             << "    \"k16r16_b64_avx512_gfni_mode_latched\": "
             << k16r16_b64_avx512_gfni_mode_latched << ",\n"
             << "    \"k16r16_b64_avx512_gfni_kernel_available\": "
             << (k16r16_b64_avx512_gfni_kernel_available
                    ? "true" : "false") << ",\n"
             << "    \"k16r16_b64_avx512_gfni_kernel_qualified\": "
             << (k16r16_b64_avx512_gfni_kernel_qualified
                    ? "true" : "false") << ",\n"
             << "    \"k16r16_b64_avx512_gfni_selector_expected_selected\": "
             << (k16r16_b64_avx512_gfni_selector_expected_selected
                    ? "true" : "false") << ",\n"
             << "    \"k16r16_b64_avx512_gfni_selector_selected\": "
             << (k16r16_b64_avx512_gfni_selector_selected
                    ? "true" : "false") << ",\n"
             << "    \"k16r16_b64_avx512_gfni_observed_call_count\": "
             << k16r16_b64_avx512_gfni_observed_call_count << ",\n"
             << "    \"k16r16_b64_avx512_gfni_selector_contract\": "
                "\"LEGACY_HIGH_V1,GF8,AUTO,K=16,R=16,T=16,B=64,"
                "native_layout,balanced_packed_terminal,"
                "runtime_AVX512F_BW_VL_GFNI,startup_KAT,"
                "calibrated_AMD_1A_08,one_shot_and_one_item_batch\",\n"
             << "    \"k16r16_b64_avx512_gfni_timed_ordinary_encode_api\": "
                "\"leo2_encode_batch:item_count=1:no_preflight_scratch\",\n"
             << "    \"k16r16_b64_avx512_gfni_timed_one_shot_encode_api\": "
                "\"leo2_encode\"";
    }
    if (options.auto_gf16_gfni_encode_mode >= 0)
    {
        json << ",\n"
             << "    \"auto_gf16_gfni_encode_diagnostic_mode\": "
             << options.auto_gf16_gfni_encode_mode << ",\n"
             << "    \"auto_gf16_gfni_encode_diagnostic_disabled\": "
             << (options.auto_gf16_gfni_encode_mode == 0
                    ? "true" : "false") << ",\n"
             << "    \"auto_gf16_gfni_encode_mode_latched\": "
             << auto_gf16_gfni_encode_mode_latched << ",\n"
             << "    \"auto_gf16_gfni_encode_kernel_available\": "
             << (auto_gf16_gfni_encode_kernel_available
                    ? "true" : "false") << ",\n"
             << "    \"auto_gf16_gfni_encode_kernel_qualified\": "
             << (auto_gf16_gfni_encode_kernel_qualified
                    ? "true" : "false") << ",\n"
             << "    \"auto_gf16_gfni_encode_selector_expected_selected\": "
             << (auto_gf16_gfni_encode_selector_expected_selected
                    ? "true" : "false") << ",\n"
             << "    \"auto_gf16_gfni_encode_selector_selected\": "
             << (auto_gf16_gfni_encode_selector_selected
                    ? "true" : "false") << ",\n"
             << "    \"auto_gf16_gfni_encode_observed_call_count\": "
             << auto_gf16_gfni_encode_observed_call_count << ",\n"
             << "    \"auto_gf16_gfni_encode_selector_contract\": "
                "\"LEGACY_HIGH_V1,GF16,AUTO,resolved_AVX2,"
                "K=1000,R=200,T=256,B=65536,native_layout,"
                "native_cantor_affine,dense_full_parity,encode_only,"
                "runtime_GFNI,startup_KAT,calibrated_AMD_1A_08,"
                "one_shot_and_one_item_batch,"
                "codec_setup_descriptive_only\",\n"
             << "    \"auto_gf16_gfni_encode_timed_ordinary_encode_api\": "
                "\"leo2_encode_batch:item_count=1:no_preflight_scratch\",\n"
             << "    \"auto_gf16_gfni_encode_timed_one_shot_encode_api\": "
                "\"leo2_encode\"";
    }
    if (options.k62r8_b64_fused_mode >= 0)
    {
        json << ",\n"
             << "    \"k62r8_b64_fused_diagnostic_mode\": "
             << options.k62r8_b64_fused_mode << ",\n"
             << "    \"k62r8_b64_fused_diagnostic_disabled\": "
             << (options.k62r8_b64_fused_mode == 0
                    ? "true" : "false");
    }
    if (options.k66r16_b64_tail_mode >= 0)
    {
        json << ",\n"
             << "    \"k66r16_b64_tail_diagnostic_mode\": "
             << options.k66r16_b64_tail_mode << ",\n"
             << "    \"k66r16_b64_tail_diagnostic_disabled\": "
             << (options.k66r16_b64_tail_mode == 0
                    ? "true" : "false");
    }
    if (options.high_t16_prepared_terminal_mode >= 0)
    {
        json << ",\n"
             << "    \"high_t16_prepared_terminal_diagnostic_mode\": "
             << options.high_t16_prepared_terminal_mode << ",\n"
             << "    \"high_t16_prepared_terminal_enabled\": "
             << (options.high_t16_prepared_terminal_mode == 1
                    ? "true" : "false");
    }
    if (options.high_t8_two_block_b64_terminal_mode >= 0)
    {
        json << ",\n"
             << "    \"high_t8_two_block_b64_terminal_diagnostic_mode\": "
             << options.high_t8_two_block_b64_terminal_mode << ",\n"
             << "    \"high_t8_two_block_b64_terminal_enabled\": "
             << (options.high_t8_two_block_b64_terminal_mode == 1
                    ? "true" : "false") << ",\n"
             << "    \"high_t8_two_block_b64_terminal_diagnostic_disabled\": "
             << (options.high_t8_two_block_b64_terminal_mode == 0
                    ? "true" : "false");
    }
    if (options.high_t8_two_block_b256_terminal_mode >= 0)
    {
        json << ",\n"
             << "    \"high_t8_two_block_b256_terminal_diagnostic_mode\": "
             << options.high_t8_two_block_b256_terminal_mode << ",\n"
             << "    \"high_t8_two_block_b256_terminal_enabled\": "
             << (options.high_t8_two_block_b256_terminal_mode == 1
                    ? "true" : "false") << ",\n"
             << "    \"high_t8_two_block_b256_terminal_diagnostic_disabled\": "
             << (options.high_t8_two_block_b256_terminal_mode == 0
                    ? "true" : "false");
    }
    if (options.high_t8_two_block_b1024_terminal_mode >= 0)
    {
        json << ",\n"
             << "    \"high_t8_two_block_b1024_terminal_diagnostic_mode\": "
             << options.high_t8_two_block_b1024_terminal_mode << ",\n"
             << "    \"high_t8_two_block_b1024_terminal_enabled\": "
             << (options.high_t8_two_block_b1024_terminal_mode == 1
                    ? "true" : "false") << ",\n"
             << "    \"high_t8_two_block_b1024_terminal_diagnostic_disabled\": "
             << (options.high_t8_two_block_b1024_terminal_mode == 0
                    ? "true" : "false");
    }
    if (options.low_p16_partial_direct_output_mode >= 0)
    {
        const bool route_expected_selected =
            LowP16PartialDirectOutputRouteExpected(options, codec);
        json << ",\n"
             << "    \"low_p16_partial_direct_output_diagnostic_mode\": "
             << options.low_p16_partial_direct_output_mode << ",\n"
             << "    \"low_p16_partial_direct_output_mode_word\": "
             << leopard2_internal::
                    LowP16PartialDirectOutputModeForDiagnostics() << ",\n"
             << "    \"low_p16_partial_direct_output_enabled\": "
             << (options.low_p16_partial_direct_output_mode == 1
                    ? "true" : "false") << ",\n"
             << "    \"low_p16_partial_direct_output_route_expected_selected\": "
             << (route_expected_selected ? "true" : "false") << ",\n"
             << "    \"low_p16_partial_direct_output_route_selected\": "
             << (low_p16_partial_direct_output_route_selected
                    ? "true" : "false") << ",\n"
             << "    \"low_p16_partial_direct_output_selector_contract\": "
                "\"LOW_V1,GF8,AVX2,P=16,d=R%16 in {4,8,12},"
                "dense transmitted prefix,transform encode\"";
    }
    if (options.low_p32_b64_terminal_mode >= 0)
    {
        const bool route_expected_selected =
            LowP32B64TerminalRouteExpected(options);
        json << ",\n"
             << "    \"low_p32_b64_terminal_diagnostic_mode\": "
             << options.low_p32_b64_terminal_mode << ",\n"
             << "    \"low_p32_b64_terminal_mode_word\": "
             << leopard2_internal::
                    LowP32B64TerminalModeForDiagnostics() << ",\n"
             << "    \"low_p32_b64_terminal_enabled\": "
             << (options.low_p32_b64_terminal_mode == 1
                    ? "true" : "false") << ",\n"
             << "    \"low_p32_b64_terminal_one_shot_route_expected_selected\": "
             << (route_expected_selected ? "true" : "false") << ",\n"
             << "    \"low_p32_b64_terminal_one_shot_route_selected\": "
             << (low_p32_b64_terminal_route_selected ? "true" : "false")
             << ",\n"
             << "    \"low_p32_b64_terminal_selector_contract\": "
                "\"K=R=P=32,N=64,GF8,AVX2,B=64,L=9..32,"
                "one-shot-and-reusable-plan\"";
    }
    if (options.low_p128_b64_terminal_mode >= 0)
    {
        const bool route_expected_selected =
            LowP128B64TerminalRouteExpected(options);
        json << ",\n"
             << "    \"low_p128_b64_terminal_diagnostic_mode\": "
             << options.low_p128_b64_terminal_mode << ",\n"
             << "    \"low_p128_b64_terminal_mode_word\": "
             << leopard2_internal::
                    LowP128B64TerminalModeForDiagnostics() << ",\n"
             << "    \"low_p128_b64_terminal_enabled\": "
             << (options.low_p128_b64_terminal_mode == 1
                    ? "true" : "false") << ",\n"
             << "    \"low_p128_b64_terminal_one_shot_route_expected_selected\": "
             << (route_expected_selected ? "true" : "false") << ",\n"
             << "    \"low_p128_b64_terminal_one_shot_route_selected\": "
             << (low_p128_b64_terminal_route_selected ? "true" : "false")
             << ",\n"
             << "    \"low_p128_b64_terminal_selector_contract\": "
                "\"P=128,N=256,GF8,AVX2,B=64;"
                "K=R=95,L=47|94|95;K=R=128,L=64|127|128;"
                "one-shot-and-reusable-plan\"";
    }
    if (options.one_shot_plan_setup_mode >= 0)
    {
        json << ",\n"
             << "    \"one_shot_plan_setup_diagnostic_mode\": "
             << options.one_shot_plan_setup_mode << ",\n"
             << "    \"one_shot_plan_setup_policy\": \""
             << (options.one_shot_plan_setup_mode == 0
                    ? "reusable_metadata_superset"
                    : options.one_shot_plan_setup_mode == 1
                        ? "exact_byte_selected_metadata"
                        : options.one_shot_plan_setup_mode == 2
                            ? "exact_byte_tiny_high_regular_metadata"
                            : "exact_byte_tiny_all_regular_metadata")
             << "\",\n"
             << "    \"one_shot_transient_execution_scope\": "
                "\"diagnostic_transform_plan_execution_only\",\n"
             << "    \"one_shot_transient_execution_excludes\": ["
                "\"decode_plan_create_destroy\", "
                "\"public_one_shot_no_loss_and_direct_dispatch\"],\n"
             << "    \"one_shot_transient_execution_guards\": ["
                "\"transform_route_and_exact_shard_bytes\", "
                "\"presence_metadata_overlap\"],\n"
             << "    \"one_shot_transient_execution_scratch_policy\": "
                "\"exact_plan_query\"";
    }
    if (options.gf8_avx2_walsh_locator_mode >= 0)
    {
        json << ",\n"
             << "    \"gf8_avx2_walsh_locator_diagnostic_mode\": "
             << options.gf8_avx2_walsh_locator_mode << ",\n"
             << "    \"gf8_avx2_walsh_locator_enabled\": "
             << (options.gf8_avx2_walsh_locator_mode == 1
                    ? "true" : "false");
    }
    if (options.small_dual_regular_fallback_mode >= 0)
    {
        json << ",\n"
             << "    \"small_dual_regular_fallback_diagnostic_mode\": "
             << options.small_dual_regular_fallback_mode << ",\n"
             << "    \"small_dual_regular_fallback_enabled\": "
             << (options.small_dual_regular_fallback_mode == 1
                    ? "true" : "false");
    }
    if (options.r1_small_reduction_mode >= 0 ||
        options.r1_fixed_avx2_mode >= 0)
    {
        json << ",\n";
        if (options.r1_small_reduction_mode >= 0)
        {
            json << "    \"r1_small_reduction_diagnostic_mode\": "
                 << options.r1_small_reduction_mode << ",\n"
                 << "    \"r1_small_reduction_codec_enabled\": "
                 << (r1_reduction_path_info.small_reduction_mode_enabled
                        ? "true" : "false") << ",\n";
        }
        else
        {
            json << "    \"r1_fixed_avx2_diagnostic_mode\": "
                 << options.r1_fixed_avx2_mode << ",\n"
                 << "    \"r1_fixed_avx2_candidate_enabled\": "
                 << (leopard2_internal::
                        R1FixedAVX2XorCandidateEnabledForDiagnostics()
                        ? "true" : "false") << ",\n"
                 << "    \"r1_small_reduction_codec_enabled\": "
                 << (r1_reduction_path_info.small_reduction_mode_enabled
                        ? "true" : "false") << ",\n"
                 << "    \"r1_fixed_avx2_selector_contract\": "
                    "\"LEGACY_HIGH_V1,GF8,AVX2,R=1,K=3..255,"
                    "B=64|256,native_layout,auto_encode_decode\",\n";
#if defined(LEO2_BENCHMARK_PREVALIDATED_BATCH)
            if (options.prevalidated_binding)
            {
                json << "    \"r1_prevalidated_binding_attribution\": "
                        "true,\n"
                     << "    \"r1_encode_binding_setup_api\": "
                        "\"leo2_encode_batch_binding_create\",\n"
                     << "    \"r1_decode_binding_setup_api\": "
                        "\"leo2_decode_batch_binding_create\",\n"
                     << "    \"r1_binding_setup_reported_separately\": "
                        "true,\n"
                     << "    \"r1_binding_item_count\": 1,\n";
            }
#endif
        }
        json << "    \"r1_encode_reduction_path\": \""
             << R1ReductionPathName(r1_reduction_path_info.encode_path)
             << "\",\n"
             << "    \"r1_decode_reduction_path\": \""
             << R1ReductionPathName(r1_reduction_path_info.decode_path)
             << "\",\n";
#if defined(LEO2_BENCHMARK_PREVALIDATED_BATCH)
        if (options.prevalidated_binding)
        {
            json << "    \"r1_timed_encode_api\": "
                    "\"leo2_encode_batch_binding_execute\",\n"
                 << "    \"r1_timed_one_shot_encode_api\": "
                    "\"leo2_encode\",\n"
                 << "    \"r1_timed_reused_decode_api\": "
                    "\"leo2_decode_batch_binding_execute\",\n"
                 << "    \"r1_timed_one_shot_decode_api\": "
                    "\"leo2_decode:one_loss\"";
        }
        else
#endif
        {
            json << "    \"r1_timed_encode_api\": "
                    "\"leo2_encode_batch:item_count=1:"
                    "no_preflight_scratch\",\n"
                 << "    \"r1_timed_one_shot_encode_api\": "
                    "\"leo2_encode\",\n"
                 << "    \"r1_timed_reused_decode_api\": "
                    "\"leo2_decode_plan_execute_batch:item_count=1:"
                    "no_preflight_scratch:one_loss_direct_xor\",\n"
                 << "    \"r1_timed_one_shot_decode_api\": "
                    "\"leo2_decode:one_loss\"";
        }
    }
    if (options.disable_k9r6r8_b256_terminal)
    {
        json << ",\n"
             << "    \"k9r6r8_b256_terminal_diagnostic_disabled\": true";
    }
#if LEO2_EXPERIMENT_HIGH_T16_Q2_B64_FUSED
    json << ",\n"
         << "    \"high_t16_q2_b64_fused_diagnostic_disabled\": "
         << (options.disable_high_t16_q2_b64_fused ? "true" : "false");
#endif
#if defined(LEO2_BENCHMARK_SOURCE_ATTESTATION)
    if (options.attest_source)
    {
        json << ",\n"
             << "    \"source_commit\": \""
             << LEO2_BENCHMARK_SOURCE_COMMIT << "\",\n"
             << "    \"source_tree\": \""
             << LEO2_BENCHMARK_SOURCE_TREE << "\",\n"
             << "    \"source_tracked_dirty\": "
             << (LEO2_BENCHMARK_SOURCE_TRACKED_DIRTY ? "true" : "false");
    }
#endif
    if (options.report_direct_executor)
    {
        json << ",\n"
             << "    \"equal_rounded_multi_loss_enabled\": "
             << (leopard2_internal::EqualRoundedMultiLossEnabled() ?
                    "true" : "false");
    }
    if (options.measure_one_shot_decode)
    {
        json << ",\n"
             << "    \"one_shot_equal_rounded_direct_enabled\": "
             << (leopard2_internal::OneShotEqualRoundedDirectEnabled() ?
                    "true" : "false") << ",\n"
             << "    \"cauchy_log_reuse_enabled\": "
             << (leopard2_internal::CauchyLogReuseEnabled() ?
                    "true" : "false");
    }
    json << "\n"
         << "  },\n"
         << "  \"parameters\": {\n"
         << "    \"K\": " << options.k << ",\n"
         << "    \"R\": " << options.r << ",\n"
         << "    \"requested_profile\": \"" << ProfileName(options.profile) << "\",\n"
         << "    \"requested_field\": \"" << FieldName(options.field) << "\",\n"
         << "    \"requested_backend\": \"" << BackendName(options.backend) << "\",\n"
         << "    \"force_generic_decode\": "
         << (options.force_generic_decode ? "true" : "false") << ",\n"
         << "    \"force_specialized_decode\": "
         << (options.force_specialized_decode ? "true" : "false") << ",\n"
         << "    \"force_tiled_decode\": "
         << (options.force_tiled_decode ? "true" : "false") << ",\n"
         << "    \"force_materialized_decode\": "
         << (options.force_materialized_decode ? "true" : "false") << ",\n";
#if defined(LEO2_HIGH_LOW_DUALITY_ATTRIBUTION)
    json << "    \"force_translated_low\": "
         << (options.force_translated_low ? "true" : "false") << ",\n"
         << "    \"force_native_high\": "
         << (options.force_native_high ? "true" : "false") << ",\n";
#endif
#if defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION)
    json << "    \"high_evaluator_mode\": \""
         << HighEvaluatorModeName(options.high_evaluator_mode) << "\",\n";
#endif
    if (extended_schema)
    {
        json << "    \"skip_legacy\": "
             << (options.skip_legacy ? "true" : "false") << ",\n"
             << "    \"retain_samples\": "
             << (options.retain_samples ? "true" : "false") << ",\n";
        if (options.report_decode_path)
            json << "    \"report_decode_path\": true,\n";
        if (options.report_direct_executor)
            json << "    \"report_direct_executor\": true,\n";
        if (options.attest_source)
            json << "    \"attest_source\": true,\n";
        if (options.measure_one_shot_encode)
            json << "    \"measure_one_shot_encode\": true,\n";
        if (options.measure_one_shot_decode)
            json << "    \"measure_one_shot_decode\": true,\n";
        if (options.k65r65_b64_packed_terminal_mode >= 0)
        {
            json << "    \"k65r65_b64_packed_terminal_mode\": "
                 << options.k65r65_b64_packed_terminal_mode << ",\n";
        }
        if (options.k65r65_b64_avx512_gfni_mode >= 0)
        {
            json << "    \"k65r65_b64_avx512_gfni_mode\": "
                 << options.k65r65_b64_avx512_gfni_mode << ",\n";
        }
        if (options.k65r65_t128_avx512_gfni_mode >= 0)
        {
            json << "    \"k65r65_t128_avx512_gfni_mode\": "
                 << options.k65r65_t128_avx512_gfni_mode << ",\n";
        }
        if (options.k16r16_b64_avx512_gfni_mode >= 0)
        {
            json << "    \"k16r16_b64_avx512_gfni_mode\": "
                 << options.k16r16_b64_avx512_gfni_mode << ",\n";
        }
        if (options.auto_gf16_gfni_encode_mode >= 0)
        {
            json << "    \"auto_gf16_gfni_encode_mode\": "
                 << options.auto_gf16_gfni_encode_mode << ",\n";
        }
        if (options.low_p32_b64_terminal_mode >= 0)
            json << "    \"low_p32_b64_terminal_mode\": "
                 << options.low_p32_b64_terminal_mode << ",\n";
        if (options.low_p128_b64_terminal_mode >= 0)
            json << "    \"low_p128_b64_terminal_mode\": "
                 << options.low_p128_b64_terminal_mode << ",\n";
        if (options.low_p16_partial_direct_output_mode >= 0)
            json << "    \"low_p16_partial_direct_output_mode\": "
                 << options.low_p16_partial_direct_output_mode << ",\n";
        if (options.one_shot_plan_setup_mode >= 0)
            json << "    \"one_shot_plan_setup_mode\": "
                 << options.one_shot_plan_setup_mode << ",\n";
        if (options.gf8_avx2_walsh_locator_mode >= 0)
            json << "    \"gf8_avx2_walsh_locator_mode\": "
                 << options.gf8_avx2_walsh_locator_mode << ",\n";
        if (options.small_dual_regular_fallback_mode >= 0)
        {
            json << "    \"small_dual_regular_fallback_mode\": "
                 << options.small_dual_regular_fallback_mode << ",\n";
        }
        if (options.r1_fixed_avx2_mode >= 0)
            json << "    \"r1_fixed_avx2_mode\": "
                 << options.r1_fixed_avx2_mode << ",\n";
#if defined(LEO2_BENCHMARK_PREVALIDATED_BATCH)
        if (options.prevalidated_binding)
            json << "    \"prevalidated_binding\": true,\n";
#endif
    }
    json << "    \"shard_bytes\": " << options.bytes << ",\n"
         << "    \"loss_count\": " << options.losses << ",\n"
         << "    \"missing_original_indices\": [";
    for (size_t i = 0; i < losses.size(); ++i)
    {
        if (i != 0)
            json << ", ";
        json << losses[i];
    }
    json << "],\n"
         << "    \"batch\": " << options.batch << ",\n"
         << "    \"reuse\": " << options.reuse << ",\n"
         << "    \"iterations\": " << options.iterations << ",\n"
         << "    \"warmup\": " << options.warmup << ",\n"
         << "    \"thread_count\": " << options.threads << ",\n"
         << "    \"seed\": " << options.seed << "\n"
         << "  },\n"
         << "  \"resolved\": {\n"
         << "    \"profile\": \"" << ProfileName(leo2_codec_profile(codec)) << "\",\n"
         << "    \"field\": \"" << FieldName(leo2_codec_field(codec)) << "\",\n"
         << "    \"backend\": \"" << BackendName(leo2_context_backend(context)) << "\",\n"
         << "    \"thread_count\": " << leo2_context_thread_count(context) << ",\n"
         << "    \"parent_count\": " << leo2_codec_parent_count(codec) << ",\n"
         << "    \"padded_side\": " << leo2_codec_padded_side(codec);
    if (options.auto_gf16_gfni_encode_mode >= 0)
    {
        json << ",\n"
             << "    \"encode_backend\": \""
             << BackendName(auto_gf16_gfni_encode_backend) << "\"";
    }
    if (options.gf8_avx2_walsh_locator_mode >= 0)
    {
        json << ",\n"
             << "    \"gf8_avx2_walsh_locator_enabled\": "
             << (options.gf8_avx2_walsh_locator_mode == 1
                    ? "true" : "false");
    }
    if (options.small_dual_regular_fallback_mode >= 0)
    {
        json << ",\n"
             << "    \"small_dual_regular_fallback_enabled\": "
             << (options.small_dual_regular_fallback_mode == 1
                    ? "true" : "false") << ",\n"
             << "    \"small_dual_low_input_pruned_plans\": "
             << reusable_plan_schedule_info.low_input_plan_count << ",\n"
             << "    \"small_dual_low_output_pruned_plans\": "
             << reusable_plan_schedule_info.low_output_plan_count << ",\n"
             << "    \"small_dual_high_input_pruned_plans\": "
             << reusable_plan_schedule_info.high_input_plan_count << ",\n"
             << "    \"small_dual_high_output_pruned_plans\": "
             << reusable_plan_schedule_info.high_output_plan_count;
    }
    if (options.report_decode_path)
    {
        json << ",\n"
             << "    \"selected_decode_path\": \""
             << leopard2_internal::DecodePathName(decode_path_info.path)
             << "\",\n"
             << "    \"selected_decode_rule\": \""
             << leopard2_internal::DecodePathRuleName(decode_path_info.rule)
             << "\",\n"
             << "    \"decode_required_work_slots\": "
             << decode_path_info.required_work_slots << ",\n"
             << "    \"decode_aligned_prefix_bytes\": "
             << decode_path_info.aligned_prefix_bytes << ",\n"
             << "    \"decode_tail_bytes\": "
             << decode_path_info.tail_bytes << ",\n"
             << "    \"decode_rounded_bytes\": "
             << decode_path_info.rounded_shard_bytes << ",\n"
             << "    \"decode_multi_item_batch\": "
             << (decode_path_info.multi_item_batch ? "true" : "false")
             << ",\n"
             << "    \"low_pruned_operation_count\": "
             << reusable_plan_schedule_info.low_operation_count << ",\n"
             << "    \"low_pruned_full_butterfly_count\": "
             << reusable_plan_schedule_info.low_full_butterfly_count << ",\n"
             << "    \"low_pruned_fused_four_group_count\": "
             << reusable_plan_schedule_info.low_fused_four_group_count << ",\n"
             << "    \"high_pruned_operation_count\": "
             << reusable_plan_schedule_info.high_operation_count << ",\n"
             << "    \"high_pruned_full_butterfly_count\": "
             << reusable_plan_schedule_info.high_full_butterfly_count << ",\n"
             << "    \"high_pruned_fused_four_group_count\": "
             << reusable_plan_schedule_info.high_fused_four_group_count;
        if (options.report_direct_executor)
            json << ",\n"
                 << "    \"selected_direct_executor\": \""
                 << leopard2_internal::DirectRepairExecutorName(
                        decode_path_info.direct_executor)
                 << "\"";
    }
    if (options.one_shot_plan_setup_mode >= 0)
    {
        json << ",\n"
             << "    \"one_shot_transient_decode_path\": \""
             << leopard2_internal::DecodePathName(
                    one_shot_transient_path_info.path)
             << "\",\n"
             << "    \"one_shot_transient_decode_rule\": \""
             << leopard2_internal::DecodePathRuleName(
                    one_shot_transient_path_info.rule)
             << "\",\n"
             << "    \"one_shot_transient_low_input_pruned_plans\": "
             << one_shot_transient_schedule_info.low_input_plan_count
             << ",\n"
             << "    \"one_shot_transient_low_output_pruned_plans\": "
             << one_shot_transient_schedule_info.low_output_plan_count
             << ",\n"
             << "    \"one_shot_transient_high_input_pruned_plans\": "
             << one_shot_transient_schedule_info.high_input_plan_count
             << ",\n"
             << "    \"one_shot_transient_high_output_pruned_plans\": "
             << one_shot_transient_schedule_info.high_output_plan_count
             << ",\n"
             << "    \"one_shot_transient_setup_scope\": "
                "\"diagnostic_pattern_setup\",\n"
             << "    \"one_shot_transient_setup_excludes\": ["
                "\"r1_terminal_probe\", "
                "\"equal_rounded_direct_repair_probe\"],\n"
             << "    \"one_shot_transient_setup_includes_no_loss_prefix_probe\": "
             << (leopard2_internal::
                    OneShotNoLossShortCircuitExperimentEnabled()
                    ? "true" : "false");
    }
#if defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION)
    json << ",\n"
         << "    \"high_evaluator_mode\": \""
         << HighEvaluatorModeName(options.high_evaluator_mode) << "\"";
#endif
    json << "\n"
         << "  },\n"
         << "  \"correctness\": {\n"
         << "    \"leopard2_round_trip\": true,\n"
         << "    \"legacy_comparison\": ";
    if (legacy_available)
        json << "\"matched\"\n";
    else
        json << "null\n";
    json << "  },\n";
    if (extended_schema)
    {
        json << "  \"workload_digests\": {\n"
             << "    \"algorithm\": \"fnv1a64\",\n"
             << "    \"original_data\": \"" << HexU64(original_digest) << "\",\n"
             << "    \"transmitted_parity\": \"" << HexU64(parity_digest) << "\",\n"
             << "    \"recovered_originals\": \"" << HexU64(recovered_digest) << "\"";
        if (options.one_shot_plan_setup_mode >= 0)
        {
            json << ",\n"
                 << "    \"recovered_originals_provenance\": "
                    "\"diagnostic_one_shot_transform_execution_after_poison\"";
        }
        json << "\n"
             << "  },\n";
    }
#if defined(LEO2_HIGH_DECODE_COPY_ATTRIBUTION)
    json << "  \"high_evaluator_attribution\": {\n"
         << "    \"mode\": \""
         << HighEvaluatorModeName(options.high_evaluator_mode) << "\",\n"
         << "    \"output_blocks\": " << high_evaluator.output_blocks << ",\n"
         << "    \"fft_butterfly2_out_of_place\": "
         << high_evaluator.butterfly2_out_of_place << ",\n"
         << "    \"fft_butterfly4_out_of_place\": "
         << high_evaluator.butterfly4_out_of_place << ",\n"
         << "    \"compatibility_copy_fallbacks\": "
         << high_evaluator.compatibility_copy_fallbacks << ",\n"
         << "    \"pruned_output_blocks\": "
         << high_evaluator.pruned_output_blocks << ",\n"
         << "    \"mature_output_blocks\": "
         << high_evaluator.mature_output_blocks << ",\n"
         << "    \"invariant_passed\": true\n"
         << "  },\n";
#endif
    json << "  \"memory\": {\n"
         << "    \"scratch_alignment\": " << leo2_scratch_alignment() << ",\n"
         << "    \"encode_scratch_bytes_per_stripe\": " << encode_scratch_bytes << ",\n"
         << "    \"decode_scratch_bytes_per_stripe\": " << decode_scratch_bytes << ",\n"
         << "    \"encode_scratch_bytes_batch\": " << encode_scratch_batch << ",\n"
         << "    \"decode_scratch_bytes_batch\": " << decode_scratch_batch;
    if (options.r1_small_reduction_mode >= 0 ||
        options.r1_fixed_avx2_mode >= 0)
    {
        json << ",\n"
             << "    \"encode_batch_preflight_scratch_bytes\": "
             << encode_batch_preflight_bytes << ",\n"
             << "    \"decode_batch_preflight_scratch_bytes\": "
             << decode_batch_preflight_bytes;
    }
    if (options.measure_one_shot_decode)
    {
        json << ",\n"
             << "    \"one_shot_decode_scratch_bytes_per_stripe\": "
             << one_shot_decode_scratch_bytes << ",\n"
             << "    \"one_shot_decode_scratch_bytes_batch\": "
             << one_shot_decode_scratch_batch;
    }
    if (options.one_shot_plan_setup_mode >= 0)
    {
        json << ",\n"
             << "    \"one_shot_transient_scratch_bytes_per_stripe\": "
             << one_shot_transient_scratch_bytes;
    }
    json << "\n"
         << "  },\n"
         << "  \"metrics\": {\n"
         << "    \"codec_setup\": ";
    WriteSetupSummary(json, codec_setup, 4, options.retain_samples);
#if defined(LEO2_BENCHMARK_PREVALIDATED_BATCH)
    json << ",\n    \"encode_binding_setup\": ";
    WriteSetupSummary(json, encode_binding_setup, 4, options.retain_samples);
#endif
    json << ",\n    \"encode_execution\": ";
    WriteSummary(json, encode_execution, encode_input_bytes, "input_GB_per_s",
        encode_output_bytes, "parity_output_GB_per_s", 4, options.retain_samples);
    if (options.measure_one_shot_encode ||
        options.r1_small_reduction_mode >= 0 ||
        options.r1_fixed_avx2_mode >= 0)
    {
        json << ",\n    \"one_shot_encode\": ";
        WriteSummary(json, one_shot_encode,
            encode_input_bytes, "input_GB_per_s",
            encode_output_bytes, "parity_output_GB_per_s",
            4, options.retain_samples);
    }
    if (options.one_shot_plan_setup_mode >= 0)
    {
        json << ",\n    \"one_shot_transient_plan_setup\": ";
        WriteSetupSummary(json, one_shot_transient_plan_setup,
            4, options.retain_samples);
        json << ",\n    \"one_shot_transient_execution\": ";
        WriteSummary(json, one_shot_transient_execution,
            decode_input_bytes, "offered_received_GB_per_s",
            decode_output_bytes, "repaired_output_GB_per_s",
            4, options.retain_samples);
        json << ",\n    \"one_shot_transient_amortized_at_reuse\": ";
        WriteAmortizedDecodeSummary(json, one_shot_transient_plan_setup,
            one_shot_transient_execution, options.reuse,
            decode_input_bytes, decode_output_bytes, 4);
    }
    json << ",\n    \"decode_plan_setup\": ";
    WriteSetupSummary(json, plan_setup, 4, options.retain_samples);
#if defined(LEO2_BENCHMARK_PREVALIDATED_BATCH)
    json << ",\n    \"decode_binding_setup\": ";
    WriteSetupSummary(json, decode_binding_setup, 4, options.retain_samples);
#endif
    json << ",\n    \"decode_execution\": ";
    WriteSummary(json, decode_execution, decode_input_bytes, "offered_received_GB_per_s",
        decode_output_bytes, "repaired_output_GB_per_s", 4, options.retain_samples);
    json << ",\n    \"decode_amortized_at_reuse\": ";
    WriteAmortizedDecodeSummary(json, plan_setup, decode_execution, options.reuse,
        decode_input_bytes, decode_output_bytes, 4);
    if (options.measure_one_shot_decode)
    {
        json << ",\n    \"one_shot_decode_including_setup\": ";
        WriteSummary(json, one_shot_decode,
            decode_input_bytes, "offered_received_GB_per_s",
            decode_output_bytes, "repaired_output_GB_per_s",
            4, options.retain_samples);
    }
    json << ",\n    \"rate_semantics\": "
         << "\"offered_received counts all non-null shard pointers supplied; "
         << "a plan may read a deterministic subset\"";
    json << "\n  },\n"
         << "  \"legacy\": {\n"
         << "    \"available\": " << (legacy_available ? "true" : "false") << ",\n"
         << "    \"unavailable_reason\": ";
    if (legacy_available)
        json << "null,\n";
    else
        json << '"' << JsonEscape(legacy_reason) << "\",\n";
    json << "    \"codec_setup\": null,\n"
         << "    \"decode_timing_includes_setup\": true,\n"
         << "    \"encode_execution\": ";
    if (legacy_available)
        WriteSummary(json, legacy_encode, encode_input_bytes, "input_GB_per_s",
            encode_output_bytes, "parity_output_GB_per_s", 4, options.retain_samples);
    else
        json << "null";
    json << ",\n    \"decode_including_setup\": ";
    if (legacy_available)
        WriteSummary(json, legacy_decode, decode_input_bytes, "offered_received_GB_per_s",
            decode_output_bytes, "repaired_output_GB_per_s", 4, options.retain_samples);
    else
        json << "null";
    json << "\n  }\n}\n";

    if (options.output == "-")
        std::cout << json.str();
    else
    {
        std::ofstream output(options.output.c_str(), std::ios::out | std::ios::trunc);
        if (!output)
            Fail("cannot open JSON output: " + options.output);
        output << json.str();
        if (!output)
            Fail("failed writing JSON output: " + options.output);
    }

    leo2_decode_batch_binding_destroy(decode_batch_binding);
    leo2_encode_batch_binding_destroy(encode_batch_binding);
    leo2_decode_plan_destroy(one_shot_transient_plan);
    leo2_decode_plan_destroy(plan);
    leo2_codec_destroy(codec);
    leo2_context_destroy(context);
    return 0;
}

} // namespace

int main(int argc, char** argv)
{
    try
    {
        return Run(ParseOptions(argc, argv));
    }
    catch (const std::exception& error)
    {
        std::cerr << "leopard2 benchmark: " << error.what() << std::endl;
        return 1;
    }
}
