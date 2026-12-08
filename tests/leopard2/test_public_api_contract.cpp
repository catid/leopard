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
#include "Leopard2Backend.h"
#include "LeopardCommon.h"

#include <algorithm>
#include <atomic>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <memory>
#include <new>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#if defined(__linux__)
#include <sched.h>
#endif

#if defined(_MSC_VER)
#include <malloc.h>
#endif

extern "C" {
uint32_t leo2_test_context_worker_count(const leo2_context* context);
void leo2_test_set_thread_start_fault(int enabled);
unsigned leo2_test_thread_start_fault_consumptions(void);
}

namespace {

class AlignedBuffer
{
public:
    explicit AlignedBuffer(size_t bytes)
        : data_(NULL)
        , bytes_(bytes)
    {
        if (bytes_ == 0)
            return;
#if defined(_MSC_VER)
        data_ = _aligned_malloc(bytes_, leo2_scratch_alignment());
#else
        if (posix_memalign(&data_, leo2_scratch_alignment(), bytes_) != 0)
            data_ = NULL;
#endif
        if (!data_)
            throw std::bad_alloc();
        memset(data_, 0, bytes_);
    }

    ~AlignedBuffer()
    {
#if defined(_MSC_VER)
        _aligned_free(data_);
#else
        free(data_);
#endif
    }

    void* data() { return data_; }
    const void* data() const { return data_; }
    size_t size() const { return bytes_; }

private:
    AlignedBuffer(const AlignedBuffer&);
    AlignedBuffer& operator=(const AlignedBuffer&);

    void* data_;
    size_t bytes_;
};

class ContextOwner
{
public:
    ContextOwner() : context(NULL) {}
    ~ContextOwner() { leo2_context_destroy(context); }
    leo2_context* context;

private:
    ContextOwner(const ContextOwner&);
    ContextOwner& operator=(const ContextOwner&);
};

class CodecOwner
{
public:
    CodecOwner() : codec(NULL) {}
    ~CodecOwner() { leo2_codec_destroy(codec); }
    leo2_codec* codec;

private:
    CodecOwner(const CodecOwner&);
    CodecOwner& operator=(const CodecOwner&);
};

class PlanOwner
{
public:
    PlanOwner() : plan(NULL) {}
    ~PlanOwner() { leo2_decode_plan_destroy(plan); }
    leo2_decode_plan* plan;

private:
    PlanOwner(const PlanOwner&);
    PlanOwner& operator=(const PlanOwner&);
};

typedef std::vector<uint8_t> Bytes;
typedef std::vector<Bytes> Shards;

struct Counts
{
    Counts()
        : result_strings(0)
        , introspection_checks(0)
        , alias_checks(0)
        , scratch_checks(0)
        , scheduler_checks(0)
        , concurrent_batches(0)
        , batch_failure_checks(0)
        , legacy_checks(0)
    {}

    uint64_t result_strings;
    uint64_t introspection_checks;
    uint64_t alias_checks;
    uint64_t scratch_checks;
    uint64_t scheduler_checks;
    uint64_t concurrent_batches;
    uint64_t batch_failure_checks;
    uint64_t legacy_checks;
};

void require(bool condition, const std::string& operation)
{
    if (!condition)
        throw std::runtime_error(operation);
}

void require_result(
    leo2_result actual,
    leo2_result expected,
    const std::string& operation)
{
    if (actual == expected)
        return;
    throw std::runtime_error(operation + ": got " + leo2_result_string(actual) +
        " (" + std::to_string(static_cast<int>(actual)) + "), expected " +
        leo2_result_string(expected) + " (" +
        std::to_string(static_cast<int>(expected)) + ")");
}

std::vector<const void*> const_pointers(const Shards& shards)
{
    std::vector<const void*> pointers(shards.size(), NULL);
    for (size_t i = 0; i < shards.size(); ++i)
        pointers[i] = &shards[i][0];
    return pointers;
}

std::vector<void*> mutable_pointers(Shards& shards)
{
    std::vector<void*> pointers(shards.size(), NULL);
    for (size_t i = 0; i < shards.size(); ++i)
        pointers[i] = &shards[i][0];
    return pointers;
}

void fill_shards(Shards& shards, uint32_t seed)
{
    uint32_t state = seed;
    for (size_t shard = 0; shard < shards.size(); ++shard)
        for (size_t byte_i = 0; byte_i < shards[shard].size(); ++byte_i)
        {
            state = state * 1664525u + 1013904223u;
            shards[shard][byte_i] = static_cast<uint8_t>(
                (state >> 24) ^ (shard * 29u + byte_i * 7u));
        }
}

leo2_backend expected_backend_from_environment()
{
    const char* name = std::getenv("LEO2_EXPECT_BACKEND");
    if (!name || !name[0])
        return LEO2_BACKEND_AUTO;
    if (strcmp(name, "scalar") == 0)
        return LEO2_BACKEND_SCALAR;
    if (strcmp(name, "ssse3") == 0)
        return LEO2_BACKEND_SSSE3;
    if (strcmp(name, "avx2") == 0)
        return LEO2_BACKEND_AVX2;
    if (strcmp(name, "neon") == 0)
        return LEO2_BACKEND_NEON;
    if (strcmp(name, "avx512") == 0 || strcmp(name, "avx512vl") == 0)
        return LEO2_BACKEND_AVX512;
    if (strcmp(name, "gfni") == 0 || strcmp(name, "avx2-gfni") == 0)
        return LEO2_BACKEND_GFNI;
    throw std::runtime_error("unknown LEO2_EXPECT_BACKEND value");
}

void test_result_strings(Counts* counts)
{
    struct Expected
    {
        leo2_result result;
        const char* text;
    };
    const Expected expected[] = {
        { LEO2_SUCCESS, "Operation succeeded" },
        { LEO2_NEED_MORE_DATA, "Not enough received shards" },
        { LEO2_INVALID_ARGUMENT, "Invalid argument" },
        { LEO2_INVALID_COUNTS, "Invalid or unsupported shard counts" },
        { LEO2_UNSUPPORTED, "Requested profile, field, or backend is unsupported" },
        { LEO2_SCRATCH_TOO_SMALL, "Scratch buffer is too small" },
        { LEO2_BAD_ALIGNMENT, "Scratch buffer has insufficient alignment" },
        { LEO2_OVERLAP, "Unsupported input, output, or scratch overlap" },
        { LEO2_OUT_OF_MEMORY, "Allocation failed during setup" },
        { LEO2_INTERNAL_ERROR, "Internal initialization or execution error" }
    };
    for (size_t i = 0; i < sizeof(expected) / sizeof(expected[0]); ++i)
    {
        const char* actual = leo2_result_string(expected[i].result);
        require(actual != NULL && strcmp(actual, expected[i].text) == 0,
            "result string mismatch for value " +
            std::to_string(static_cast<int>(expected[i].result)));
        ++counts->result_strings;
    }
    require(strcmp(leo2_result_string(static_cast<leo2_result>(1)),
        "Unknown Leopard2 result") == 0, "positive unknown result string mismatch");
    require(strcmp(leo2_result_string(static_cast<leo2_result>(-100)),
        "Unknown Leopard2 result") == 0, "negative unknown result string mismatch");
    counts->result_strings += 2;
}

void verify_codec_identity(
    const leo2_codec* codec,
    uint32_t k,
    uint32_t r,
    uint32_t n,
    uint32_t padded,
    leo2_profile profile,
    leo2_field field,
    leo2_shard_layout layout,
    Counts* counts)
{
    require(leo2_codec_original_count(codec) == k, "original-count introspection");
    require(leo2_codec_recovery_count(codec) == r, "recovery-count introspection");
    require(leo2_codec_parent_count(codec) == n, "parent-count introspection");
    require(leo2_codec_padded_side(codec) == padded, "padded-side introspection");
    require(leo2_codec_profile(codec) == profile, "profile introspection");
    require(leo2_codec_field(codec) == field, "field introspection");
    require(leo2_codec_shard_layout(codec) == layout, "layout introspection");
    counts->introspection_checks += 7;
}

void test_introspection_and_null_contracts(
    leo2_context* context,
    Counts* counts)
{
    const size_t alignment = leo2_scratch_alignment();
    require(alignment != 0 && (alignment & (alignment - 1)) == 0,
        "scratch alignment is not a nonzero power of two");
    ++counts->introspection_checks;

    require(leo2_context_backend(NULL) == LEO2_BACKEND_AUTO,
        "null context backend sentinel");
    require(leo2_context_thread_count(NULL) == 0,
        "null context thread-count sentinel");
    require(leo2_codec_original_count(NULL) == 0, "null codec K sentinel");
    require(leo2_codec_recovery_count(NULL) == 0, "null codec R sentinel");
    require(leo2_codec_parent_count(NULL) == 0, "null codec N sentinel");
    require(leo2_codec_padded_side(NULL) == 0, "null codec padded sentinel");
    require(leo2_codec_profile(NULL) == LEO2_PROFILE_AUTO,
        "null codec profile sentinel");
    require(leo2_codec_field(NULL) == LEO2_FIELD_AUTO,
        "null codec field sentinel");
    require(leo2_codec_shard_layout(NULL) == LEO2_SHARD_LAYOUT_NATIVE_V1,
        "null codec layout sentinel");
    require(leo2_decode_plan_missing_original_count(NULL) == 0,
        "null plan missing-count sentinel");
    counts->introspection_checks += 10;

    const leo2_backend live_backend = leo2_context_backend(context);
    require(live_backend != LEO2_BACKEND_AUTO,
        "live context reports AUTO backend");
    require(leo2_context_thread_count(context) == 4,
        "explicit context thread count was not retained");
    require(live_backend >= LEO2_BACKEND_SCALAR &&
            live_backend <= LEO2_BACKEND_GFNI,
        "live context reports an out-of-range backend");
    const leo2_backend expected_backend = expected_backend_from_environment();
    if (expected_backend != LEO2_BACKEND_AUTO)
        require(live_backend == expected_backend,
            "forced build backend introspection mismatch");
    counts->introspection_checks += 3;

    leo2_context_options context_options;
    memset(&context_options, 0, sizeof(context_options));
    context_options.struct_size = sizeof(context_options);
    context_options.backend = leo2_context_backend(context);
    context_options.thread_count = 1;
    ContextOwner explicitly_selected;
    require_result(leo2_context_create(&context_options,
        &explicitly_selected.context), LEO2_SUCCESS,
        "explicit actual-backend context create");
    require(leo2_context_backend(explicitly_selected.context) ==
            leo2_context_backend(context) &&
        leo2_context_thread_count(explicitly_selected.context) == 1,
        "explicit backend/thread context introspection mismatch");
    counts->introspection_checks += 2;

    struct LargerContextOptions
    {
        leo2_context_options base;
        uint64_t ignored_tail;
    };
    LargerContextOptions larger_context;
    memset(&larger_context, 0, sizeof(larger_context));
    larger_context.base.struct_size = sizeof(larger_context);
    larger_context.base.backend = leo2_context_backend(context);
    larger_context.base.thread_count = 1;
    larger_context.ignored_tail = UINT64_C(0xfeedfacecafebeef);
    ContextOwner tail_context;
    require_result(leo2_context_create(&larger_context.base,
        &tail_context.context), LEO2_SUCCESS,
        "larger context options with ignored tail");
    require(leo2_context_thread_count(tail_context.context) == 1,
        "larger context options changed known fields");
    counts->introspection_checks += 2;

    leo2_context_options reserved_context = context_options;
    reserved_context.reserved = 1;
    leo2_context* rejected_context = reinterpret_cast<leo2_context*>(
        static_cast<uintptr_t>(1));
    const leo2_result reserved_context_result = leo2_context_create(
        &reserved_context, &rejected_context);
    if (reserved_context_result == LEO2_SUCCESS)
    {
        leo2_context_destroy(rejected_context);
        rejected_context = NULL;
    }
    require_result(reserved_context_result, LEO2_INVALID_ARGUMENT,
        "nonzero context reserved field");
    require(rejected_context == NULL,
        "reserved-context failure did not clear output");
    counts->introspection_checks += 2;

    require_result(leo2_context_create(&context_options, NULL),
        LEO2_INVALID_ARGUMENT, "null context output");
    leo2_codec* ignored_codec = reinterpret_cast<leo2_codec*>(
        static_cast<uintptr_t>(1));
    require_result(leo2_codec_create(NULL, 3, 2, LEO2_PROFILE_AUTO,
        LEO2_FIELD_AUTO, NULL, &ignored_codec), LEO2_INVALID_ARGUMENT,
        "null context codec create");
    require(ignored_codec == NULL,
        "null-context codec failure did not clear output");
    ignored_codec = reinterpret_cast<leo2_codec*>(static_cast<uintptr_t>(1));
    require_result(leo2_codec_create(context, 0, 2, LEO2_PROFILE_AUTO,
        LEO2_FIELD_AUTO, NULL, &ignored_codec), LEO2_INVALID_ARGUMENT,
        "zero-count codec create");
    require(ignored_codec == NULL,
        "zero-count codec failure did not clear output");
    require_result(leo2_codec_create(context, 3, 2, LEO2_PROFILE_AUTO,
        LEO2_FIELD_AUTO, NULL, NULL), LEO2_INVALID_ARGUMENT,
        "null codec output");
    leo2_encode_batch_binding* invalid_binding =
        reinterpret_cast<leo2_encode_batch_binding*>(
            static_cast<uintptr_t>(1));
    require_result(leo2_encode_batch_binding_create(
        NULL, NULL, 0, &invalid_binding), LEO2_INVALID_ARGUMENT,
        "null codec encode binding create");
    require(invalid_binding == NULL,
        "failed encode binding creation did not clear output");
    require_result(leo2_encode_batch_binding_create(
        NULL, NULL, 0, NULL), LEO2_INVALID_ARGUMENT,
        "null encode binding output");
    require(leo2_encode_batch_binding_item_count(NULL) == 0,
        "null encode binding item-count sentinel");
    require_result(leo2_encode_batch_binding_execute(NULL),
        LEO2_INVALID_ARGUMENT, "null encode binding execute");
    leo2_decode_batch_binding* invalid_decode_binding =
        reinterpret_cast<leo2_decode_batch_binding*>(
            static_cast<uintptr_t>(1));
    require_result(leo2_decode_batch_binding_create(
        NULL, NULL, 0, &invalid_decode_binding), LEO2_INVALID_ARGUMENT,
        "null plan decode binding create");
    require(invalid_decode_binding == NULL,
        "failed decode binding creation did not clear output");
    require_result(leo2_decode_batch_binding_create(
        NULL, NULL, 0, NULL), LEO2_INVALID_ARGUMENT,
        "null decode binding output");
    require(leo2_decode_batch_binding_item_count(NULL) == 0,
        "null decode binding item-count sentinel");
    require_result(leo2_decode_batch_binding_execute(NULL),
        LEO2_INVALID_ARGUMENT, "null decode binding execute");
    leo2_context_destroy(NULL);
    leo2_codec_destroy(NULL);
    leo2_decode_plan_destroy(NULL);
    leo2_encode_batch_binding_destroy(NULL);
    leo2_decode_batch_binding_destroy(NULL);
    counts->introspection_checks += 20;

    CodecOwner high;
    require_result(leo2_codec_create(context, 9, 7, LEO2_PROFILE_AUTO,
        LEO2_FIELD_AUTO, NULL, &high.codec), LEO2_SUCCESS,
        "AUTO high codec create");
    verify_codec_identity(high.codec, 9, 7, 32, 8,
        LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8,
        LEO2_SHARD_LAYOUT_NATIVE_V1, counts);

    CodecOwner low;
    require_result(leo2_codec_create(context, 5, 11, LEO2_PROFILE_AUTO,
        LEO2_FIELD_AUTO, NULL, &low.codec), LEO2_SUCCESS,
        "AUTO low codec create");
    verify_codec_identity(low.codec, 5, 11, 32, 8,
        LEO2_PROFILE_LOW_V1, LEO2_FIELD_GF8,
        LEO2_SHARD_LAYOUT_NATIVE_V1, counts);

    leo2_codec_options options;
    memset(&options, 0, sizeof(options));
    options.struct_size = sizeof(options);
    options.shard_layout = LEO2_SHARD_LAYOUT_GF16_PADDED_ODD_V1;
    CodecOwner padded;
    require_result(leo2_codec_create(context, 5, 3,
        LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF16, &options,
        &padded.codec), LEO2_SUCCESS, "padded GF16 codec create");
    verify_codec_identity(padded.codec, 5, 3, 16, 4,
        LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF16,
        LEO2_SHARD_LAYOUT_GF16_PADDED_ODD_V1, counts);

    struct LargerCodecOptions
    {
        leo2_codec_options base;
        uint64_t ignored_tail;
    };
    LargerCodecOptions larger_codec;
    memset(&larger_codec, 0, sizeof(larger_codec));
    larger_codec.base.struct_size = sizeof(larger_codec);
    larger_codec.ignored_tail = UINT64_C(0x0123456789abcdef);
    CodecOwner tail_codec;
    require_result(leo2_codec_create(context, 3, 2,
        LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8, &larger_codec.base,
        &tail_codec.codec), LEO2_SUCCESS,
        "larger codec options with ignored tail");
    verify_codec_identity(tail_codec.codec, 3, 2, 8, 2,
        LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8,
        LEO2_SHARD_LAYOUT_NATIVE_V1, counts);

    leo2_codec_options reserved_codec;
    memset(&reserved_codec, 0, sizeof(reserved_codec));
    reserved_codec.struct_size = sizeof(reserved_codec);
    reserved_codec.reserved = 1;
    CodecOwner rejected_codec;
    require_result(leo2_codec_create(context, 3, 2,
        LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8, &reserved_codec,
        &rejected_codec.codec), LEO2_INVALID_ARGUMENT,
        "nonzero codec reserved field");
    require(rejected_codec.codec == NULL,
        "reserved-codec failure did not clear output");
    counts->introspection_checks += 2;

    leo2_codec* experimental_codec = reinterpret_cast<leo2_codec*>(
        static_cast<uintptr_t>(1));
    require_result(leo2_codec_create(context, 3, 2,
        LEO2_PROFILE_EXACT_EXPERIMENTAL_V1, LEO2_FIELD_GF8, NULL,
        &experimental_codec), LEO2_UNSUPPORTED,
        "explicit unsupported exact profile");
    require(experimental_codec == NULL,
        "unsupported exact-profile failure did not clear output");
    counts->introspection_checks += 2;

    leo2_codec_options diagnostic_options;
    memset(&diagnostic_options, 0, sizeof(diagnostic_options));
    diagnostic_options.struct_size = sizeof(diagnostic_options);
    diagnostic_options.flags = LEO2_CODEC_FORCE_GENERIC_DECODE;
    CodecOwner diagnostic_codec;
    require_result(leo2_codec_create(context, 3, 2,
        LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8,
        &diagnostic_options, &diagnostic_codec.codec), LEO2_SUCCESS,
        "diagnostic decoder option");
    verify_codec_identity(diagnostic_codec.codec, 3, 2, 8, 2,
        LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8,
        LEO2_SHARD_LAYOUT_NATIVE_V1, counts);

    uint8_t valid_original_present[9];
    uint8_t valid_recovery_present[7];
    memset(valid_original_present, 1, sizeof(valid_original_present));
    memset(valid_recovery_present, 1, sizeof(valid_recovery_present));
    leo2_decode_plan* invalid_plan = reinterpret_cast<leo2_decode_plan*>(
        static_cast<uintptr_t>(1));
    require_result(leo2_decode_plan_create(NULL, valid_original_present,
        valid_recovery_present, &invalid_plan), LEO2_INVALID_ARGUMENT,
        "null codec plan create");
    require(invalid_plan == NULL,
        "null-codec plan creation did not clear output");
    invalid_plan = reinterpret_cast<leo2_decode_plan*>(
        static_cast<uintptr_t>(1));
    require_result(leo2_decode_plan_create(high.codec, NULL,
        valid_recovery_present, &invalid_plan), LEO2_INVALID_ARGUMENT,
        "null original-presence plan create");
    require(invalid_plan == NULL,
        "invalid plan creation did not clear output");
    invalid_plan = reinterpret_cast<leo2_decode_plan*>(
        static_cast<uintptr_t>(1));
    require_result(leo2_decode_plan_create(high.codec,
        valid_original_present, valid_recovery_present, NULL),
        LEO2_INVALID_ARGUMENT, "null plan output");
    counts->introspection_checks += 5;

    PlanOwner valid_plan;
    require_result(leo2_decode_plan_create(high.codec,
        valid_original_present, valid_recovery_present, &valid_plan.plan),
        LEO2_SUCCESS, "valid no-loss plan for scratch contracts");
    require_result(leo2_decode_plan_execute(valid_plan.plan, 0,
        NULL, NULL, NULL, NULL, 0), LEO2_SUCCESS,
        "zero-byte no-loss plan execute");
    require_result(leo2_decode(high.codec, 0,
        valid_original_present, valid_recovery_present,
        NULL, NULL, NULL, NULL, 0), LEO2_SUCCESS,
        "zero-byte one-shot no-loss decode");

    size_t scratch_bytes = 101;
    require_result(leo2_encode_scratch_size(NULL, 17, &scratch_bytes),
        LEO2_INVALID_ARGUMENT, "null codec encode scratch query");
    require(scratch_bytes == 0,
        "failed null-codec encode scratch query retained output");
    scratch_bytes = 102;
    require_result(leo2_encode_scratch_size(high.codec, 0, &scratch_bytes),
        LEO2_INVALID_ARGUMENT, "zero-byte encode scratch query");
    require(scratch_bytes == 0,
        "failed zero-byte encode scratch query retained output");
    require_result(leo2_encode_scratch_size(high.codec, 17, NULL),
        LEO2_INVALID_ARGUMENT, "null encode scratch output");
    scratch_bytes = 103;
    require_result(leo2_decode_scratch_size(NULL, 17, &scratch_bytes),
        LEO2_INVALID_ARGUMENT, "null codec decode scratch query");
    require(scratch_bytes == 0,
        "failed null-codec decode scratch query retained output");
    scratch_bytes = 104;
    require_result(leo2_decode_scratch_size(high.codec, 0, &scratch_bytes),
        LEO2_INVALID_ARGUMENT, "zero-byte decode scratch query");
    require(scratch_bytes == 0,
        "failed zero-byte decode scratch query retained output");
    require_result(leo2_decode_scratch_size(high.codec, 17, NULL),
        LEO2_INVALID_ARGUMENT, "null decode scratch output");
    scratch_bytes = 105;
    require_result(leo2_decode_plan_scratch_size(NULL, 17, &scratch_bytes),
        LEO2_INVALID_ARGUMENT, "null plan scratch query");
    require(scratch_bytes == 0,
        "failed null-plan scratch query retained output");
    scratch_bytes = 106;
    require_result(leo2_decode_plan_scratch_size(valid_plan.plan, 0,
        &scratch_bytes), LEO2_INVALID_ARGUMENT,
        "zero-byte plan scratch query");
    require(scratch_bytes == 0,
        "failed zero-byte plan scratch query retained output");
    require_result(leo2_decode_plan_scratch_size(valid_plan.plan, 17, NULL),
        LEO2_INVALID_ARGUMENT, "null plan scratch output");

    const uintptr_t invalid_size_address =
        std::numeric_limits<uintptr_t>::max() - (sizeof(size_t) - 1u);
    size_t* const invalid_size_output =
        reinterpret_cast<size_t*>(invalid_size_address);
    const uintptr_t invalid_u64_address =
        std::numeric_limits<uintptr_t>::max() - (sizeof(uint64_t) - 1u);
    uint64_t* const invalid_u64_output =
        reinterpret_cast<uint64_t*>(invalid_u64_address);
    require_result(leo2_codec_wire_shard_bytes(
        padded.codec, 1, invalid_u64_output), LEO2_INVALID_ARGUMENT,
        "unrepresentable wire-size output span");
    require_result(leo2_encode_scratch_size(
        high.codec, 17, invalid_size_output), LEO2_INVALID_ARGUMENT,
        "unrepresentable encode scratch output span");
    require_result(leo2_encode_batch_preflight_scratch_size(
        high.codec, 9, invalid_size_output), LEO2_INVALID_ARGUMENT,
        "unrepresentable encode-batch scratch output span");
    require_result(leo2_encode_batch_binding_create(high.codec, NULL, 1,
        reinterpret_cast<leo2_encode_batch_binding**>(
            invalid_size_address)), LEO2_INVALID_ARGUMENT,
        "unrepresentable encode-binding output span");
    require_result(leo2_decode_batch_binding_create(valid_plan.plan, NULL, 1,
        reinterpret_cast<leo2_decode_batch_binding**>(
            invalid_size_address)), LEO2_INVALID_ARGUMENT,
        "unrepresentable decode-binding output span");
    require_result(leo2_decode_plan_scratch_size(
        valid_plan.plan, 17, invalid_size_output), LEO2_INVALID_ARGUMENT,
        "unrepresentable plan scratch output span");
    require_result(leo2_decode_plan_batch_preflight_scratch_size(
        valid_plan.plan, 9, invalid_size_output), LEO2_INVALID_ARGUMENT,
        "unrepresentable decode-batch scratch output span");
    require_result(leo2_decode_scratch_size(
        high.codec, 17, invalid_size_output), LEO2_INVALID_ARGUMENT,
        "unrepresentable one-shot scratch output span");
    require_result(leo2_encode(NULL, 17, NULL, NULL, NULL, 0),
        LEO2_INVALID_ARGUMENT, "null codec encode");
    require_result(leo2_encode_batch(NULL, NULL, 0),
        LEO2_INVALID_ARGUMENT, "null codec empty batch");
    require_result(leo2_decode_plan_execute(NULL, 17, NULL, NULL, NULL,
        NULL, 0), LEO2_INVALID_ARGUMENT, "null plan execute");
    require_result(leo2_decode_plan_execute_batch(NULL, NULL, 0),
        LEO2_INVALID_ARGUMENT, "null plan empty batch");
    counts->introspection_checks += 30;
}

void test_default_affinity_thread_budget(Counts* counts)
{
#if defined(__linux__)
    cpu_set_t saved;
    CPU_ZERO(&saved);
    require(sched_getaffinity(0, sizeof(saved), &saved) == 0,
        "cannot read Linux affinity for default-thread test");

    cpu_set_t limited;
    CPU_ZERO(&limited);
    uint32_t selected = 0;
    for (int cpu = 0; cpu < CPU_SETSIZE && selected < 2; ++cpu)
    {
        if (CPU_ISSET(cpu, &saved))
        {
            CPU_SET(cpu, &limited);
            ++selected;
        }
    }
    require(selected != 0, "Linux affinity mask contains no CPUs");
    require(sched_setaffinity(0, sizeof(limited), &limited) == 0,
        "cannot constrain Linux affinity for default-thread test");

    leo2_context* raw_context = NULL;
    const leo2_result create_result = leo2_context_create(NULL, &raw_context);
    const int restore_result = sched_setaffinity(0, sizeof(saved), &saved);
    ContextOwner context;
    context.context = raw_context;
    require(restore_result == 0,
        "cannot restore Linux affinity after default-thread test");
    require_result(create_result, LEO2_SUCCESS,
        "affinity-constrained default context create");
    require(leo2_context_thread_count(context.context) == selected,
        "default context ignored the Linux allowed CPU set");
    require(leo2_test_context_worker_count(context.context) == 0,
        "unused default context eagerly started worker threads");
    counts->scheduler_checks += 3;
#else
    ContextOwner context;
    require_result(leo2_context_create(NULL, &context.context),
        LEO2_SUCCESS, "default context create");
    require(leo2_context_thread_count(context.context) >= 1 &&
            leo2_context_thread_count(context.context) <= 128,
        "default context thread budget is out of range");
    require(leo2_test_context_worker_count(context.context) == 0,
        "unused default context eagerly started worker threads");
    counts->scheduler_checks += 2;
#endif
}

void test_alias_and_scratch_contracts(leo2_context* context, Counts* counts)
{
    const size_t bytes = 17;
    CodecOwner xor_codec;
    require_result(leo2_codec_create(context, 3, 1,
        LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8, NULL,
        &xor_codec.codec), LEO2_SUCCESS, "XOR codec create");

    Bytes a(bytes, 0);
    Bytes c(bytes, 0);
    for (size_t i = 0; i < bytes; ++i)
    {
        a[i] = static_cast<uint8_t>(i * 13u + 5u);
        c[i] = static_cast<uint8_t>(i * 29u + 11u);
    }
    const void* original[3] = { &a[0], &a[0], &c[0] };
    Bytes parity(bytes, 0xa5);
    void* recovery[1] = { &parity[0] };
    size_t encode_scratch_bytes = 0;
    require_result(leo2_encode_scratch_size(xor_codec.codec, bytes,
        &encode_scratch_bytes), LEO2_SUCCESS, "encode scratch query");
    require(encode_scratch_bytes > 1, "encode scratch is unexpectedly tiny");
    AlignedBuffer encode_scratch(encode_scratch_bytes +
        leo2_scratch_alignment());
    require_result(leo2_encode(xor_codec.codec, bytes, original, recovery,
        encode_scratch.data(), encode_scratch_bytes), LEO2_SUCCESS,
        "allowed encode input-input alias");
    require(parity == c, "aliased XOR inputs produced the wrong parity");
    ++counts->alias_checks;

    require_result(leo2_encode(xor_codec.codec, bytes, original, recovery,
        encode_scratch.data(), encode_scratch_bytes - 1),
        LEO2_SCRATCH_TOO_SMALL, "short encode scratch");
    require_result(leo2_encode(xor_codec.codec, bytes, original, recovery,
        static_cast<uint8_t*>(encode_scratch.data()) + 1,
        encode_scratch_bytes), LEO2_BAD_ALIGNMENT,
        "unaligned encode scratch");
    counts->scratch_checks += 2;

    AlignedBuffer encode_collision(std::max(encode_scratch_bytes, bytes));
    memcpy(encode_collision.data(), &a[0], bytes);
    const void* overlapping_original[3] = {
        encode_collision.data(), &a[0], &c[0]
    };
    require_result(leo2_encode(xor_codec.codec, bytes, overlapping_original,
        recovery, encode_collision.data(), encode_scratch_bytes),
        LEO2_OVERLAP, "encode scratch/input overlap");
    void* overlapping_recovery[1] = { encode_collision.data() };
    require_result(leo2_encode(xor_codec.codec, bytes, original,
        overlapping_recovery, encode_collision.data(), encode_scratch_bytes),
        LEO2_OVERLAP, "encode scratch/output overlap");
    AlignedBuffer encode_tail_collision(encode_scratch_bytes + bytes);
    void* tail_recovery[1] = {
        static_cast<uint8_t*>(encode_tail_collision.data()) +
            encode_scratch_bytes
    };
    require_result(leo2_encode(xor_codec.codec, bytes, original,
        tail_recovery, encode_tail_collision.data(),
        encode_tail_collision.size()), LEO2_OVERLAP,
        "encode supplied scratch-tail/output overlap");
    counts->scratch_checks += 3;

    AlignedBuffer encode_metadata_scratch(encode_scratch_bytes);
    const void** scratch_original =
        static_cast<const void**>(encode_metadata_scratch.data());
    for (size_t i = 0; i < 3; ++i)
        scratch_original[i] = original[i];
    require_result(leo2_encode(xor_codec.codec, bytes, scratch_original,
        recovery, encode_metadata_scratch.data(),
        encode_metadata_scratch.size()), LEO2_OVERLAP,
        "encode scratch/original-descriptor overlap");
    void** scratch_recovery =
        static_cast<void**>(encode_metadata_scratch.data());
    scratch_recovery[0] = recovery[0];
    require_result(leo2_encode(xor_codec.codec, bytes, original,
        scratch_recovery, encode_metadata_scratch.data(),
        encode_metadata_scratch.size()), LEO2_OVERLAP,
        "encode scratch/recovery-descriptor overlap");

    void* output_overlaps_original_metadata[1] = {
        const_cast<void*>(static_cast<const void*>(original))
    };
    require_result(leo2_encode(xor_codec.codec, bytes, original,
        output_overlaps_original_metadata, encode_scratch.data(),
        encode_scratch_bytes), LEO2_OVERLAP,
        "encode output/original-descriptor overlap");
    void* output_overlaps_recovery_metadata[1];
    output_overlaps_recovery_metadata[0] =
        output_overlaps_recovery_metadata;
    require_result(leo2_encode(xor_codec.codec, bytes, original,
        output_overlaps_recovery_metadata, encode_scratch.data(),
        encode_scratch_bytes), LEO2_OVERLAP,
        "encode output/recovery-descriptor overlap");

    const uintptr_t near_address_end =
        std::numeric_limits<uintptr_t>::max() - sizeof(void*) + 1;
    const void* const* overflowing_original_metadata =
        reinterpret_cast<const void* const*>(near_address_end);
    require_result(leo2_encode(xor_codec.codec, bytes,
        overflowing_original_metadata, recovery, encode_scratch.data(),
        encode_scratch_bytes), LEO2_INVALID_ARGUMENT,
        "encode overflowing original-descriptor span");
    void* const* overflowing_recovery_metadata =
        reinterpret_cast<void* const*>(near_address_end);
    require_result(leo2_encode(xor_codec.codec, bytes, original,
        overflowing_recovery_metadata, encode_scratch.data(),
        encode_scratch_bytes), LEO2_INVALID_ARGUMENT,
        "encode overflowing recovery-descriptor span");
    require(parity == c,
        "rejected encode metadata overlap changed exact parity");
    counts->alias_checks += 7;

    CodecOwner codec;
    require_result(leo2_codec_create(context, 3, 2,
        LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8, NULL, &codec.codec),
        LEO2_SUCCESS, "decode scratch codec create");
    Shards source(3, Bytes(bytes, 0));
    fill_shards(source, 0x12345678u);
    std::vector<const void*> source_pointers = const_pointers(source);
    Shards encoded(2, Bytes(bytes, 0));
    std::vector<void*> encoded_pointers = mutable_pointers(encoded);
    size_t source_scratch_bytes = 0;
    require_result(leo2_encode_scratch_size(codec.codec, bytes,
        &source_scratch_bytes), LEO2_SUCCESS, "decode fixture encode query");
    AlignedBuffer source_scratch(source_scratch_bytes);
    require_result(leo2_encode(codec.codec, bytes, &source_pointers[0],
        &encoded_pointers[0], source_scratch.data(), source_scratch.size()),
        LEO2_SUCCESS, "decode fixture encode");

    /*
        Exercise the monotonic range-validation path used by ordinary packed
        shard slabs.  Touching adjacent ranges are legal; a sorted output that
        enters an input range and two sorted outputs that overlap must still
        fail before arithmetic begins.
    */
    Bytes monotonic_storage(bytes * 5, 0);
    const void* monotonic_original[3];
    void* monotonic_recovery[2];
    for (size_t i = 0; i < 3; ++i)
    {
        uint8_t* destination = &monotonic_storage[i * bytes];
        memcpy(destination, source_pointers[i], bytes);
        monotonic_original[i] = destination;
    }
    for (size_t i = 0; i < 2; ++i)
        monotonic_recovery[i] = &monotonic_storage[(3 + i) * bytes];
    require_result(leo2_encode(codec.codec, bytes, monotonic_original,
        monotonic_recovery, source_scratch.data(), source_scratch.size()),
        LEO2_SUCCESS, "monotonic packed encode ranges");
    for (size_t i = 0; i < 2; ++i)
        require(memcmp(monotonic_recovery[i], &encoded[i][0], bytes) == 0,
            "monotonic packed encode changed parity");

    const void* monotonic_aliased_original[3] = {
        monotonic_original[0], monotonic_original[0], monotonic_original[2]
    };
    require_result(leo2_encode(codec.codec, bytes,
        monotonic_aliased_original, monotonic_recovery,
        source_scratch.data(), source_scratch.size()),
        LEO2_SUCCESS, "monotonic aliased encode inputs");
    require_result(leo2_encode(codec.codec, bytes, monotonic_original,
        monotonic_recovery, source_scratch.data(), source_scratch.size()),
        LEO2_SUCCESS, "restore monotonic packed encode fixture");
    const Bytes monotonic_storage_before_rejections = monotonic_storage;

    void* monotonic_input_overlap[2] = {
        const_cast<void*>(monotonic_original[1]), monotonic_recovery[1]
    };
    require_result(leo2_encode(codec.codec, bytes, monotonic_original,
        monotonic_input_overlap, source_scratch.data(), source_scratch.size()),
        LEO2_OVERLAP, "monotonic output/input overlap");
    void* monotonic_output_overlap[2] = {
        monotonic_recovery[0],
        static_cast<uint8_t*>(monotonic_recovery[0]) + 1
    };
    require_result(leo2_encode(codec.codec, bytes, monotonic_original,
        monotonic_output_overlap, source_scratch.data(), source_scratch.size()),
        LEO2_OVERLAP, "monotonic output/output overlap");
    require(monotonic_storage == monotonic_storage_before_rejections,
        "rejected monotonic encode overlap changed shard storage");

    /* Pointer order is part of neither the wire profile nor the aliasing
       contract.  Keep the sort/merge fallback covered for callers that store
       shards in an arbitrary allocation order. */
    Bytes unordered_storage(bytes * 5, 0);
    const size_t unordered_input_slot[3] = { 2, 0, 1 };
    for (size_t i = 0; i < 3; ++i)
        memcpy(&unordered_storage[unordered_input_slot[i] * bytes],
            source_pointers[i], bytes);
    const void* unordered_original[3] = {
        &unordered_storage[bytes * 2],
        &unordered_storage[0],
        &unordered_storage[bytes]
    };
    void* unordered_recovery[2] = {
        &unordered_storage[bytes * 4],
        &unordered_storage[bytes * 3]
    };
    require_result(leo2_encode(codec.codec, bytes, unordered_original,
        unordered_recovery, source_scratch.data(), source_scratch.size()),
        LEO2_SUCCESS, "unordered encode range fallback");
    require(memcmp(unordered_recovery[0], &encoded[0][0], bytes) == 0 &&
            memcmp(unordered_recovery[1], &encoded[1][0], bytes) == 0,
        "unordered encode range fallback changed parity");
    const Bytes unordered_before_rejection = unordered_storage;
    void* unordered_input_overlap[2] = {
        unordered_recovery[0], const_cast<void*>(unordered_original[1])
    };
    require_result(leo2_encode(codec.codec, bytes, unordered_original,
        unordered_input_overlap, source_scratch.data(), source_scratch.size()),
        LEO2_OVERLAP, "unordered encode overlap fallback");
    require(unordered_storage == unordered_before_rejection,
        "rejected unordered encode overlap changed shard storage");

    /* A null hole in the public parity array must not split or reorder the
       monotonic requested-output sequence used by the direct sweep. */
    CodecOwner subset_codec;
    require_result(leo2_codec_create(context, 3, 3,
        LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8, NULL,
        &subset_codec.codec), LEO2_SUCCESS,
        "monotonic parity-subset codec create");
    size_t subset_scratch_bytes = 0;
    require_result(leo2_encode_scratch_size(subset_codec.codec, bytes,
        &subset_scratch_bytes), LEO2_SUCCESS,
        "monotonic parity-subset scratch query");
    AlignedBuffer subset_scratch(subset_scratch_bytes);
    Shards subset_expected(3, Bytes(bytes, 0));
    std::vector<void*> subset_expected_pointers =
        mutable_pointers(subset_expected);
    require_result(leo2_encode(subset_codec.codec, bytes,
        &source_pointers[0], &subset_expected_pointers[0],
        subset_scratch.data(), subset_scratch.size()), LEO2_SUCCESS,
        "monotonic parity-subset fixture encode");

    Bytes subset_storage(bytes * 5, 0);
    const void* subset_original[3];
    for (size_t i = 0; i < 3; ++i)
    {
        memcpy(&subset_storage[i * bytes], source_pointers[i], bytes);
        subset_original[i] = &subset_storage[i * bytes];
    }
    void* subset_recovery[3] = {
        &subset_storage[bytes * 3], NULL, &subset_storage[bytes * 4]
    };
    require_result(leo2_encode(subset_codec.codec, bytes, subset_original,
        subset_recovery, subset_scratch.data(), subset_scratch.size()),
        LEO2_SUCCESS, "monotonic parity subset with null hole");
    require(memcmp(subset_recovery[0], &subset_expected[0][0], bytes) == 0 &&
            memcmp(subset_recovery[2], &subset_expected[2][0], bytes) == 0,
        "monotonic parity subset changed requested parity");
    counts->alias_checks += 7;

    /* Exercise the aggregate packed-slab validator outside dedicated tiny
       terminals.  K=17 leaves a partial final T=16 message block and remains
       outside the bounded direct-encode dispatcher. */
    static const size_t dense_k = 17;
    static const size_t dense_r = 9;
    CodecOwner dense_codec;
    require_result(leo2_codec_create(context, dense_k, dense_r,
        LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8, NULL,
        &dense_codec.codec), LEO2_SUCCESS,
        "dense partial-block codec create");
    Shards dense_source(dense_k, Bytes(bytes, 0));
    fill_shards(dense_source, 0x6d2b79f5u);
    std::vector<const void*> dense_source_pointers =
        const_pointers(dense_source);
    Shards dense_expected(dense_r, Bytes(bytes, 0));
    std::vector<void*> dense_expected_pointers =
        mutable_pointers(dense_expected);
    size_t dense_scratch_bytes = 0;
    require_result(leo2_encode_scratch_size(dense_codec.codec, bytes,
        &dense_scratch_bytes), LEO2_SUCCESS,
        "dense partial-block scratch query");
    AlignedBuffer dense_scratch(dense_scratch_bytes);
    require_result(leo2_encode(dense_codec.codec, bytes,
        &dense_source_pointers[0], &dense_expected_pointers[0],
        dense_scratch.data(), dense_scratch.size()), LEO2_SUCCESS,
        "dense partial-block reference encode");

    Bytes dense_storage((dense_k + dense_r) * bytes, 0);
    const void* dense_original[dense_k];
    void* dense_recovery[dense_r];
    for (size_t i = 0; i < dense_k; ++i)
    {
        memcpy(&dense_storage[i * bytes], &dense_source[i][0], bytes);
        dense_original[i] = &dense_storage[i * bytes];
    }
    for (size_t i = 0; i < dense_r; ++i)
        dense_recovery[i] = &dense_storage[(dense_k + i) * bytes];
    require_result(leo2_encode(dense_codec.codec, bytes, dense_original,
        dense_recovery, dense_scratch.data(), dense_scratch.size()),
        LEO2_SUCCESS, "aggregate packed partial-block encode");
    for (size_t i = 0; i < dense_r; ++i)
        require(memcmp(dense_recovery[i], &dense_expected[i][0], bytes) == 0,
            "aggregate packed partial-block encode changed parity");

    const Bytes dense_before_rejections = dense_storage;
    void* dense_input_overlap[dense_r];
    for (size_t i = 0; i < dense_r; ++i)
        dense_input_overlap[i] =
            &dense_storage[(dense_k - 1 + i) * bytes];
    require_result(leo2_encode(dense_codec.codec, bytes, dense_original,
        dense_input_overlap, dense_scratch.data(), dense_scratch.size()),
        LEO2_OVERLAP, "aggregate packed input/output overlap");
    void* dense_scratch_overlap[dense_r];
    for (size_t i = 0; i < dense_r; ++i)
        dense_scratch_overlap[i] =
            static_cast<uint8_t*>(dense_scratch.data()) + i * bytes;
    require_result(leo2_encode(dense_codec.codec, bytes, dense_original,
        dense_scratch_overlap, dense_scratch.data(), dense_scratch.size()),
        LEO2_OVERLAP, "aggregate packed scratch/output overlap");
    const void* dense_overflow_original[dense_k];
    memcpy(dense_overflow_original, dense_original,
        sizeof(dense_overflow_original));
    dense_overflow_original[0] =
        reinterpret_cast<const void*>(near_address_end);
    require_result(leo2_encode(dense_codec.codec, bytes,
        dense_overflow_original, dense_recovery,
        dense_scratch.data(), dense_scratch.size()),
        LEO2_INVALID_ARGUMENT, "aggregate packed overflowing input span");
    void* dense_overflow_recovery[dense_r];
    memcpy(dense_overflow_recovery, dense_recovery,
        sizeof(dense_overflow_recovery));
    dense_overflow_recovery[0] =
        reinterpret_cast<void*>(near_address_end);
    require_result(leo2_encode(dense_codec.codec, bytes, dense_original,
        dense_overflow_recovery, dense_scratch.data(), dense_scratch.size()),
        LEO2_INVALID_ARGUMENT, "aggregate packed overflowing output span");
    require(dense_storage == dense_before_rejections,
        "rejected aggregate packed overlap changed shard storage");

    alignas(64) uint8_t dense_protected_storage[
        sizeof(leo2_encode_batch_item) + dense_r * 17] = {};
    leo2_encode_batch_item* const dense_protected_item =
        new (dense_protected_storage) leo2_encode_batch_item;
    void* dense_protected_recovery[dense_r];
    for (size_t i = 0; i < dense_r; ++i)
        dense_protected_recovery[i] = dense_protected_storage + i * bytes;
    dense_protected_item->shard_bytes = bytes;
    dense_protected_item->original = dense_original;
    dense_protected_item->recovery = dense_protected_recovery;
    dense_protected_item->scratch = dense_scratch.data();
    dense_protected_item->scratch_bytes = dense_scratch.size();
    const leo2_encode_batch_item dense_protected_before =
        *dense_protected_item;
    require_result(leo2_encode_batch(
        dense_codec.codec, dense_protected_item, 1),
        LEO2_OVERLAP, "aggregate packed output/batch-metadata overlap");
    require(memcmp(dense_protected_item, &dense_protected_before,
            sizeof(*dense_protected_item)) == 0,
        "aggregate metadata-overlap rejection changed batch descriptor");
    counts->alias_checks += 6;

    const Shards exact_encoded = encoded;
    AlignedBuffer general_metadata_scratch(source_scratch_bytes);
    const void** general_scratch_original =
        static_cast<const void**>(general_metadata_scratch.data());
    void** general_scratch_recovery = reinterpret_cast<void**>(
        static_cast<uint8_t*>(general_metadata_scratch.data()) + 64);
    for (size_t i = 0; i < source_pointers.size(); ++i)
        general_scratch_original[i] = source_pointers[i];
    for (size_t i = 0; i < encoded_pointers.size(); ++i)
        general_scratch_recovery[i] = encoded_pointers[i];
    require_result(leo2_encode(codec.codec, bytes,
        general_scratch_original, general_scratch_recovery,
        general_metadata_scratch.data(), general_metadata_scratch.size()),
        LEO2_OVERLAP, "multi-output encode metadata/scratch overlap");
    require(encoded == exact_encoded,
        "rejected multi-output metadata overlap changed exact parity");
    counts->alias_checks += 2;

    uint8_t original_present[3] = { 0, 1, 1 };
    uint8_t recovery_present[2] = { 1, 0 };
    PlanOwner plan;
    require_result(leo2_decode_plan_create(codec.codec, original_present,
        recovery_present, &plan.plan), LEO2_SUCCESS, "scratch plan create");
    require(leo2_decode_plan_missing_original_count(plan.plan) == 1,
        "scratch plan missing count");
    size_t decode_scratch_bytes = 0;
    require_result(leo2_decode_plan_scratch_size(plan.plan, bytes,
        &decode_scratch_bytes), LEO2_SUCCESS, "decode scratch query");
    require(decode_scratch_bytes > 1, "decode scratch is unexpectedly tiny");
    AlignedBuffer decode_scratch(decode_scratch_bytes +
        leo2_scratch_alignment());
    const void* decode_original[3] = {
        NULL, source_pointers[1], source_pointers[2]
    };
    const void* decode_recovery[2] = { &encoded[0][0], NULL };
    Bytes restored(bytes, 0xcc);
    void* restored_original[3] = { &restored[0], NULL, NULL };

    require_result(leo2_decode_plan_execute(plan.plan, bytes, decode_original,
        decode_recovery, restored_original, decode_scratch.data(),
        decode_scratch_bytes - 1), LEO2_SCRATCH_TOO_SMALL,
        "short decode scratch");
    require_result(leo2_decode_plan_execute(plan.plan, bytes, decode_original,
        decode_recovery, restored_original,
        static_cast<uint8_t*>(decode_scratch.data()) + 1,
        decode_scratch_bytes), LEO2_BAD_ALIGNMENT,
        "unaligned decode scratch");
    counts->scratch_checks += 2;

    AlignedBuffer decode_collision(std::max(decode_scratch_bytes, bytes));
    memcpy(decode_collision.data(), source[1].data(), bytes);
    const void* overlapping_decode_original[3] = {
        NULL, decode_collision.data(), source_pointers[2]
    };
    require_result(leo2_decode_plan_execute(plan.plan, bytes,
        overlapping_decode_original, decode_recovery, restored_original,
        decode_collision.data(), decode_scratch_bytes), LEO2_OVERLAP,
        "decode scratch/input overlap");
    void* overlapping_restored[3] = {
        decode_collision.data(), NULL, NULL
    };
    require_result(leo2_decode_plan_execute(plan.plan, bytes, decode_original,
        decode_recovery, overlapping_restored, decode_collision.data(),
        decode_scratch_bytes), LEO2_OVERLAP,
        "decode scratch/output overlap");
    AlignedBuffer decode_tail_collision(decode_scratch_bytes + bytes);
    void* tail_restored[3] = {
        static_cast<uint8_t*>(decode_tail_collision.data()) +
            decode_scratch_bytes,
        NULL,
        NULL
    };
    require_result(leo2_decode_plan_execute(plan.plan, bytes, decode_original,
        decode_recovery, tail_restored, decode_tail_collision.data(),
        decode_tail_collision.size()), LEO2_OVERLAP,
        "decode supplied scratch-tail/output overlap");
    counts->scratch_checks += 3;

    AlignedBuffer decode_metadata_scratch(decode_scratch_bytes);
    const void** scratch_decode_original =
        static_cast<const void**>(decode_metadata_scratch.data());
    for (size_t i = 0; i < 3; ++i)
        scratch_decode_original[i] = decode_original[i];
    require_result(leo2_decode_plan_execute(plan.plan, bytes,
        scratch_decode_original, decode_recovery, restored_original,
        decode_metadata_scratch.data(), decode_metadata_scratch.size()),
        LEO2_OVERLAP, "decode scratch/original-descriptor overlap");
    const void** scratch_decode_recovery =
        static_cast<const void**>(decode_metadata_scratch.data());
    for (size_t i = 0; i < 2; ++i)
        scratch_decode_recovery[i] = decode_recovery[i];
    require_result(leo2_decode_plan_execute(plan.plan, bytes,
        decode_original, scratch_decode_recovery, restored_original,
        decode_metadata_scratch.data(), decode_metadata_scratch.size()),
        LEO2_OVERLAP, "decode scratch/recovery-descriptor overlap");
    void** scratch_decode_restored =
        static_cast<void**>(decode_metadata_scratch.data());
    for (size_t i = 0; i < 3; ++i)
        scratch_decode_restored[i] = restored_original[i];
    require_result(leo2_decode_plan_execute(plan.plan, bytes,
        decode_original, decode_recovery, scratch_decode_restored,
        decode_metadata_scratch.data(), decode_metadata_scratch.size()),
        LEO2_OVERLAP, "decode scratch/restored-descriptor overlap");

    void* restored_overlaps_original_metadata[3] = {
        const_cast<void*>(static_cast<const void*>(decode_original)),
        NULL, NULL
    };
    require_result(leo2_decode_plan_execute(plan.plan, bytes,
        decode_original, decode_recovery,
        restored_overlaps_original_metadata, decode_scratch.data(),
        decode_scratch_bytes), LEO2_OVERLAP,
        "decode output/original-descriptor overlap");
    void* restored_overlaps_recovery_metadata[3] = {
        const_cast<void*>(static_cast<const void*>(decode_recovery)),
        NULL, NULL
    };
    require_result(leo2_decode_plan_execute(plan.plan, bytes,
        decode_original, decode_recovery,
        restored_overlaps_recovery_metadata, decode_scratch.data(),
        decode_scratch_bytes), LEO2_OVERLAP,
        "decode output/recovery-descriptor overlap");
    void* restored_overlaps_own_metadata[3] = { NULL, NULL, NULL };
    restored_overlaps_own_metadata[0] = restored_overlaps_own_metadata;
    require_result(leo2_decode_plan_execute(plan.plan, bytes,
        decode_original, decode_recovery, restored_overlaps_own_metadata,
        decode_scratch.data(), decode_scratch_bytes), LEO2_OVERLAP,
        "decode output/restored-descriptor overlap");

    require_result(leo2_decode_plan_execute(plan.plan, bytes,
        reinterpret_cast<const void* const*>(near_address_end),
        decode_recovery, restored_original, decode_scratch.data(),
        decode_scratch_bytes), LEO2_INVALID_ARGUMENT,
        "decode overflowing original-descriptor span");
    require_result(leo2_decode_plan_execute(plan.plan, bytes,
        decode_original,
        reinterpret_cast<const void* const*>(near_address_end),
        restored_original, decode_scratch.data(), decode_scratch_bytes),
        LEO2_INVALID_ARGUMENT,
        "decode overflowing recovery-descriptor span");
    require_result(leo2_decode_plan_execute(plan.plan, bytes,
        decode_original, decode_recovery,
        reinterpret_cast<void* const*>(near_address_end),
        decode_scratch.data(), decode_scratch_bytes),
        LEO2_INVALID_ARGUMENT,
        "decode overflowing restored-descriptor span");
    counts->alias_checks += 9;

    require_result(leo2_decode_plan_execute(plan.plan, bytes, decode_original,
        decode_recovery, restored_original, decode_scratch.data(),
        decode_scratch_bytes), LEO2_SUCCESS, "valid decode after rejections");
    require(restored == source[0], "valid decode restored wrong bytes");

    uint8_t multi_original_present[3] = { 0, 0, 1 };
    uint8_t multi_recovery_present[2] = { 1, 1 };
    PlanOwner multi_plan;
    require_result(leo2_decode_plan_create(codec.codec,
        multi_original_present, multi_recovery_present, &multi_plan.plan),
        LEO2_SUCCESS, "monotonic multi-output plan create");
    size_t multi_scratch_bytes = 0;
    require_result(leo2_decode_plan_scratch_size(multi_plan.plan, bytes,
        &multi_scratch_bytes), LEO2_SUCCESS,
        "monotonic multi-output scratch query");
    AlignedBuffer multi_scratch(multi_scratch_bytes);
    Bytes multi_storage(bytes * 5, 0);
    memcpy(&multi_storage[0], &source[2][0], bytes);
    memcpy(&multi_storage[bytes], &encoded[0][0], bytes);
    memcpy(&multi_storage[bytes * 2], &encoded[1][0], bytes);
    const void* multi_original[3] = {
        NULL, NULL, &multi_storage[0]
    };
    const void* multi_recovery[2] = {
        &multi_storage[bytes], &multi_storage[bytes * 2]
    };
    void* multi_restored[3] = {
        &multi_storage[bytes * 3], &multi_storage[bytes * 4], NULL
    };
    require_result(leo2_decode_plan_execute(multi_plan.plan, bytes,
        multi_original, multi_recovery, multi_restored, multi_scratch.data(),
        multi_scratch.size()), LEO2_SUCCESS,
        "monotonic packed multi-output decode");
    require(memcmp(multi_restored[0], &source[0][0], bytes) == 0 &&
            memcmp(multi_restored[1], &source[1][0], bytes) == 0,
        "monotonic packed multi-output decode restored wrong bytes");
    const Bytes multi_storage_before_rejections = multi_storage;

    void* multi_input_overlap[3] = {
        &multi_storage[bytes], &multi_storage[bytes * 4], NULL
    };
    require_result(leo2_decode_plan_execute(multi_plan.plan, bytes,
        multi_original, multi_recovery, multi_input_overlap,
        multi_scratch.data(), multi_scratch.size()), LEO2_OVERLAP,
        "monotonic decode output/input overlap");
    void* multi_output_overlap[3] = {
        &multi_storage[bytes * 3], &multi_storage[bytes * 3 + 1], NULL
    };
    require_result(leo2_decode_plan_execute(multi_plan.plan, bytes,
        multi_original, multi_recovery, multi_output_overlap,
        multi_scratch.data(), multi_scratch.size()), LEO2_OVERLAP,
        "monotonic decode output/output overlap");
    require(multi_storage == multi_storage_before_rejections,
        "rejected monotonic decode overlap changed shard storage");
    counts->alias_checks += 3;
}

void test_one_shot_presence_alias_contracts(
    leo2_context* context,
    Counts* counts)
{
    const size_t bytes = 17;
    CodecOwner codec;
    require_result(leo2_codec_create(context, 4, 3,
        LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8, NULL, &codec.codec),
        LEO2_SUCCESS, "one-shot presence codec create");

    Shards source(4, Bytes(bytes, 0));
    fill_shards(source, 0xc001d00du);
    std::vector<const void*> source_pointers = const_pointers(source);
    Shards encoded(3, Bytes(bytes, 0));
    std::vector<void*> encoded_pointers = mutable_pointers(encoded);
    size_t encode_scratch_bytes = 0;
    require_result(leo2_encode_scratch_size(codec.codec, bytes,
        &encode_scratch_bytes), LEO2_SUCCESS,
        "one-shot presence encode scratch query");
    AlignedBuffer encode_scratch(encode_scratch_bytes);
    require_result(leo2_encode(codec.codec, bytes, &source_pointers[0],
        &encoded_pointers[0], encode_scratch.data(), encode_scratch.size()),
        LEO2_SUCCESS, "one-shot presence fixture encode");

    const uint8_t exact_original_present[4] = { 0, 0, 1, 1 };
    const uint8_t exact_recovery_present[3] = { 1, 1, 0 };
    const void* decode_original[4] = {
        NULL, NULL, source_pointers[2], source_pointers[3]
    };
    const void* decode_recovery[3] = {
        encoded_pointers[0], encoded_pointers[1], NULL
    };
    Bytes restored0(bytes, 0x91);
    Bytes restored1(bytes, 0x92);
    void* restored_original[4] = {
        &restored0[0], &restored1[0], NULL, NULL
    };
    size_t decode_scratch_bytes = 0;
    require_result(leo2_decode_scratch_size(codec.codec, bytes,
        &decode_scratch_bytes), LEO2_SUCCESS,
        "one-shot presence decode scratch query");
    AlignedBuffer decode_scratch(decode_scratch_bytes);

    /* A disjoint one-shot call remains legal and treats both presence arrays
       as immutable setup metadata. */
    uint8_t original_present[4];
    uint8_t recovery_present[3];
    memcpy(original_present, exact_original_present, sizeof(original_present));
    memcpy(recovery_present, exact_recovery_present, sizeof(recovery_present));
    require_result(leo2_decode(codec.codec, bytes, original_present,
        recovery_present, decode_original, decode_recovery,
        restored_original, decode_scratch.data(), decode_scratch.size()),
        LEO2_SUCCESS, "disjoint one-shot presence decode");
    require(restored0 == source[0] && restored1 == source[1],
        "disjoint one-shot presence decode restored wrong bytes");
    require(memcmp(original_present, exact_original_present,
                sizeof(original_present)) == 0 &&
            memcmp(recovery_present, exact_recovery_present,
                sizeof(recovery_present)) == 0,
        "disjoint one-shot decode changed presence metadata");
    ++counts->alias_checks;

    std::fill(restored0.begin(), restored0.end(), 0x81);
    std::fill(restored1.begin(), restored1.end(), 0x82);
    const Bytes exact_restored0 = restored0;
    const Bytes exact_restored1 = restored1;

    /* Multi-output validation uses scratch for sorted address ranges.  Reject
       before those writes when either presence array resides in scratch. */
    AlignedBuffer original_presence_scratch(decode_scratch_bytes + 1);
    memset(original_presence_scratch.data(), 0x6b,
        original_presence_scratch.size());
    uint8_t* const original_presence_inside_scratch =
        static_cast<uint8_t*>(original_presence_scratch.data()) + 1;
    memcpy(original_presence_inside_scratch, exact_original_present,
        sizeof(exact_original_present));
    Bytes original_presence_scratch_before(
        original_presence_scratch.size(), 0);
    memcpy(&original_presence_scratch_before[0],
        original_presence_scratch.data(), original_presence_scratch.size());
    require_result(leo2_decode(codec.codec, bytes,
        original_presence_inside_scratch,
        exact_recovery_present, decode_original, decode_recovery,
        restored_original, original_presence_scratch.data(),
        original_presence_scratch.size()), LEO2_OVERLAP,
        "one-shot scratch/original-presence overlap");
    require(memcmp(original_presence_scratch.data(),
                &original_presence_scratch_before[0],
                original_presence_scratch.size()) == 0 &&
            restored0 == exact_restored0 && restored1 == exact_restored1,
        "rejected scratch/original-presence overlap changed storage");

    AlignedBuffer recovery_presence_scratch(decode_scratch_bytes);
    memset(recovery_presence_scratch.data(), 0x7c,
        recovery_presence_scratch.size());
    memcpy(recovery_presence_scratch.data(), exact_recovery_present,
        sizeof(exact_recovery_present));
    Bytes recovery_presence_scratch_before(
        recovery_presence_scratch.size(), 0);
    memcpy(&recovery_presence_scratch_before[0],
        recovery_presence_scratch.data(), recovery_presence_scratch.size());
    require_result(leo2_decode(codec.codec, bytes, exact_original_present,
        static_cast<const uint8_t*>(recovery_presence_scratch.data()),
        decode_original, decode_recovery, restored_original,
        recovery_presence_scratch.data(), recovery_presence_scratch.size()),
        LEO2_OVERLAP, "one-shot scratch/recovery-presence overlap");
    require(memcmp(recovery_presence_scratch.data(),
                &recovery_presence_scratch_before[0],
                recovery_presence_scratch.size()) == 0 &&
            restored0 == exact_restored0 && restored1 == exact_restored1,
        "rejected scratch/recovery-presence overlap changed storage");

    /* A restored shard may not overwrite either presence bitmap.  Use a
       shard-sized backing allocation so the rejected range itself is valid. */
    Bytes original_presence_output(bytes, 0x4d);
    memcpy(&original_presence_output[0], exact_original_present,
        sizeof(exact_original_present));
    const Bytes original_presence_output_before = original_presence_output;
    void* output_on_original_presence[4] = {
        &original_presence_output[0], &restored1[0], NULL, NULL
    };
    require_result(leo2_decode(codec.codec, bytes,
        &original_presence_output[0], exact_recovery_present,
        decode_original, decode_recovery, output_on_original_presence,
        decode_scratch.data(), decode_scratch.size()), LEO2_OVERLAP,
        "one-shot output/original-presence overlap");
    require(original_presence_output == original_presence_output_before &&
            restored1 == exact_restored1,
        "rejected output/original-presence overlap changed storage");

    Bytes recovery_presence_output(bytes, 0x5e);
    memcpy(&recovery_presence_output[0], exact_recovery_present,
        sizeof(exact_recovery_present));
    const Bytes recovery_presence_output_before = recovery_presence_output;
    void* output_on_recovery_presence[4] = {
        &recovery_presence_output[0], &restored1[0], NULL, NULL
    };
    require_result(leo2_decode(codec.codec, bytes, exact_original_present,
        &recovery_presence_output[0], decode_original, decode_recovery,
        output_on_recovery_presence, decode_scratch.data(),
        decode_scratch.size()), LEO2_OVERLAP,
        "one-shot output/recovery-presence overlap");
    require(recovery_presence_output == recovery_presence_output_before &&
            restored1 == exact_restored1,
        "rejected output/recovery-presence overlap changed storage");

    /* Presence metadata joins, rather than replaces, the existing protected
       pointer-array metadata.  Exercise both scratch and output rejection in
       the one-shot wrapper and verify all caller-owned metadata is preserved. */
    AlignedBuffer descriptor_scratch(decode_scratch_bytes);
    memset(descriptor_scratch.data(), 0xa6, descriptor_scratch.size());
    const void** scratch_original =
        static_cast<const void**>(descriptor_scratch.data());
    for (size_t i = 0; i < 4; ++i)
        scratch_original[i] = decode_original[i];
    Bytes descriptor_scratch_before(descriptor_scratch.size(), 0);
    memcpy(&descriptor_scratch_before[0], descriptor_scratch.data(),
        descriptor_scratch.size());
    require_result(leo2_decode(codec.codec, bytes, exact_original_present,
        exact_recovery_present, scratch_original, decode_recovery,
        restored_original, descriptor_scratch.data(),
        descriptor_scratch.size()), LEO2_OVERLAP,
        "one-shot scratch/pointer-metadata overlap");
    require(memcmp(descriptor_scratch.data(), &descriptor_scratch_before[0],
                descriptor_scratch.size()) == 0 &&
            restored0 == exact_restored0 && restored1 == exact_restored1,
        "rejected scratch/pointer-metadata overlap changed storage");

    const void* decode_original_before[4];
    const void* decode_recovery_before[3];
    memcpy(decode_original_before, decode_original, sizeof(decode_original));
    memcpy(decode_recovery_before, decode_recovery, sizeof(decode_recovery));
    void* output_on_pointer_metadata[4] = {
        const_cast<void*>(static_cast<const void*>(decode_original)),
        &restored1[0], NULL, NULL
    };
    require_result(leo2_decode(codec.codec, bytes, exact_original_present,
        exact_recovery_present, decode_original, decode_recovery,
        output_on_pointer_metadata, decode_scratch.data(),
        decode_scratch.size()), LEO2_OVERLAP,
        "one-shot output/pointer-metadata overlap");
    require(memcmp(decode_original_before, decode_original,
                sizeof(decode_original)) == 0 &&
            memcmp(decode_recovery_before, decode_recovery,
                sizeof(decode_recovery)) == 0 &&
            restored1 == exact_restored1,
        "rejected output/pointer-metadata overlap changed storage");

    counts->alias_checks += 6;
}

void test_aligned_decode_input_staging_elision(
    leo2_context* context,
    Counts* counts)
{
    struct Case
    {
        uint32_t k;
        uint32_t r;
        leo2_profile profile;
        leo2_field field;
        uint32_t flags;
        size_t ragged_bytes;
    };
    const Case cases[] = {
        { 19, 5, LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8,
          LEO2_CODEC_FORCE_SPECIALIZED_DECODE, 63 },
        { 5, 19, LEO2_PROFILE_LOW_V1, LEO2_FIELD_GF8,
          LEO2_CODEC_FORCE_SPECIALIZED_DECODE, 63 },
        { 19, 5, LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF16,
          LEO2_CODEC_FORCE_GENERIC_DECODE, 62 },
        { 5, 19, LEO2_PROFILE_LOW_V1, LEO2_FIELD_GF16,
          LEO2_CODEC_FORCE_SPECIALIZED_DECODE, 62 }
    };

    for (size_t case_i = 0;
         case_i < sizeof(cases) / sizeof(cases[0]); ++case_i)
    {
        const Case& item = cases[case_i];
        leo2_codec_options options;
        memset(&options, 0, sizeof(options));
        options.struct_size = sizeof(options);
        options.flags = item.flags;
        CodecOwner codec;
        require_result(leo2_codec_create(context, item.k, item.r,
            item.profile, item.field, &options, &codec.codec), LEO2_SUCCESS,
            "aligned-input scratch codec create");

        std::vector<uint8_t> original_present(item.k, 1);
        std::vector<uint8_t> recovery_present(item.r, 1);
        original_present[0] = 0;
        PlanOwner plan;
        require_result(leo2_decode_plan_create(codec.codec,
            &original_present[0], &recovery_present[0], &plan.plan),
            LEO2_SUCCESS, "aligned-input scratch plan create");

        size_t aligned_plan = 0;
        size_t ragged_plan = 0;
        size_t aligned_one_shot = 0;
        size_t ragged_one_shot = 0;
        require_result(leo2_decode_plan_scratch_size(
            plan.plan, 64, &aligned_plan), LEO2_SUCCESS,
            "aligned plan scratch query");
        require_result(leo2_decode_plan_scratch_size(
            plan.plan, item.ragged_bytes, &ragged_plan), LEO2_SUCCESS,
            "ragged plan scratch query");
        require_result(leo2_decode_scratch_size(
            codec.codec, 64, &aligned_one_shot), LEO2_SUCCESS,
            "aligned one-shot scratch query");
        require_result(leo2_decode_scratch_size(
            codec.codec, item.ragged_bytes, &ragged_one_shot), LEO2_SUCCESS,
            "ragged one-shot scratch query");

        const size_t staged_input_bytes =
            static_cast<size_t>(item.k) * 64;
        require(ragged_plan > aligned_plan &&
                ragged_plan - aligned_plan == staged_input_bytes,
            "aligned plan retained K compact input staging slots");
        require(ragged_one_shot > aligned_one_shot &&
                ragged_one_shot - aligned_one_shot == staged_input_bytes,
            "aligned one-shot retained K compact input staging slots");
        require(aligned_one_shot >= aligned_plan &&
                ragged_one_shot >= ragged_plan,
            "one-shot transform scratch does not cover the exact plan");
        const bool exact_high_output_retention =
            item.profile == LEO2_PROFILE_LEGACY_HIGH_V1 &&
            (item.flags & LEO2_CODEC_FORCE_GENERIC_DECODE) == 0;
        require(exact_high_output_retention
                ? aligned_one_shot > aligned_plan &&
                    ragged_one_shot > ragged_plan
                : aligned_one_shot == aligned_plan &&
                    ragged_one_shot == ragged_plan,
            "plan-specific transform scratch geometry is not deterministic");
        counts->scratch_checks += 4;

        const size_t byte_sizes[] = { 64, item.ragged_bytes };
        for (size_t size_i = 0;
             size_i < sizeof(byte_sizes) / sizeof(byte_sizes[0]); ++size_i)
        {
            const size_t bytes = byte_sizes[size_i];
            Shards source(item.k, Bytes(bytes, 0));
            fill_shards(source, static_cast<uint32_t>(
                0x51a9e000u + case_i * 17u + size_i));
            Shards recovery(item.r, Bytes(bytes, 0));
            std::vector<const void*> source_pointers = const_pointers(source);
            std::vector<void*> recovery_outputs = mutable_pointers(recovery);
            size_t encode_scratch_bytes = 0;
            require_result(leo2_encode_scratch_size(codec.codec, bytes,
                &encode_scratch_bytes), LEO2_SUCCESS,
                "input-staging fixture encode scratch query");
            AlignedBuffer encode_scratch(encode_scratch_bytes);
            require_result(leo2_encode(codec.codec, bytes,
                &source_pointers[0], &recovery_outputs[0],
                encode_scratch.data(), encode_scratch.size()), LEO2_SUCCESS,
                "input-staging fixture encode");

            const Shards source_before = source;
            const Shards recovery_before = recovery;
            std::vector<const void*> decode_original =
                const_pointers(source);
            std::vector<const void*> decode_recovery =
                const_pointers(recovery);
            decode_original[0] = NULL;
            Bytes restored(bytes, 0xcc);
            std::vector<void*> restored_original(item.k, NULL);
            restored_original[0] = &restored[0];
            const size_t execution_scratch_bytes =
                size_i == 0 ? aligned_plan : ragged_plan;
            AlignedBuffer execution_scratch(execution_scratch_bytes);
            require_result(leo2_decode_plan_execute(plan.plan, bytes,
                &decode_original[0], &decode_recovery[0],
                &restored_original[0], execution_scratch.data(),
                execution_scratch.size()), LEO2_SUCCESS,
                "input-staging transform decode");
            require(restored == source[0],
                "input-staging transform restored wrong bytes");
            require(source == source_before && recovery == recovery_before,
                "input-staging transform modified a caller input shard");
            ++counts->scratch_checks;
        }
    }
}

void test_tiled_decode_workspace_slopes(
    leo2_context* context,
    Counts* counts)
{
    struct Case
    {
        uint32_t k;
        uint32_t r;
        uint32_t missing;
        leo2_profile profile;
        leo2_field field;
        uint32_t flags;
    };
    const Case cases[] = {
        { 200, 9, 5, LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8,
          LEO2_CODEC_FORCE_SPECIALIZED_DECODE },
        { 9, 200, 5, LEO2_PROFILE_LOW_V1, LEO2_FIELD_GF8,
          LEO2_CODEC_FORCE_SPECIALIZED_DECODE },
        { 1000, 17, 7, LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF16,
          LEO2_CODEC_FORCE_SPECIALIZED_DECODE },
        { 17, 1000, 7, LEO2_PROFILE_LOW_V1, LEO2_FIELD_GF16,
          LEO2_CODEC_FORCE_SPECIALIZED_DECODE },
        { 128, 128, 128, LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8,
          LEO2_CODEC_FORCE_SPECIALIZED_DECODE },
        { 128, 128, 128, LEO2_PROFILE_LOW_V1, LEO2_FIELD_GF8,
          LEO2_CODEC_FORCE_SPECIALIZED_DECODE },
        { 1000, 17, 7, LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF16,
          LEO2_CODEC_FORCE_GENERIC_DECODE }
    };

    for (size_t case_i = 0;
         case_i < sizeof(cases) / sizeof(cases[0]); ++case_i)
    {
        const Case& item = cases[case_i];
        leo2_codec_options options;
        memset(&options, 0, sizeof(options));
        options.struct_size = sizeof(options);
        options.flags = item.flags;
        CodecOwner codec;
        require_result(leo2_codec_create(context, item.k, item.r,
            item.profile, item.field, &options, &codec.codec), LEO2_SUCCESS,
            "tiled-workspace codec create");

        std::vector<uint8_t> original_present(item.k, 1);
        std::vector<uint8_t> recovery_present(item.r, 1);
        for (uint32_t i = 0; i < item.missing; ++i)
            original_present[i] = 0;
        PlanOwner plan;
        require_result(leo2_decode_plan_create(codec.codec,
            &original_present[0], &recovery_present[0], &plan.plan),
            LEO2_SUCCESS, "tiled-workspace plan create");

        size_t plan_64 = 0;
        size_t plan_128 = 0;
        size_t one_shot_64 = 0;
        size_t one_shot_128 = 0;
        require_result(leo2_decode_plan_scratch_size(
            plan.plan, 64, &plan_64), LEO2_SUCCESS,
            "tiled-workspace 64-byte plan query");
        require_result(leo2_decode_plan_scratch_size(
            plan.plan, 128, &plan_128), LEO2_SUCCESS,
            "tiled-workspace 128-byte plan query");
        require_result(leo2_decode_scratch_size(
            codec.codec, 64, &one_shot_64), LEO2_SUCCESS,
            "tiled-workspace 64-byte one-shot query");
        require_result(leo2_decode_scratch_size(
            codec.codec, 128, &one_shot_128), LEO2_SUCCESS,
            "tiled-workspace 128-byte one-shot query");

        const size_t side = leo2_codec_padded_side(codec.codec);
        const size_t parent = leo2_codec_parent_count(codec.codec);
        const bool generic =
            (item.flags & LEO2_CODEC_FORCE_GENERIC_DECODE) != 0;
        const size_t tiled_plan_slots = item.profile == LEO2_PROFILE_LOW_V1
            ? side * 2
            : side * 2 + item.missing;
        const size_t tiled_one_shot_slots =
            item.profile == LEO2_PROFILE_LOW_V1
                ? side * 2
                : side * 2 + item.r;
        const size_t expected_plan_slots = generic
            ? parent
            : std::min(parent, tiled_plan_slots);
        const size_t expected_one_shot_slots = generic
            ? parent
            : std::min(parent, tiled_one_shot_slots);
        require(plan_128 > plan_64 &&
                plan_128 - plan_64 == expected_plan_slots * 64,
            "plan scratch does not have the declared side-sized slope");
        require(one_shot_128 > one_shot_64 &&
                one_shot_128 - one_shot_64 == expected_one_shot_slots * 64,
            "one-shot scratch does not have the declared worst-case slope");
        counts->scratch_checks += 2;
    }
}

void test_gf16_live_set_scratch_boundaries(
    leo2_context* context,
    Counts* counts)
{
#if SIZE_MAX > UINT32_MAX
    const leo2_backend backend = leo2_context_backend(context);
    if ((backend != LEO2_BACKEND_AVX2 && backend != LEO2_BACKEND_GFNI) ||
        (leo2_context_field_mask(context) & LEO2_FIELD_MASK_GF16) == 0)
        return;

    uint64_t original_l3_bytes = 0;
    uint64_t original_target_bytes = 0;
    uint64_t original_threshold_bytes = 0;
    require(leopard::backend::TestOnlyGetContextGF16CachePolicy(
            context, &original_l3_bytes, &original_target_bytes,
            &original_threshold_bytes),
        "GF16 live-set original cache policy");
    (void)original_target_bytes;
    (void)original_threshold_bytes;
    leopard::backend::TestOnlySetContextL3Bytes(
        context, UINT64_C(32) * 1024 * 1024);

    /*
        LOW_V1 K=64,R=193 has P=64 and therefore retains 2P=128 work
        rows.  Its GF16 live set reaches the 64-MiB tiling threshold at an
        exact 512-KiB shard.  Pin the immediately adjacent 64-byte sizes so
        making the threshold comparison overflow-safe cannot move the normal
        crossover or change balanced-pass sizing.
    */
    CodecOwner codec;
    require_result(leo2_codec_create(context, 64, 193,
        LEO2_PROFILE_LOW_V1, LEO2_FIELD_GF16, NULL, &codec.codec),
        LEO2_SUCCESS, "GF16 live-set boundary codec create");

    const size_t work_rows = 128;
    const size_t small_bytes = 64;
    const size_t threshold_bytes = 512U * 1024U;
    const size_t below_bytes = threshold_bytes - 64U;
    const size_t above_bytes = threshold_bytes + 64U;
    const size_t threshold_tile_bytes = 128U * 1024U;
    const size_t above_tile_count =
        1U + (above_bytes - 1U) / threshold_tile_bytes;
    const size_t above_tile_bytes =
        ((above_bytes / 64U + above_tile_count - 1U) /
            above_tile_count) * 64U;

    size_t encode_small = 0;
    size_t encode_below = 0;
    size_t encode_threshold = 0;
    size_t encode_above = 0;
    size_t decode_small = 0;
    size_t decode_below = 0;
    size_t decode_threshold = 0;
    size_t decode_above = 0;
    require_result(leo2_encode_scratch_size(
        codec.codec, small_bytes, &encode_small), LEO2_SUCCESS,
        "GF16 live-set small encode scratch query");
    require_result(leo2_encode_scratch_size(
        codec.codec, below_bytes, &encode_below), LEO2_SUCCESS,
        "GF16 live-set below-threshold encode scratch query");
    require_result(leo2_encode_scratch_size(
        codec.codec, threshold_bytes, &encode_threshold), LEO2_SUCCESS,
        "GF16 live-set threshold encode scratch query");
    require_result(leo2_encode_scratch_size(
        codec.codec, above_bytes, &encode_above), LEO2_SUCCESS,
        "GF16 live-set above-threshold encode scratch query");
    require_result(leo2_decode_scratch_size(
        codec.codec, small_bytes, &decode_small), LEO2_SUCCESS,
        "GF16 live-set small decode scratch query");
    require_result(leo2_decode_scratch_size(
        codec.codec, below_bytes, &decode_below), LEO2_SUCCESS,
        "GF16 live-set below-threshold decode scratch query");
    require_result(leo2_decode_scratch_size(
        codec.codec, threshold_bytes, &decode_threshold), LEO2_SUCCESS,
        "GF16 live-set threshold decode scratch query");
    require_result(leo2_decode_scratch_size(
        codec.codec, above_bytes, &decode_above), LEO2_SUCCESS,
        "GF16 live-set above-threshold decode scratch query");

    require(encode_below > encode_small &&
            encode_below - encode_small ==
                work_rows * (below_bytes - small_bytes),
        "GF16 encode live-set tiling moved below its threshold");
    require(encode_threshold > encode_small &&
            encode_threshold - encode_small ==
                work_rows * (threshold_tile_bytes - small_bytes),
        "GF16 encode live-set threshold tile changed");
    require(encode_above > encode_small &&
            encode_above - encode_small ==
                work_rows * (above_tile_bytes - small_bytes),
        "GF16 encode balanced tile changed above the threshold");
    require(decode_below > decode_small &&
            decode_below - decode_small ==
                work_rows * (below_bytes - small_bytes),
        "GF16 decode live-set tiling moved below its threshold");
    require(decode_threshold > decode_small &&
            decode_threshold - decode_small ==
                work_rows * (threshold_tile_bytes - small_bytes),
        "GF16 decode live-set threshold tile changed");
    require(decode_above > decode_small &&
            decode_above - decode_small ==
                work_rows * (above_tile_bytes - small_bytes),
        "GF16 decode balanced tile changed above the threshold");

    /*
        128 * 2^57 is exactly 2^64.  The former unchecked multiplication
        wrapped to zero, skipped tiling, and made the later checked scratch
        layout fail with INVALID_COUNTS.  No payload allocation is needed to
        prove that both public queries now retain bounded workspaces.
    */
    const uint64_t overflow_shard_bytes = UINT64_C(1) << 57;
    size_t encode_extreme = 0;
    size_t decode_extreme = 0;
    require_result(leo2_encode_scratch_size(
        codec.codec, overflow_shard_bytes, &encode_extreme), LEO2_SUCCESS,
        "GF16 overflow-edge encode scratch query");
    require_result(leo2_decode_scratch_size(
        codec.codec, overflow_shard_bytes, &decode_extreme), LEO2_SUCCESS,
        "GF16 overflow-edge decode scratch query");
    require(encode_extreme < 32U * 1024U * 1024U,
        "GF16 overflow-edge encode scratch was not bounded by tiling");
    require(decode_extreme < 32U * 1024U * 1024U,
        "GF16 overflow-edge decode scratch was not bounded by tiling");
    leopard::backend::TestOnlySetContextL3Bytes(
        context, original_l3_bytes);
    counts->scratch_checks += 10;
#else
    (void)context;
    (void)counts;
#endif
}

void test_ragged_decode_tail_staging_slopes(
    leo2_context* context,
    Counts* counts)
{
    struct Case
    {
        uint32_t k;
        uint32_t r;
        uint32_t missing;
        leo2_profile profile;
        leo2_field field;
        uint32_t flags;
        size_t small_bytes;
        size_t large_bytes;
    };
    const Case cases[] = {
        { 200, 9, 5, LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8,
          LEO2_CODEC_FORCE_SPECIALIZED_DECODE, 65, 129 },
        { 9, 200, 5, LEO2_PROFILE_LOW_V1, LEO2_FIELD_GF8,
          LEO2_CODEC_FORCE_SPECIALIZED_DECODE, 65, 129 },
        { 1000, 17, 7, LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF16,
          LEO2_CODEC_FORCE_SPECIALIZED_DECODE, 66, 130 },
        { 17, 1000, 7, LEO2_PROFILE_LOW_V1, LEO2_FIELD_GF16,
          LEO2_CODEC_FORCE_SPECIALIZED_DECODE, 66, 130 },
        { 200, 9, 5, LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8,
          LEO2_CODEC_FORCE_GENERIC_DECODE, 65, 129 }
    };

    for (size_t case_i = 0;
         case_i < sizeof(cases) / sizeof(cases[0]); ++case_i)
    {
        const Case& item = cases[case_i];
        leo2_codec_options options;
        memset(&options, 0, sizeof(options));
        options.struct_size = sizeof(options);
        options.flags = item.flags;
        CodecOwner codec;
        require_result(leo2_codec_create(context, item.k, item.r,
            item.profile, item.field, &options, &codec.codec), LEO2_SUCCESS,
            "ragged-tail codec create");

        std::vector<uint8_t> original_present(item.k, 1);
        std::vector<uint8_t> recovery_present(item.r, 1);
        for (uint32_t i = 0; i < item.missing; ++i)
            original_present[i] = 0;
        PlanOwner plan;
        require_result(leo2_decode_plan_create(codec.codec,
            &original_present[0], &recovery_present[0], &plan.plan),
            LEO2_SUCCESS, "ragged-tail plan create");

        size_t small_plan = 0;
        size_t large_plan = 0;
        size_t small_one_shot = 0;
        size_t large_one_shot = 0;
        require_result(leo2_decode_plan_scratch_size(
            plan.plan, item.small_bytes, &small_plan), LEO2_SUCCESS,
            "ragged-tail small plan query");
        require_result(leo2_decode_plan_scratch_size(
            plan.plan, item.large_bytes, &large_plan), LEO2_SUCCESS,
            "ragged-tail large plan query");
        require_result(leo2_decode_scratch_size(
            codec.codec, item.small_bytes, &small_one_shot), LEO2_SUCCESS,
            "ragged-tail small one-shot query");
        require_result(leo2_decode_scratch_size(
            codec.codec, item.large_bytes, &large_one_shot), LEO2_SUCCESS,
            "ragged-tail large one-shot query");

        const size_t side = leo2_codec_padded_side(codec.codec);
        const size_t parent = leo2_codec_parent_count(codec.codec);
        const bool generic =
            (item.flags & LEO2_CODEC_FORCE_GENERIC_DECODE) != 0;
        const size_t tiled_plan_slots = item.profile == LEO2_PROFILE_LOW_V1
            ? side * 2
            : side * 2 + item.missing;
        const size_t tiled_one_shot_slots =
            item.profile == LEO2_PROFILE_LOW_V1
                ? side * 2
                : side * 2 + item.r;
        const size_t plan_slots = generic
            ? parent
            : std::min(parent, tiled_plan_slots);
        const size_t one_shot_slots = generic
            ? parent
            : std::min(parent, tiled_one_shot_slots);
        require(large_plan > small_plan &&
                large_plan - small_plan == plan_slots * 64,
            "ragged plan scratch still scales K+R staging with shard bytes");
        require(large_one_shot > small_one_shot &&
                large_one_shot - small_one_shot == one_shot_slots * 64,
            "ragged one-shot scratch still scales K+R staging with shard bytes");
        counts->scratch_checks += 2;

        const size_t byte_sizes[] = { item.small_bytes, item.large_bytes };
        for (size_t size_i = 0;
             size_i < sizeof(byte_sizes) / sizeof(byte_sizes[0]); ++size_i)
        {
            const size_t bytes = byte_sizes[size_i];
            Shards source(item.k, Bytes(bytes, 0));
            fill_shards(source, static_cast<uint32_t>(
                0x72b41000u + case_i * 37u + size_i));
            Shards recovery(item.r, Bytes(bytes, 0));
            std::vector<const void*> source_pointers = const_pointers(source);
            std::vector<void*> recovery_outputs = mutable_pointers(recovery);
            size_t encode_scratch_bytes = 0;
            require_result(leo2_encode_scratch_size(
                codec.codec, bytes, &encode_scratch_bytes), LEO2_SUCCESS,
                "ragged-tail encode scratch query");
            AlignedBuffer encode_scratch(encode_scratch_bytes);
            require_result(leo2_encode(codec.codec, bytes,
                &source_pointers[0], &recovery_outputs[0],
                encode_scratch.data(), encode_scratch.size()), LEO2_SUCCESS,
                "ragged-tail fixture encode");

            std::vector<const void*> decode_original =
                const_pointers(source);
            std::vector<const void*> decode_recovery =
                const_pointers(recovery);
            Shards restored(item.missing, Bytes(bytes, 0xcc));
            std::vector<void*> restored_original(item.k, NULL);
            for (uint32_t i = 0; i < item.missing; ++i)
            {
                decode_original[i] = NULL;
                restored_original[i] = &restored[i][0];
            }
            const size_t execution_scratch_bytes =
                size_i == 0 ? small_plan : large_plan;
            AlignedBuffer execution_scratch(execution_scratch_bytes);
            require_result(leo2_decode_plan_execute(plan.plan, bytes,
                &decode_original[0], &decode_recovery[0],
                &restored_original[0], execution_scratch.data(),
                execution_scratch.size()), LEO2_SUCCESS,
                "ragged-tail split decode");
            for (uint32_t i = 0; i < item.missing; ++i)
                require(restored[i] == source[i],
                    "ragged-tail split decode restored wrong bytes");
            ++counts->scratch_checks;
        }
    }
}

void test_ragged_encode_tail_staging_slopes(
    leo2_context* context,
    Counts* counts)
{
    struct Case
    {
        uint32_t k;
        uint32_t r;
        leo2_profile profile;
        leo2_field field;
        size_t small_bytes;
        size_t large_bytes;
    };
    const Case cases[] = {
        { 200, 9, LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8, 65, 129 },
        { 9, 200, LEO2_PROFILE_LOW_V1, LEO2_FIELD_GF8, 65, 129 },
        { 1000, 17, LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF16, 66, 130 },
        { 17, 1000, LEO2_PROFILE_LOW_V1, LEO2_FIELD_GF16, 66, 130 }
    };

    for (size_t case_i = 0;
         case_i < sizeof(cases) / sizeof(cases[0]); ++case_i)
    {
        const Case& item = cases[case_i];
        CodecOwner codec;
        require_result(leo2_codec_create(context, item.k, item.r,
            item.profile, item.field, NULL, &codec.codec), LEO2_SUCCESS,
            "ragged-encode codec create");

        size_t aligned = 0;
        size_t small = 0;
        size_t large = 0;
        require_result(leo2_encode_scratch_size(
            codec.codec, 64, &aligned), LEO2_SUCCESS,
            "ragged-encode aligned scratch query");
        require_result(leo2_encode_scratch_size(
            codec.codec, item.small_bytes, &small), LEO2_SUCCESS,
            "ragged-encode small scratch query");
        require_result(leo2_encode_scratch_size(
            codec.codec, item.large_bytes, &large), LEO2_SUCCESS,
            "ragged-encode large scratch query");

        const size_t work_slots =
            static_cast<size_t>(leo2_codec_padded_side(codec.codec)) * 2;
        const size_t staging_slots = item.k +
            (item.profile == LEO2_PROFILE_LOW_V1 ? item.r : 0);
        require(small > aligned &&
                small - aligned == staging_slots * 64,
            "ragged encode did not use fixed one-tile staging");
        require(large > small &&
                large - small == work_slots * 64,
            "ragged encode staging still scales with full shard bytes");
        counts->scratch_checks += 2;
    }
}

struct BatchFixture
{
    BatchFixture(leo2_context* context, size_t bytes)
        : bytes(bytes)
        , original(3, Bytes(bytes, 0))
        , recovery(2, Bytes(bytes, 0))
        , codec(NULL)
        , plan(NULL)
        , encode_scratch_bytes(0)
        , decode_scratch_bytes(0)
    {
        fill_shards(original, 0x9e3779b9u);
        original_pointers = const_pointers(original);
        recovery_pointers = mutable_pointers(recovery);
        require_result(leo2_codec_create(context, 3, 2,
            LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8, NULL, &codec),
            LEO2_SUCCESS, "batch codec create");
        require_result(leo2_encode_scratch_size(codec, bytes,
            &encode_scratch_bytes), LEO2_SUCCESS, "batch encode scratch query");
        AlignedBuffer scratch(encode_scratch_bytes);
        require_result(leo2_encode(codec, bytes, &original_pointers[0],
            &recovery_pointers[0], scratch.data(), scratch.size()),
            LEO2_SUCCESS, "batch reference encode");

        const uint8_t original_present[3] = { 0, 1, 1 };
        const uint8_t recovery_present[2] = { 1, 0 };
        require_result(leo2_decode_plan_create(codec, original_present,
            recovery_present, &plan), LEO2_SUCCESS, "batch plan create");
        require_result(leo2_decode_plan_scratch_size(plan, bytes,
            &decode_scratch_bytes), LEO2_SUCCESS, "batch decode scratch query");
        require(encode_scratch_bytes > 1 && decode_scratch_bytes > 1,
            "batch scratch unexpectedly tiny");
    }

    ~BatchFixture()
    {
        leo2_decode_plan_destroy(plan);
        leo2_codec_destroy(codec);
    }

    const size_t bytes;
    Shards original;
    Shards recovery;
    std::vector<const void*> original_pointers;
    std::vector<void*> recovery_pointers;
    leo2_codec* codec;
    leo2_decode_plan* plan;
    size_t encode_scratch_bytes;
    size_t decode_scratch_bytes;

private:
    BatchFixture(const BatchFixture&);
    BatchFixture& operator=(const BatchFixture&);
};

void run_encode_batch_call(
    const BatchFixture& fixture,
    unsigned call_index,
    size_t item_count = 4)
{
    std::vector<Shards> output(item_count,
        Shards(2, Bytes(fixture.bytes, 0xa5)));
    std::vector<std::vector<void*> > output_pointers(item_count);
    std::vector<std::unique_ptr<AlignedBuffer> > scratch(item_count);
    std::vector<leo2_encode_batch_item> items(item_count);
    for (size_t item = 0; item < item_count; ++item)
    {
        output_pointers[item] = mutable_pointers(output[item]);
        scratch[item].reset(new AlignedBuffer(fixture.encode_scratch_bytes));
        items[item].shard_bytes = fixture.bytes;
        items[item].original = &fixture.original_pointers[0];
        items[item].recovery = &output_pointers[item][0];
        items[item].scratch = scratch[item]->data();
        items[item].scratch_bytes = scratch[item]->size();
    }
    require_result(leo2_encode_batch(fixture.codec, &items[0], items.size()),
        LEO2_SUCCESS, "concurrent encode batch " + std::to_string(call_index));
    for (size_t item = 0; item < item_count; ++item)
        require(output[item] == fixture.recovery,
            "concurrent encode batch parity mismatch");
}

void run_decode_batch_call(const BatchFixture& fixture, unsigned call_index)
{
    const size_t item_count = 4;
    const void* original[3] = {
        NULL, fixture.original_pointers[1], fixture.original_pointers[2]
    };
    const void* recovery[2] = { &fixture.recovery[0][0], NULL };
    std::vector<Bytes> restored(item_count, Bytes(fixture.bytes, 0xcc));
    std::vector<std::vector<void*> > output_pointers(item_count,
        std::vector<void*>(3, NULL));
    std::vector<std::unique_ptr<AlignedBuffer> > scratch(item_count);
    std::vector<leo2_decode_batch_item> items(item_count);
    for (size_t item = 0; item < item_count; ++item)
    {
        output_pointers[item][0] = &restored[item][0];
        scratch[item].reset(new AlignedBuffer(fixture.decode_scratch_bytes));
        items[item].shard_bytes = fixture.bytes;
        items[item].original = original;
        items[item].recovery = recovery;
        items[item].restored_original = &output_pointers[item][0];
        items[item].scratch = scratch[item]->data();
        items[item].scratch_bytes = scratch[item]->size();
    }
    require_result(leo2_decode_plan_execute_batch(fixture.plan, &items[0],
        items.size()), LEO2_SUCCESS,
        "concurrent decode batch " + std::to_string(call_index));
    for (size_t item = 0; item < item_count; ++item)
        require(restored[item] == fixture.original[0],
            "concurrent decode batch restored wrong bytes");
}

void test_concurrent_shared_context_batches(
    leo2_context* context,
    Counts* counts)
{
    const BatchFixture fixture(context, 33);
    require(leo2_test_context_worker_count(context) == 0,
        "context eagerly started workers before its first parallel batch");
    require_result(leo2_encode_batch(fixture.codec, NULL, 0),
        LEO2_SUCCESS, "empty batch before lazy start");
    run_encode_batch_call(fixture, 0, 1);
    require(leo2_test_context_worker_count(context) == 0,
        "single-item batch unnecessarily started worker threads");
    counts->scheduler_checks += 3;

    const unsigned caller_count = 8;
    const unsigned repetitions = 4;
    std::atomic<unsigned> ready(0);
    std::atomic<bool> start(false);
    std::vector<std::string> errors(caller_count);
    std::vector<std::thread> callers;
    for (unsigned caller = 0; caller < caller_count; ++caller)
    {
        callers.push_back(std::thread([&, caller]() {
            ready.fetch_add(1, std::memory_order_release);
            while (!start.load(std::memory_order_acquire))
                std::this_thread::yield();
            try
            {
                for (unsigned repetition = 0; repetition < repetitions;
                     ++repetition)
                {
                    const unsigned index = caller * repetitions + repetition;
                    if ((caller & 1u) == 0)
                        run_encode_batch_call(fixture, index);
                    else
                        run_decode_batch_call(fixture, index);
                }
            }
            catch (const std::exception& error)
            {
                errors[caller] = error.what();
            }
        }));
    }
    while (ready.load(std::memory_order_acquire) != caller_count)
        std::this_thread::yield();
    start.store(true, std::memory_order_release);
    for (size_t i = 0; i < callers.size(); ++i)
        callers[i].join();
    for (unsigned caller = 0; caller < caller_count; ++caller)
        require(errors[caller].empty(), errors[caller]);
    require(leo2_test_context_worker_count(context) == 3,
        "concurrent first use did not start exactly one persistent pool");
    ++counts->scheduler_checks;
    counts->concurrent_batches +=
        static_cast<uint64_t>(caller_count) * repetitions;
}

void test_lazy_thread_start_failure(Counts* counts)
{
    leo2_context_options options;
    memset(&options, 0, sizeof(options));
    options.struct_size = sizeof(options);
    options.backend = LEO2_BACKEND_AUTO;
    options.thread_count = 4;
    ContextOwner context;
    require_result(leo2_context_create(&options, &context.context),
        LEO2_SUCCESS, "lazy-failure context create");
    const BatchFixture fixture(context.context, 65);

    const size_t item_count = 2;
    std::vector<Shards> output(item_count,
        Shards(2, Bytes(fixture.bytes, 0xa5)));
    std::vector<std::vector<void*> > output_pointers(item_count);
    std::vector<std::unique_ptr<AlignedBuffer> > scratch(item_count);
    leo2_encode_batch_item items[item_count];
    for (size_t item = 0; item < item_count; ++item)
    {
        output_pointers[item] = mutable_pointers(output[item]);
        scratch[item].reset(new AlignedBuffer(fixture.encode_scratch_bytes));
        items[item].shard_bytes = fixture.bytes;
        items[item].original = &fixture.original_pointers[0];
        items[item].recovery = &output_pointers[item][0];
        items[item].scratch = scratch[item]->data();
        items[item].scratch_bytes = scratch[item]->size();
    }

    leo2_test_set_thread_start_fault(1);
    static const unsigned caller_count = 8;
    std::atomic<unsigned> ready(0);
    std::atomic<bool> start(false);
    std::vector<leo2_result> results(caller_count, LEO2_SUCCESS);
    std::vector<std::thread> callers;
    for (unsigned caller = 0; caller < caller_count; ++caller)
    {
        callers.push_back(std::thread([&, caller]() {
            ready.fetch_add(1, std::memory_order_release);
            while (!start.load(std::memory_order_acquire))
                std::this_thread::yield();
            results[caller] = leo2_encode_batch(
                fixture.codec, items, item_count);
        }));
    }
    while (ready.load(std::memory_order_acquire) != caller_count)
        std::this_thread::yield();
    start.store(true, std::memory_order_release);
    for (size_t caller = 0; caller < callers.size(); ++caller)
        callers[caller].join();
    for (unsigned caller = 0; caller < caller_count; ++caller)
        require_result(results[caller], LEO2_OUT_OF_MEMORY,
            "concurrent injected lazy thread-start failure");
    require(leo2_test_thread_start_fault_consumptions() == 1,
        "lazy thread-start fault was not consumed exactly once");
    require(leo2_test_context_worker_count(context.context) == 0,
        "failed lazy start retained partial worker threads");
    require_result(leo2_encode_batch(fixture.codec, items, item_count),
        LEO2_OUT_OF_MEMORY, "cached lazy thread-start failure");
    require(leo2_test_thread_start_fault_consumptions() == 1,
        "cached lazy failure retried thread creation");
    leo2_test_set_thread_start_fault(0);
    counts->scheduler_checks += 5;
}

void test_incremental_lazy_thread_growth(Counts* counts)
{
    leo2_context_options options;
    memset(&options, 0, sizeof(options));
    options.struct_size = sizeof(options);
    options.backend = LEO2_BACKEND_AUTO;
    options.thread_count = 8;
    ContextOwner context;
    require_result(leo2_context_create(&options, &context.context),
        LEO2_SUCCESS, "lazy-growth context create");
    const BatchFixture fixture(context.context, 129);

    run_encode_batch_call(fixture, 0, 2);
    require(leo2_test_context_worker_count(context.context) == 1,
        "two-item batch started unused workers");
    run_encode_batch_call(fixture, 1, 4);
    require(leo2_test_context_worker_count(context.context) == 3,
        "larger batch did not grow the persistent pool exactly");
    run_encode_batch_call(fixture, 2, 2);
    require(leo2_test_context_worker_count(context.context) == 3,
        "smaller batch discarded persistent workers");
    counts->scheduler_checks += 3;
}

void test_deterministic_batch_failures(leo2_context* context, Counts* counts)
{
    const BatchFixture fixture(context, 17);
    const size_t repetitions = 64;

#if SIZE_MAX > UINT32_MAX
    require_result(leo2_encode_batch(fixture.codec,
        reinterpret_cast<const leo2_encode_batch_item*>(
            static_cast<uintptr_t>(1)),
        static_cast<size_t>(UINT32_MAX) + 1u), LEO2_INVALID_ARGUMENT,
        "oversized encode batch");
    require_result(leo2_decode_plan_execute_batch(fixture.plan,
        reinterpret_cast<const leo2_decode_batch_item*>(
            static_cast<uintptr_t>(1)),
        static_cast<size_t>(UINT32_MAX) + 1u), LEO2_INVALID_ARGUMENT,
        "oversized decode batch");
    counts->batch_failure_checks += 2;
#endif

    const uintptr_t encode_item_address_end =
        std::numeric_limits<uintptr_t>::max() -
        sizeof(leo2_encode_batch_item) + 1;
    require_result(leo2_encode_batch(fixture.codec,
        reinterpret_cast<const leo2_encode_batch_item*>(
            encode_item_address_end), 1), LEO2_INVALID_ARGUMENT,
        "overflowing encode batch-item span");
    const uintptr_t decode_item_address_end =
        std::numeric_limits<uintptr_t>::max() -
        sizeof(leo2_decode_batch_item) + 1;
    require_result(leo2_decode_plan_execute_batch(fixture.plan,
        reinterpret_cast<const leo2_decode_batch_item*>(
            decode_item_address_end), 1), LEO2_INVALID_ARGUMENT,
        "overflowing decode batch-item span");
    counts->batch_failure_checks += 2;

    Shards encode_output(2, Bytes(fixture.bytes, 0));
    std::vector<void*> encode_output_pointers = mutable_pointers(encode_output);
    AlignedBuffer encode_short(fixture.encode_scratch_bytes);
    AlignedBuffer encode_unaligned(fixture.encode_scratch_bytes + 1);
    AlignedBuffer encode_valid(fixture.encode_scratch_bytes);
    leo2_encode_batch_item encode_items[3];
    memset(encode_items, 0, sizeof(encode_items));
    for (size_t i = 0; i < 3; ++i)
    {
        encode_items[i].shard_bytes = fixture.bytes;
        encode_items[i].original = &fixture.original_pointers[0];
        encode_items[i].recovery = &encode_output_pointers[0];
    }
    encode_items[0].scratch = encode_short.data();
    encode_items[0].scratch_bytes = fixture.encode_scratch_bytes - 1;
    encode_items[1].scratch =
        static_cast<uint8_t*>(encode_unaligned.data()) + 1;
    encode_items[1].scratch_bytes = fixture.encode_scratch_bytes;
    encode_items[2].scratch = encode_valid.data();
    encode_items[2].scratch_bytes = fixture.encode_scratch_bytes;
    for (size_t repeat = 0; repeat < repetitions; ++repeat)
    {
        require_result(leo2_encode_batch(fixture.codec, encode_items, 3),
            LEO2_SCRATCH_TOO_SMALL,
            "lowest-index encode batch failure");
        ++counts->batch_failure_checks;
    }

    leo2_encode_batch_item* encode_item_in_scratch =
        static_cast<leo2_encode_batch_item*>(encode_valid.data());
    encode_item_in_scratch->shard_bytes = fixture.bytes;
    encode_item_in_scratch->original = &fixture.original_pointers[0];
    encode_item_in_scratch->recovery = &encode_output_pointers[0];
    encode_item_in_scratch->scratch = encode_valid.data();
    encode_item_in_scratch->scratch_bytes = fixture.encode_scratch_bytes;
    require_result(leo2_encode_batch(
        fixture.codec, encode_item_in_scratch, 1), LEO2_OVERLAP,
        "encode batch-item/scratch overlap");
    leo2_encode_batch_item encode_item_output_overlap;
    memset(&encode_item_output_overlap, 0, sizeof(encode_item_output_overlap));
    void* encode_item_self_output[2] = {
        &encode_item_output_overlap, NULL
    };
    encode_item_output_overlap.shard_bytes = fixture.bytes;
    encode_item_output_overlap.original = &fixture.original_pointers[0];
    encode_item_output_overlap.recovery = encode_item_self_output;
    encode_item_output_overlap.scratch = encode_valid.data();
    encode_item_output_overlap.scratch_bytes =
        fixture.encode_scratch_bytes;
    require_result(leo2_encode_batch(
        fixture.codec, &encode_item_output_overlap, 1), LEO2_OVERLAP,
        "encode batch-item/output overlap");
    counts->batch_failure_checks += 2;

    const void* decode_original[3] = {
        NULL, fixture.original_pointers[1], fixture.original_pointers[2]
    };
    const void* decode_recovery[2] = { &fixture.recovery[0][0], NULL };
    Bytes restored(fixture.bytes, 0);
    void* restored_pointers[3] = { &restored[0], NULL, NULL };
    AlignedBuffer decode_unaligned(fixture.decode_scratch_bytes + 1);
    AlignedBuffer decode_short(fixture.decode_scratch_bytes);
    AlignedBuffer decode_valid(fixture.decode_scratch_bytes);
    leo2_decode_batch_item decode_items[3];
    memset(decode_items, 0, sizeof(decode_items));
    for (size_t i = 0; i < 3; ++i)
    {
        decode_items[i].shard_bytes = fixture.bytes;
        decode_items[i].original = decode_original;
        decode_items[i].recovery = decode_recovery;
        decode_items[i].restored_original = restored_pointers;
    }
    decode_items[0].scratch =
        static_cast<uint8_t*>(decode_unaligned.data()) + 1;
    decode_items[0].scratch_bytes = fixture.decode_scratch_bytes;
    decode_items[1].scratch = decode_short.data();
    decode_items[1].scratch_bytes = fixture.decode_scratch_bytes - 1;
    decode_items[2].scratch = decode_valid.data();
    decode_items[2].scratch_bytes = fixture.decode_scratch_bytes;
    for (size_t repeat = 0; repeat < repetitions; ++repeat)
    {
        require_result(leo2_decode_plan_execute_batch(
            fixture.plan, decode_items, 3), LEO2_BAD_ALIGNMENT,
            "lowest-index decode batch failure");
        ++counts->batch_failure_checks;
    }

    leo2_decode_batch_item* decode_item_in_scratch =
        static_cast<leo2_decode_batch_item*>(decode_valid.data());
    decode_item_in_scratch->shard_bytes = fixture.bytes;
    decode_item_in_scratch->original = decode_original;
    decode_item_in_scratch->recovery = decode_recovery;
    decode_item_in_scratch->restored_original = restored_pointers;
    decode_item_in_scratch->scratch = decode_valid.data();
    decode_item_in_scratch->scratch_bytes = fixture.decode_scratch_bytes;
    require_result(leo2_decode_plan_execute_batch(
        fixture.plan, decode_item_in_scratch, 1), LEO2_OVERLAP,
        "decode batch-item/scratch overlap");
    leo2_decode_batch_item decode_item_output_overlap;
    memset(&decode_item_output_overlap, 0, sizeof(decode_item_output_overlap));
    void* decode_item_self_output[3] = {
        &decode_item_output_overlap, NULL, NULL
    };
    decode_item_output_overlap.shard_bytes = fixture.bytes;
    decode_item_output_overlap.original = decode_original;
    decode_item_output_overlap.recovery = decode_recovery;
    decode_item_output_overlap.restored_original =
        decode_item_self_output;
    decode_item_output_overlap.scratch = decode_valid.data();
    decode_item_output_overlap.scratch_bytes =
        fixture.decode_scratch_bytes;
    require_result(leo2_decode_plan_execute_batch(
        fixture.plan, &decode_item_output_overlap, 1), LEO2_OVERLAP,
        "decode batch-item/output overlap");
    counts->batch_failure_checks += 2;

    Shards exact_batch_output(2, Bytes(fixture.bytes, 0xa5));
    std::vector<void*> exact_batch_output_pointers =
        mutable_pointers(exact_batch_output);
    leo2_encode_batch_item valid_encode_item;
    valid_encode_item.shard_bytes = fixture.bytes;
    valid_encode_item.original = &fixture.original_pointers[0];
    valid_encode_item.recovery = &exact_batch_output_pointers[0];
    valid_encode_item.scratch = encode_valid.data();
    valid_encode_item.scratch_bytes = fixture.encode_scratch_bytes;
    require_result(leo2_encode_batch(
        fixture.codec, &valid_encode_item, 1), LEO2_SUCCESS,
        "valid encode batch after metadata rejections");
    require(exact_batch_output == fixture.recovery,
        "valid encode batch parity changed after metadata rejections");

    Bytes exact_batch_restored(fixture.bytes, 0xcc);
    void* exact_batch_restored_pointers[3] = {
        &exact_batch_restored[0], NULL, NULL
    };
    leo2_decode_batch_item valid_decode_item;
    valid_decode_item.shard_bytes = fixture.bytes;
    valid_decode_item.original = decode_original;
    valid_decode_item.recovery = decode_recovery;
    valid_decode_item.restored_original = exact_batch_restored_pointers;
    valid_decode_item.scratch = decode_valid.data();
    valid_decode_item.scratch_bytes = fixture.decode_scratch_bytes;
    require_result(leo2_decode_plan_execute_batch(
        fixture.plan, &valid_decode_item, 1), LEO2_SUCCESS,
        "valid decode batch after metadata rejections");
    require(exact_batch_restored == fixture.original[0],
        "valid decode batch changed after metadata rejections");
}

void require_legacy_result(
    LeopardResult actual,
    LeopardResult expected,
    const std::string& operation)
{
    if (actual == expected)
        return;
    throw std::runtime_error(operation + ": got " + leo_result_string(actual) +
        ", expected " + leo_result_string(expected));
}

void test_legacy_negative_contract(Counts* counts)
{
    require(leopard::SIMDSafeAllocate(SIZE_MAX) == NULL,
        "legacy aligned allocator accepted maximum overflowing size");
    require(leopard::SIMDSafeAllocate(
                SIZE_MAX - leopard::kAlignmentBytes + 1) == NULL,
        "legacy aligned allocator accepted first overflowing size");

    const size_t aligned_probe_bytes = leopard::kAlignmentBytes + 1;
    uint8_t* aligned_probe = leopard::SIMDSafeAllocate(aligned_probe_bytes);
    require(aligned_probe != NULL,
        "legacy aligned allocator rejected a normal size");
    require(reinterpret_cast<uintptr_t>(aligned_probe) %
                leopard::kAlignmentBytes == 0,
        "legacy aligned allocator returned a misaligned pointer");
    for (size_t i = 0; i < aligned_probe_bytes; ++i)
        require(aligned_probe[i] == 0,
            "legacy aligned allocator did not zero-fill its payload");
    aligned_probe[aligned_probe_bytes - 1] = 0x5a;
    leopard::SIMDSafeFree(aligned_probe);

    const uint64_t simulated_32bit_limit = UINT32_MAX;
    const uint64_t largest_32bit_aligned =
        simulated_32bit_limit & ~UINT64_C(63);
    require(leopard::LegacyBufferBytesValidForAddressLimit(
                largest_32bit_aligned, simulated_32bit_limit),
        "legacy simulated 32-bit aligned size rejected");
    require(!leopard::LegacyBufferBytesValidForAddressLimit(
                simulated_32bit_limit + 1, simulated_32bit_limit),
        "legacy simulated 32-bit overflow size accepted");
    require(!leopard::LegacyBufferBytesValidForAddressLimit(
                0, simulated_32bit_limit) &&
            !leopard::LegacyBufferBytesValidForAddressLimit(
                65, simulated_32bit_limit),
        "legacy size predicate accepted invalid granularity");

#if SIZE_MAX < UINT64_MAX
    const uint64_t unaddressable_bytes =
        static_cast<uint64_t>(SIZE_MAX) + 1;
    require_legacy_result(leo_encode(
        unaddressable_bytes, 1, 1, 1, NULL, NULL),
        Leopard_InvalidSize, "legacy 32-bit encode size-width rejection");
    require_legacy_result(leo_decode(
        unaddressable_bytes, 1, 1, 1, NULL, NULL, NULL),
        Leopard_InvalidSize, "legacy 32-bit decode size-width rejection");
#endif

    require(LEO_VERSION == 2, "unexpected legacy API version");
    require(leo_init() == Leopard_Success, "legacy reinitialization failed");
    ++counts->legacy_checks;

    uint8_t shard[64] = { 0 };
    const void* original[3] = { shard, shard, shard };
    void* encode_work[4] = { shard, shard, shard, shard };
    require(leo_encode_work_count(3, 2) == 4,
        "legacy encode work-count changed");
    require(leo_encode_work_count(1, 1) == 1 &&
            leo_encode_work_count(65535, 1) == 1 &&
            leo_encode_work_count(32768, 32768) == 65536,
        "legacy encode work-count rejected a valid boundary");
    require(leo_encode_work_count(0, 1) == 0 &&
            leo_encode_work_count(2, 3) == 0 &&
            leo_encode_work_count(65536, 1) == 0 &&
            leo_encode_work_count(32769, 32767) == 0 &&
            leo_encode_work_count(std::numeric_limits<unsigned>::max(), 2) == 0,
        "legacy encode work-count accepted invalid counts");
    require_legacy_result(leo_encode(17, 3, 2, 4, original, encode_work),
        Leopard_InvalidSize, "legacy encode 64-byte restriction");
    require_legacy_result(leo_encode(64, 3, 4, 0, NULL, NULL),
        Leopard_InvalidCounts, "legacy encode R > K restriction");
    require_legacy_result(leo_encode(64, 3, 2, 4, NULL, encode_work),
        Leopard_InvalidInput, "legacy encode null input");
    require_legacy_result(leo_encode(64, 3, 2, 3, original, encode_work),
        Leopard_InvalidCounts, "legacy encode wrong work count");
    const uintptr_t overflowing_pointer_array_address =
        UINTPTR_MAX & ~(static_cast<uintptr_t>(alignof(void*)) - 1);
    const void* const* overflowing_const_pointer_array =
        reinterpret_cast<const void* const*>(
            overflowing_pointer_array_address);
    void** overflowing_mutable_pointer_array = reinterpret_cast<void**>(
        overflowing_pointer_array_address);
    require_legacy_result(leo_encode(64, 3, 2, 4,
        overflowing_const_pointer_array, encode_work),
        Leopard_InvalidInput,
        "legacy encode overflowing original pointer-array span");
    require_legacy_result(leo_encode(64, 3, 2, 4, original,
        overflowing_mutable_pointer_array), Leopard_InvalidInput,
        "legacy encode overflowing work pointer-array span");
    require_legacy_result(leo_encode(64, 65536, 1, 0, NULL, NULL),
        Leopard_TooMuchData, "legacy encode transmitted-count limit");
    require_legacy_result(leo_encode(64, 32769, 32767, 0, NULL, NULL),
        Leopard_TooMuchData, "legacy encode parent-count limit");
    require_legacy_result(leo_encode(64,
        std::numeric_limits<unsigned>::max(), 2, 0, NULL, NULL),
        Leopard_TooMuchData, "legacy encode overflow counts");
    counts->legacy_checks += 12;

    // Read-only input shards may alias.  Keep all work shards distinct from
    // both the inputs and one another; invoking an unsupported work/input or
    // work/work alias would itself be undefined behavior and is not a valid
    // negative API test.
    uint8_t duplicate_source[64];
    uint8_t distinct_source[8][64];
    uint8_t alias_encode_storage[16][64];
    uint8_t distinct_encode_storage[16][64];
    for (size_t i = 0; i < sizeof(duplicate_source); ++i)
        duplicate_source[i] = static_cast<uint8_t>(i * 29u + 7u);
    for (unsigned i = 0; i < 8; ++i)
        memcpy(distinct_source[i], duplicate_source, sizeof(duplicate_source));
    const void* alias_original[8];
    const void* distinct_original[8];
    void* alias_encode_work[16];
    void* distinct_encode_work[16];
    for (unsigned i = 0; i < 8; ++i)
    {
        alias_original[i] = duplicate_source;
        distinct_original[i] = distinct_source[i];
    }
    for (unsigned i = 0; i < 16; ++i)
    {
        alias_encode_work[i] = alias_encode_storage[i];
        distinct_encode_work[i] = distinct_encode_storage[i];
    }
    require_legacy_result(leo_encode(64, 8, 8, 16, alias_original,
        alias_encode_work), Leopard_Success,
        "legacy encode read-only input alias");
    require_legacy_result(leo_encode(64, 8, 8, 16, distinct_original,
        distinct_encode_work), Leopard_Success,
        "legacy encode distinct-input control");
    for (unsigned i = 0; i < 8; ++i)
        require(memcmp(alias_encode_storage[i],
                    distinct_encode_storage[i], 64) == 0,
            "legacy read-only input alias changed parity");
    counts->legacy_checks += 3;

    require(leo_decode_work_count(3, 2) == 8,
        "legacy decode work-count changed");
    require(leo_decode_work_count(1, 1) == 1 &&
            leo_decode_work_count(65535, 1) == 65535 &&
            leo_decode_work_count(32768, 32768) == 65536,
        "legacy decode work-count rejected a valid boundary");
    require(leo_decode_work_count(0, 1) == 0 &&
            leo_decode_work_count(2, 3) == 0 &&
            leo_decode_work_count(65536, 1) == 0 &&
            leo_decode_work_count(32769, 32767) == 0 &&
            leo_decode_work_count(std::numeric_limits<unsigned>::max(), 2) == 0,
        "legacy decode work-count accepted invalid counts");
    const void* recovery[2] = { shard, NULL };
    void* decode_work[8] = {
        shard, shard, shard, shard, shard, shard, shard, shard
    };
    require_legacy_result(leo_decode(17, 3, 2, 8, original, recovery,
        decode_work), Leopard_InvalidSize,
        "legacy decode 64-byte restriction");
    require_legacy_result(leo_decode(64, 3, 4, 0, NULL, NULL, NULL),
        Leopard_InvalidCounts, "legacy decode R > K restriction");
    require_legacy_result(leo_decode(64, 3, 2, 8, NULL, recovery,
        decode_work), Leopard_InvalidInput, "legacy decode null input");
    require_legacy_result(leo_decode(64, 3, 2, 8,
        overflowing_const_pointer_array, recovery, decode_work),
        Leopard_InvalidInput,
        "legacy decode overflowing original pointer-array span");
    require_legacy_result(leo_decode(64, 3, 2, 8, original,
        overflowing_const_pointer_array, decode_work),
        Leopard_InvalidInput,
        "legacy decode overflowing recovery pointer-array span");
    require_legacy_result(leo_decode(64, 3, 2, 8, original, recovery,
        overflowing_mutable_pointer_array), Leopard_InvalidInput,
        "legacy decode overflowing work pointer-array span");
    const void* incomplete_original[3] = { NULL, NULL, shard };
    require_legacy_result(leo_decode(64, 3, 2, 8, incomplete_original,
        recovery, decode_work), Leopard_NeedMoreData,
        "legacy decode insufficient recovery");
    require_legacy_result(leo_decode(64, 65536, 1, 0, NULL, NULL, NULL),
        Leopard_TooMuchData, "legacy decode transmitted-count limit");
    require_legacy_result(leo_decode(64, 32769, 32767, 0, NULL, NULL, NULL),
        Leopard_TooMuchData, "legacy decode parent-count limit");
    require_legacy_result(leo_decode(64,
        std::numeric_limits<unsigned>::max(), 2, 0, NULL, NULL, NULL),
        Leopard_TooMuchData, "legacy decode overflow counts");

    const unsigned missing_alias_original = 3;
    const void* alias_decode_original[8];
    const void* alias_decode_recovery[8];
    uint8_t alias_decode_storage[16][64];
    void* alias_decode_work[16];
    for (unsigned i = 0; i < 8; ++i)
    {
        alias_decode_original[i] = i == missing_alias_original
            ? NULL : duplicate_source;
        alias_decode_recovery[i] = alias_encode_storage[i];
    }
    for (unsigned i = 0; i < 16; ++i)
        alias_decode_work[i] = alias_decode_storage[i];
    require_legacy_result(leo_decode(64, 8, 8, 16,
        alias_decode_original, alias_decode_recovery, alias_decode_work),
        Leopard_Success, "legacy decode read-only input alias");
    require(memcmp(alias_decode_storage[missing_alias_original],
                duplicate_source, sizeof(duplicate_source)) == 0,
        "legacy read-only input alias changed recovered data");
    counts->legacy_checks += 2;

    uint8_t single_source[64];
    uint8_t single_restored[64];
    for (size_t i = 0; i < sizeof(single_source); ++i)
        single_source[i] = static_cast<uint8_t>(i * 17u + 3u);
    memset(single_restored, 0xa5, sizeof(single_restored));
    const void* single_original[1] = { single_source };
    const void* single_recovery[1] = { NULL };
    void* single_work[1] = { single_restored };
    require_legacy_result(leo_decode(64, 1, 1, 1, single_original,
        single_recovery, single_work), Leopard_Success,
        "legacy one-original no-loss decode");
    require(memcmp(single_source, single_restored, sizeof(single_source)) == 0,
        "legacy one-original no-loss decode changed data");

    memset(single_restored, 0xa5, sizeof(single_restored));
    const void* missing_single_original[1] = { NULL };
    const void* received_single_recovery[1] = { single_source };
    // A missing original has no input range, so its reserved storage may be
    // supplied as one disjoint work shard and populated directly.
    require_legacy_result(leo_decode(64, 1, 1, 1,
        missing_single_original, received_single_recovery, single_work),
        Leopard_Success, "legacy one-original recovery decode");
    require(memcmp(single_source, single_restored, sizeof(single_source)) == 0,
        "legacy one-original recovery decode changed data");
    require_legacy_result(leo_decode(64, 1, 1, 1,
        missing_single_original, single_recovery, single_work),
        Leopard_NeedMoreData, "legacy one-original insufficient recovery");
    require_legacy_result(leo_decode(64, 1, 1, 0, single_original,
        single_recovery, single_work), Leopard_InvalidCounts,
        "legacy one-original wrong work count");
    require_legacy_result(leo_encode(64, 1, 1, 0, single_original,
        single_work), Leopard_InvalidCounts,
        "legacy one-original encode wrong work count");

    const void* one_original[1] = { shard };
    void* one_work[1] = { shard };
    require_legacy_result(leo_encode(64, 65535, 32768, 65536,
        one_original, one_work), Leopard_TooMuchData,
        "legacy encode field-order limit");
    counts->legacy_checks += 24;
#if SIZE_MAX < UINT64_MAX
    counts->legacy_checks += 2;
#endif
}

void test_one_shot_decode_overlap_preserves_caller_buffers(
    leo2_context* context,
    Counts* counts)
{
    struct OverlapCase
    {
        const char* name;
        uint32_t k;
        uint32_t r;
        uint32_t losses;
        uint64_t bytes;
        leo2_profile profile;
        leo2_field field;
    };
    const OverlapCase cases[] = {
        { "direct_repair_k8r4_l4", 8, 4, 4, 64,
          LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8 },
        { "raw_translated_low_k32r32", 32, 32, 16, 64,
          LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8 },
        { "raw_native_high_transform_k100r32", 100, 32, 10, 64,
          LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8 },
        { "raw_native_high_decode_k10r6", 10, 6, 5, 64,
          LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF8 },
        { "general_gf16_k200r100", 200, 100, 10, 64,
          LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF16 },
    };
    const uint32_t field_mask = leo2_context_field_mask(context);
    for (size_t case_i = 0; case_i < sizeof(cases) / sizeof(cases[0]);
         ++case_i)
    {
        const OverlapCase& item = cases[case_i];
        const uint32_t required_mask = item.field == LEO2_FIELD_GF8
            ? LEO2_FIELD_MASK_GF8 : LEO2_FIELD_MASK_GF16;
        if ((field_mask & required_mask) == 0)
            continue;

        CodecOwner codec;
        require_result(leo2_codec_create(context, item.k, item.r,
            item.profile, item.field, NULL, &codec.codec),
            LEO2_SUCCESS, "one-shot overlap codec create");
        size_t scratch_bytes = 0;
        require_result(leo2_decode_scratch_size(codec.codec, item.bytes,
            &scratch_bytes), LEO2_SUCCESS, "one-shot overlap scratch query");
        const size_t alloc_bytes = scratch_bytes < 4096 ? 4096 : scratch_bytes;
        AlignedBuffer scratch(alloc_bytes);

        std::vector<uint8_t> original_storage(
            static_cast<size_t>(item.k) * static_cast<size_t>(item.bytes),
            0x11u);
        std::vector<uint8_t> recovery_storage(
            static_cast<size_t>(item.r) * static_cast<size_t>(item.bytes),
            0x22u);
        std::vector<uint8_t> restored_storage(
            static_cast<size_t>(item.k) * static_cast<size_t>(item.bytes),
            0x33u);

        std::vector<uint8_t> original_present(item.k, 1u);
        std::vector<uint8_t> recovery_present(item.r, 1u);
        for (uint32_t i = 1; i < 1 + item.losses; ++i)
            original_present[i] = 0u;

        // Exercise aliasing scratch against a later recovery shard, a later
        // surviving original shard, and a later missing output shard.
        for (unsigned target = 0; target < 3; ++target)
        {
            std::vector<const void*> original(item.k, NULL);
            std::vector<const void*> recovery(item.r, NULL);
            std::vector<void*> restored(item.k, NULL);
            for (uint32_t i = 0; i < item.k; ++i)
            {
                if (original_present[i])
                    original[i] = &original_storage[
                        static_cast<size_t>(i) * static_cast<size_t>(item.bytes)];
                else
                    restored[i] = &restored_storage[
                        static_cast<size_t>(i) * static_cast<size_t>(item.bytes)];
            }
            for (uint32_t i = 0; i < item.r; ++i)
                recovery[i] = &recovery_storage[
                    static_cast<size_t>(i) * static_cast<size_t>(item.bytes)];

            memset(scratch.data(), 0xa5, alloc_bytes);
            if (target == 0)
                recovery[0] = scratch.data();
            else if (target == 1)
                original[item.k - 1] = scratch.data();
            else
                restored[item.losses] = scratch.data();

            require_result(leo2_decode(codec.codec, item.bytes,
                &original_present[0], &recovery_present[0],
                &original[0], &recovery[0], &restored[0],
                scratch.data(), scratch_bytes),
                LEO2_OVERLAP, item.name);

            const uint8_t* const scratch_view =
                static_cast<const uint8_t*>(scratch.data());
            for (size_t byte_i = 0; byte_i < alloc_bytes; ++byte_i)
            {
                require(scratch_view[byte_i] == 0xa5u,
                    std::string(item.name) +
                    ": one-shot decode mutated overlapping buffer before "
                    "returning LEO2_OVERLAP");
            }
            ++counts->alias_checks;
        }
    }
}

void test_gf16_openmp_parallel_decode_consistency(
    leo2_context* context,
    Counts* counts)
{
    if ((leo2_context_field_mask(context) & LEO2_FIELD_MASK_GF16) == 0)
        return;

    struct ParallelCase
    {
        uint32_t k;
        uint32_t r;
        uint64_t bytes;
        uint32_t flags;
    };
    const ParallelCase cases[] = {
        { 128, 128, 4096, 0 },
        { 256, 256, 4096, 0 },
        { 256, 256, 4096, LEO2_CODEC_FORCE_GENERIC_DECODE },
        { 512, 512, 2048, 0 },
    };

#if defined(_OPENMP)
    struct ScopedOmpRestore
    {
        int saved;
        ScopedOmpRestore() : saved(omp_get_max_threads()) {}
        ~ScopedOmpRestore() { omp_set_num_threads(saved); }
    } omp_restore;
#endif

    for (size_t case_i = 0; case_i < sizeof(cases) / sizeof(cases[0]);
         ++case_i)
    {
        const ParallelCase& item = cases[case_i];
        leo2_codec_options codec_options;
        memset(&codec_options, 0, sizeof(codec_options));
        codec_options.struct_size = sizeof(codec_options);
        codec_options.flags = item.flags;

        CodecOwner codec;
        require_result(leo2_codec_create(context, item.k, item.r,
            LEO2_PROFILE_LEGACY_HIGH_V1, LEO2_FIELD_GF16, &codec_options,
            &codec.codec), LEO2_SUCCESS, "GF16 OpenMP consistency codec");

        const size_t shard_bytes = static_cast<size_t>(item.bytes);
        std::vector<uint8_t> originals(
            static_cast<size_t>(item.k) * shard_bytes);
        std::vector<uint8_t> recovery_serial(
            static_cast<size_t>(item.r) * shard_bytes, 0u);
        std::vector<uint8_t> recovery_parallel(
            static_cast<size_t>(item.r) * shard_bytes, 0u);
        for (uint32_t shard = 0; shard < item.k; ++shard)
        {
            uint8_t* const dst = &originals[static_cast<size_t>(shard) * shard_bytes];
            for (size_t b = 0; b < shard_bytes; ++b)
                dst[b] = static_cast<uint8_t>(
                    (shard * 131u + b * 17u + (shard >> 4) + 7u) & 0xffu);
        }

        std::vector<const void*> orig_ptrs(item.k);
        std::vector<void*> rec_ptrs_serial(item.r);
        std::vector<void*> rec_ptrs_parallel(item.r);
        for (uint32_t i = 0; i < item.k; ++i)
            orig_ptrs[i] = &originals[static_cast<size_t>(i) * shard_bytes];
        for (uint32_t i = 0; i < item.r; ++i)
        {
            rec_ptrs_serial[i] = &recovery_serial[static_cast<size_t>(i) * shard_bytes];
            rec_ptrs_parallel[i] = &recovery_parallel[static_cast<size_t>(i) * shard_bytes];
        }

        size_t enc_scratch_bytes = 0;
        require_result(leo2_encode_scratch_size(codec.codec, item.bytes,
            &enc_scratch_bytes), LEO2_SUCCESS, "GF16 OpenMP encode scratch");
        AlignedBuffer enc_scratch(enc_scratch_bytes);

#if defined(_OPENMP)
        omp_set_num_threads(1);
#endif
        require_result(leo2_encode(codec.codec, item.bytes, &orig_ptrs[0],
            &rec_ptrs_serial[0], enc_scratch.data(), enc_scratch.size()),
            LEO2_SUCCESS, "GF16 serial encode");

#if defined(_OPENMP)
        omp_set_num_threads(4);
#endif
        require_result(leo2_encode(codec.codec, item.bytes, &orig_ptrs[0],
            &rec_ptrs_parallel[0], enc_scratch.data(), enc_scratch.size()),
            LEO2_SUCCESS, "GF16 OpenMP parallel encode");
        require(recovery_serial == recovery_parallel,
            "GF16 OpenMP parallel encode differed from serial encode");

        // Keep original[0] present and erase half of the remaining originals so
        // block zero is non-empty and AddFormalDerivative + FFT_DIT_ErrorBits
        // both execute in parallel.
        std::vector<uint8_t> orig_present(item.k, 1u);
        std::vector<uint8_t> rec_present(item.r, 0u);
        uint32_t erased_count = 0;
        for (uint32_t i = 1; i < item.k; i += 2)
        {
            orig_present[i] = 0u;
            ++erased_count;
        }
        for (uint32_t i = 0; i < erased_count; ++i)
            rec_present[i] = 1u;

        PlanOwner plan;
        require_result(leo2_decode_plan_create(codec.codec, &orig_present[0],
            &rec_present[0], &plan.plan), LEO2_SUCCESS,
            "GF16 OpenMP decode plan");
        size_t dec_scratch_bytes = 0;
        require_result(leo2_decode_plan_scratch_size(plan.plan, item.bytes,
            &dec_scratch_bytes), LEO2_SUCCESS, "GF16 OpenMP decode scratch");
        AlignedBuffer dec_scratch(dec_scratch_bytes);

        std::vector<uint8_t> restored_storage(
            static_cast<size_t>(item.k) * shard_bytes, 0x5au);
        std::vector<const void*> dec_orig(item.k, NULL);
        std::vector<const void*> dec_rec(item.r, NULL);
        std::vector<void*> dec_restored(item.k, NULL);
        for (uint32_t i = 0; i < item.k; ++i)
        {
            if (orig_present[i])
                dec_orig[i] = &originals[static_cast<size_t>(i) * shard_bytes];
            else
                dec_restored[i] =
                    &restored_storage[static_cast<size_t>(i) * shard_bytes];
        }
        for (uint32_t i = 0; i < item.r; ++i)
            if (rec_present[i])
                dec_rec[i] =
                    &recovery_parallel[static_cast<size_t>(i) * shard_bytes];

        require_result(leo2_decode_plan_execute(plan.plan, item.bytes,
            &dec_orig[0], &dec_rec[0], &dec_restored[0],
            dec_scratch.data(), dec_scratch.size()),
            LEO2_SUCCESS, "GF16 OpenMP parallel decode");
        for (uint32_t i = 0; i < item.k; ++i)
        {
            if (!orig_present[i])
            {
                require(memcmp(dec_restored[i],
                    &originals[static_cast<size_t>(i) * shard_bytes],
                    shard_bytes) == 0,
                    "GF16 OpenMP parallel decode restored mismatch");
            }
        }
        ++counts->scheduler_checks;
    }
}

} // namespace

int main()
{
    try
    {
        Counts counts;
        test_result_strings(&counts);

        leo2_context_options options;
        memset(&options, 0, sizeof(options));
        options.struct_size = sizeof(options);
        options.backend = LEO2_BACKEND_AUTO;
        options.thread_count = 4;
        ContextOwner context;
        require_result(leo2_context_create(&options, &context.context),
            LEO2_SUCCESS, "contract context create");

        test_introspection_and_null_contracts(context.context, &counts);
        test_default_affinity_thread_budget(&counts);
        test_alias_and_scratch_contracts(context.context, &counts);
        test_one_shot_presence_alias_contracts(context.context, &counts);
        test_one_shot_decode_overlap_preserves_caller_buffers(
            context.context, &counts);
        test_gf16_openmp_parallel_decode_consistency(
            context.context, &counts);
        test_aligned_decode_input_staging_elision(context.context, &counts);
        test_tiled_decode_workspace_slopes(context.context, &counts);
        test_gf16_live_set_scratch_boundaries(context.context, &counts);
        test_ragged_decode_tail_staging_slopes(context.context, &counts);
        test_ragged_encode_tail_staging_slopes(context.context, &counts);
        test_concurrent_shared_context_batches(context.context, &counts);
        test_incremental_lazy_thread_growth(&counts);
        test_lazy_thread_start_failure(&counts);
        test_deterministic_batch_failures(context.context, &counts);
        test_legacy_negative_contract(&counts);

        std::cout << "leopard2 public API contract passed:"
                  << " result_strings=" << counts.result_strings
                  << " introspection_checks=" << counts.introspection_checks
                  << " alias_checks=" << counts.alias_checks
                  << " scratch_checks=" << counts.scratch_checks
                  << " scheduler_checks=" << counts.scheduler_checks
                  << " concurrent_batches=" << counts.concurrent_batches
                  << " batch_failure_checks=" << counts.batch_failure_checks
                  << " legacy_checks=" << counts.legacy_checks
                  << std::endl;
        return 0;
    }
    catch (const std::exception& error)
    {
        std::cerr << "leopard2 public API contract failed: "
                  << error.what() << std::endl;
        return 1;
    }
}
