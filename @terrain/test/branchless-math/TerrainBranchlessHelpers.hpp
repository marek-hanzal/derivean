// Shared deterministic PRNG and no-inline test macro helpers for @terrain branchless math parity and benchmarks.
#pragma once

#include <cstdint>

namespace derivean::terrain::test::branchlessHelpers {

#if defined(__clang__) || defined(__GNUC__)
#define DERIVEAN_TERRAIN_TEST_NOINLINE __attribute__((noinline))
#elif defined(_MSC_VER)
#define DERIVEAN_TERRAIN_TEST_NOINLINE __declspec(noinline)
#else
#define DERIVEAN_TERRAIN_TEST_NOINLINE
#endif

[[nodiscard]] inline std::uint64_t advanceSplitMix64(std::uint64_t& stateInOut) noexcept {
    stateInOut += 0x9E3779B97F4A7C15ULL;
    std::uint64_t mixed = stateInOut;
    mixed = (mixed ^ (mixed >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94D049BB133111EBULL;
    return mixed ^ (mixed >> 31U);
}

[[nodiscard]] inline float nextUnitFloat(std::uint64_t& stateInOut) noexcept {
    return static_cast<float>(advanceSplitMix64(stateInOut) >> 40U) * (1.0f / 16777216.0f);
}

} // namespace derivean::terrain::test::branchlessHelpers
