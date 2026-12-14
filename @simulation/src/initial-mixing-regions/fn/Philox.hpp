#pragma once
#include <array>
#include <cstdint>

namespace derivean::simulation::initialMixing {
using Counter = std::array<std::uint32_t, 4>;

// Philox4x32-10, Salmon et al. (2011), sections 4.3 and 5.1. The key advances modulo 2^32 per word.
[[nodiscard]] constexpr Counter philox(std::uint64_t seed, Counter counter) {
    auto lowerKey = static_cast<std::uint32_t>(seed);
    auto upperKey = static_cast<std::uint32_t>(seed >> 32U);
    for (unsigned round = 0; round < 10; ++round) {
        const auto firstProduct = 0xd2511f53ULL * counter[0];
        const auto secondProduct = 0xcd9e8d57ULL * counter[2];
        counter = {static_cast<std::uint32_t>(secondProduct >> 32U) ^ counter[1] ^ lowerKey,
                   static_cast<std::uint32_t>(secondProduct),
                   static_cast<std::uint32_t>(firstProduct >> 32U) ^ counter[3] ^ upperKey,
                   static_cast<std::uint32_t>(firstProduct)};
        lowerKey += 0x9e3779b9U;
        upperKey += 0xbb67ae85U;
    }
    return counter;
}
} // namespace derivean::simulation::initialMixing
