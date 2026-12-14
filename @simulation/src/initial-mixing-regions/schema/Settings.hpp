#pragma once
#include <cstdint>

namespace derivean::simulation::initialMixing {
inline constexpr std::uint32_t algorithmVersion = 1;

struct Settings {
    std::uint64_t seed;
    double amplitude = 0.01;
    double lengthMeters = 3'000'000.0;
};
} // namespace derivean::simulation::initialMixing
