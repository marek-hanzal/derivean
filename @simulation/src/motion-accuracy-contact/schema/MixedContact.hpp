#pragma once
#include <cstdint>

namespace derivean::simulation::motion::accuracy {
struct MixedContact {
    std::uint32_t first;
    std::uint32_t second;
    double oppositeRateMetersPerSecond;
    double relativeError;
};
} // namespace derivean::simulation::motion::accuracy
