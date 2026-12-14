#pragma once
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <array>
#include <complex>
#include <span>

namespace derivean::simulation::gravity::tree {
inline constexpr int expansionDegree = 14;
using Complex = std::complex<double>;
using Expansion = std::array<Complex, (expansionDegree + 1) * (expansionDegree + 1)>;
using RadialBounds = std::array<double, expansionDegree + 1>;

struct GravityNode {
    std::span<const std::size_t> members;
    std::size_t left{};
    std::size_t right{};
    // Keep the center offset separate so a common translation cannot round it away.
    world::Vector3Double anchorMeters;
    world::Vector3Double centerOffsetMeters;
    double radiusMeters{};
    RadialBounds maximumMeans{};
    Expansion moments{};
    Expansion localField{};
    world::Vector3Double centerDerivative;
    bool active{};
};
} // namespace derivean::simulation::gravity::tree
