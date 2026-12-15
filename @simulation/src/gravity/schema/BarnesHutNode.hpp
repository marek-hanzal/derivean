#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <cstdint>

namespace derivean::simulation::gravity {
inline constexpr std::uint32_t emptyBarnesHutChild = ~std::uint32_t{0};

// Deterministic monopole octree node over equivalent-sphere sources.
// boundingRadiusMeters encloses all descendant centroids around centerOfMassMeters.
struct BarnesHutNode {
    world::Vector3Double centerOfMassMeters{};
    double massKilograms{};
    double boundingRadiusMeters{};
    double maximumSofteningRadiusMeters{};
    std::array<std::uint32_t, 8> children{emptyBarnesHutChild, emptyBarnesHutChild, emptyBarnesHutChild,
                                          emptyBarnesHutChild, emptyBarnesHutChild, emptyBarnesHutChild,
                                          emptyBarnesHutChild, emptyBarnesHutChild};
    std::uint32_t firstEntry{};
    std::uint32_t entryCount{};
    bool isLeaf{true};
};
} // namespace derivean::simulation::gravity
