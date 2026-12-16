#pragma once
#include "vector/schema/Vector3Double.hpp"
#include <array>
#include <cstdint>

namespace derivean::simulation::gravity {
inline constexpr std::uint32_t emptyBarnesHutChild = ~std::uint32_t{0};

// Deterministic monopole octree node over equivalent-sphere sources.
// boundingRadiusMeters encloses all descendant centroids around centerOfMassMeters.
struct BarnesHutNode {
    core::Vector3Double centerOfMassMeters{};
    double massKilograms{};
    double gravitationalParameterCubicMetersPerSecondSquared{};
    double boundingRadiusMeters{};
    double openingDistanceMeters{};
    double maximumSofteningRadiusMeters{};
    // Non-empty children packed in descending octant order for branchless LIFO traversal.
    std::array<std::uint32_t, 8> children{emptyBarnesHutChild, emptyBarnesHutChild, emptyBarnesHutChild,
                                          emptyBarnesHutChild, emptyBarnesHutChild, emptyBarnesHutChild,
                                          emptyBarnesHutChild, emptyBarnesHutChild};
    std::uint32_t firstEntry{};
    std::uint32_t entryCount{};
    std::uint8_t childCount{};
    bool isLeaf{true};
};
} // namespace derivean::simulation::gravity
