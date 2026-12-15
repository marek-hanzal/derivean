#pragma once

#include "matter/schema/ComponentMass.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <vector>

namespace derivean::world {

inline constexpr std::uint32_t centralCoreColumnSentinel = std::numeric_limits<std::uint32_t>::max();

// Authoritative planetary matter state organized as one central inner-core sphere (cell index 0)
// surrounded by N_col Voronoi columns, each containing K contiguous ALE radial layers
// (cell index = 1 + columnIndex * radialLayerCount + layerIndex, layer 0 innermost, K-1 surface).
struct MaterialFields {
    std::uint64_t revision = 0U;
    std::shared_ptr<const voronoiSphere::VoronoiSphereGrid> grid;
    std::uint32_t radialLayerCount = 0U;
    double coreInnerRadiusMeters = 0.0;
    std::vector<double> surfaceRadiusMeters;

    std::vector<std::uint32_t> columnIndexByCell;
    std::vector<std::uint32_t> layerIndexByCell;
    std::vector<double> innerRadiusMeters;
    std::vector<double> outerRadiusMeters;
    std::vector<double> volumeCubicMeters;
    std::vector<core::Vector3Double> centroidMeters;

    std::vector<std::size_t> componentOffsets;
    std::vector<ComponentMass> components;
    std::vector<double> internalEnergyJoules;
    std::vector<core::Vector3Double> momentumKilogramMetersPerSecond;
};

} // namespace derivean::world
