#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

inline constexpr std::uint32_t maximumSurfaceFluidNeighborSlots = 6U;

struct SurfaceFluidOutflowNeighborEdge {
    std::uint32_t neighborCellIndex = 0U;
    double edgeWidthMeters = 0.0;
    double edgeWidthOverCenterDistance = 0.0;
};

struct SurfaceFluidReverseNeighborLink {
    std::uint32_t neighborCellIndex = 0U;
    std::uint32_t reverseFlatSlotIndex = 0U;
};

// Precomputed per-cell static geometry, topography, and flat 6-slot Voronoi neighbor connectivity built once
// before the gravity-current substep loop to eliminate edge double-indirection and repeated divisions.
struct SurfaceFluidTransportGeometry {
    std::vector<double> bedElevationMeters;
    std::vector<double> cellAreaSquareMeters;
    std::vector<double> inverseCellAreaPerSquareMeter;
    std::vector<double> clampedGravityMetersPerSecondSquared;
    std::vector<double> ambientSkinTemperatureKelvin;
    std::vector<double> ambientSkinFourthPower;
    std::vector<std::uint8_t> neighborCounts;
    std::vector<SurfaceFluidOutflowNeighborEdge> outflowNeighborEdges;
    std::vector<SurfaceFluidReverseNeighborLink> reverseNeighborLinks;
};

[[nodiscard]] SurfaceFluidTransportGeometry buildSurfaceFluidTransportGeometry(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double planetRadiusMeters,
    double radiusSquaredSquareMeters, std::span<const double> surfaceGravityMetersPerSecondSquared,
    const CrustalSurfaceState& preCommitState, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
