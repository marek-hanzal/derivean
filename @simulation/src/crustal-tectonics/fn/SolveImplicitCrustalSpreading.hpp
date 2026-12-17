#pragma once

#include "crustal-tectonics/fn/BuildCrustalEdgeTransport.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <expected>
#include <span>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalTectonics {

// Solves the unconditionally monotone backward-Euler Bingham topographic spreading step over substepDurationSeconds
// after basal advective crustal transport, writing exact conservative edge volumes [m^3] into plannedEdgeVolumesOut.
// Eliminates 2*dx checkerboard pentagon overshoot on stiff low-viscosity surfaces while preserving dt-convergence and
// 1T == NT bitwise determinism.
[[nodiscard]] std::expected<void, std::string> solveImplicitBinghamCrustalSpreading(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const CrustalTransportNetwork& network,
    std::span<const double> currentRadiiMeters, std::span<const double> columnSurfaceAreasSquareMeters,
    std::span<const double> inverseSurfaceAreasPerSquareMeter, double substepDurationSeconds,
    std::span<double> plannedEdgeVolumesOut, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalTectonics
