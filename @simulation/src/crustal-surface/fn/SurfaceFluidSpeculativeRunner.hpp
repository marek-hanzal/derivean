#pragma once

#include "crustal-surface/fn/SurfaceFluidSpeculativeWave.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::crustalSurface {

void runClusteredSpeculativeInjections(
    std::span<const std::size_t> clusterInjectionIndices, std::size_t startCursor,
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double radiusSquaredSquareMeters,
    std::span<const SurfaceFluidScheduledInjection> positiveInjections, std::uint32_t maximumSubsteps,
    double safeMaximumSpreadTimeSeconds, double exposedCrustFraction, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidFutureInjectionWatchlist& watchlist, std::span<const std::uint8_t> injectionConsumed,
    const SurfaceFluidTransportWorkspace& committedWorkspace,
    std::span<const double> committedRetiredRemainingTimeSeconds, std::span<const std::int32_t> committedCellOwners,
    double earliestAbortRemainingSeconds, SpeculativeExecutionScratch& executionScratch,
    SpeculativeClusterResult& resultOut);

void runSpeculativeExistingFluidComponent(
    std::uint32_t componentIndex, const SurfaceFluidActiveComponent& component, double stopFloorRemainingSeconds,
    std::span<const SurfaceFluidScheduledInjection> positiveInjections, double safeMaximumSpreadTimeSeconds,
    double exposedCrustFraction, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidFutureInjectionWatchlist& watchlist, std::span<const std::uint8_t> injectionConsumed,
    const SurfaceFluidTransportWorkspace& committedWorkspace,
    std::span<const double> committedRetiredRemainingTimeSeconds, std::span<const std::int32_t> committedCellOwners,
    SpeculativeExecutionScratch& executionScratch, SpeculativeClusterResult& resultOut);

} // namespace derivean::simulation::crustalSurface
