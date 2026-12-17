#pragma once

#include "crustal-surface/fn/AdvanceSurfaceFluidGravityCurrent.hpp"
#include "crustal-surface/fn/SurfaceFluidComponentTracker.hpp"
#include "crustal-surface/fn/SurfaceFluidSubstepExecution.hpp"
#include "crustal-surface/fn/SurfaceFluidTransportGeometry.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

constexpr std::uint32_t speculativeLocalCellCapacityLimit = 4096U;
constexpr std::uint32_t speculativeLocalHashTableSize = 8192U;
constexpr std::uint32_t speculativeInvalidLocalCell = std::numeric_limits<std::uint32_t>::max();

struct LocalSurfaceFluidCellGeometry {
    double cellAreaSquareMeters = 0.0;
    double inverseCellAreaPerSquareMeter = 0.0;
    double bedElevationMeters = 0.0;
    double ambientSkinTemperatureKelvin = 0.0;
    double ambientSkinFourthPower = 0.0;
    double clampedGravityMetersPerSecondSquared = 0.0;
    std::uint8_t neighborCount = 0U;
};

struct LocalSurfaceFluidNeighborSlot {
    std::uint32_t neighborLocalIndex = speculativeInvalidLocalCell;
    std::uint32_t neighborGlobalIndex = 0U;
    std::uint32_t reverseNeighborSlot = 0U;
    double edgeWidthOverCenterDistance = 0.0;
    double edgeWidthMeters = 0.0;
    double externalFreeSurfaceMeters = 0.0;
};

struct SpeculativeUnfinishedRetirement {
    double unfinishedVolumeCubicMeters = 0.0;
    double unfinishedRemainingTimeSeconds = 0.0;
    std::uint32_t firstUnfinishedMobileGlobalCell = 0U;
};

// Compact committed-state delta for one speculatively evaluated spatial cluster or active fluid component.
struct SpeculativeClusterResult {
    bool aborted = true;
    bool retired = true;
    std::size_t abortedAtClusterStep = 0U;
    double minimumFinalRemainingTimeSeconds = 0.0;
    double maximumElapsedSpreadSeconds = 0.0;
    double finalRemainingTimeSeconds = 0.0;
    std::uint32_t finalRemainingSubsteps = 0U;
    std::uint32_t finalTotalSubstepsTaken = 0U;
    double finalMaximumMobileThicknessMeters = 0.0;
    std::vector<SpeculativeUnfinishedRetirement> unfinishedRetirements;
    std::vector<std::uint32_t> remainingMobileGlobalCells;

    std::vector<std::uint32_t> localActiveSpeciesSlots;
    std::vector<std::uint32_t> localToGlobalCells;
    std::vector<double> thicknessMeters;
    std::vector<double> freeSurfaceMeters;
    std::vector<double> temperatureKelvin;
    std::vector<double> sourceTemperatureKelvin;
    std::vector<SurfaceFluidRheologyParameters> cellRheology;
    std::vector<double> localSpeciesThicknessMeters;
    std::vector<double> retiredRemainingTimeSeconds;
    std::vector<std::uint8_t> isPendingMobile;
    std::vector<double> pendingRemainingTimeSeconds;
};

// Reusable per-worker L1-resident scratch buffers (one per active worker thread).
struct SpeculativeExecutionScratch {
    std::array<std::uint32_t, speculativeLocalHashTableSize> hashKeys{};
    std::array<std::uint32_t, speculativeLocalHashTableSize> hashValues{};
    bool hashTableInitialized = false;
    std::vector<std::uint32_t> insertedHashSlots;

    std::vector<LocalSurfaceFluidCellGeometry> localCellGeometry;
    std::vector<LocalSurfaceFluidNeighborSlot> localNeighbors;
    std::vector<std::uint8_t> localOwned;
    std::vector<std::uint8_t> localIsMobile;
    std::vector<double> localActiveHeadDropOverArea;
    std::vector<std::uint32_t> localActiveHeadDropCells;
    std::vector<double> localOutflowRates;
    std::vector<SurfaceFluidOutflowSlotState> localSlotOutflowStates;
    std::vector<double> localSlotTransferVolumes;
    std::vector<SurfaceFluidDonorScalarState> localDonorScalars;
    std::vector<std::uint32_t> localUpdatedStamp;
    std::vector<double> localWatchlistMaximumFutureSeconds;
    std::vector<std::uint8_t> localWatchlistChecked;
    std::vector<std::uint32_t> mobileLocalCells;
    std::vector<std::uint32_t> updatedLocalCells;
    std::vector<double> nextThickness;
    std::vector<double> nextFreeSurface;
    std::vector<double> nextMixedTemperature;
    std::vector<double> nextAmbientTemperature;
    std::vector<double> nextSourceTemperature;
    std::vector<double> nextDensity;
    std::vector<double> nextEffectiveHeatCapacity;
    std::vector<double> nextEmissivity;
    std::vector<double> nextCooledTemperature;
    std::vector<SurfaceFluidRheologyParameters> nextRheology;
    std::vector<std::uint8_t> nextRheologyChanged;
    std::vector<double> nextLocalSpecies;
    std::vector<double> expandedSpeciesScratch;
};

struct SpeculativeFluidWaveScratch {
    std::vector<SpeculativeClusterResult> clusterResults;
    std::vector<SpeculativeExecutionScratch> workerExecutionScratches;
    std::vector<std::uint32_t> dirtyCellStamp;
    std::uint32_t waveStampCounter = 0U;
    std::vector<core::Vector3Double> injectionCenterDirections;
    std::vector<double> injectionSourceRadiusRadians;
};

// Groups a wide chronological batch of surface-fluid injections into spatially separated clusters, evaluates
// all clusters concurrently in LPT order inside compact per-worker L1 workspaces, and commits the maximal
// conflict-free causally closed chronological prefix with 100% bit-exact sequential equivalence.
[[nodiscard]] std::size_t advanceSpeculativeIsolatedFluidWave(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double radiusSquaredSquareMeters,
    std::span<const SurfaceFluidScheduledInjection> positiveInjections, std::size_t startCursor,
    std::size_t maximumBatchSize, std::uint32_t maximumSubsteps, double safeMaximumSpreadTimeSeconds,
    double exposedCrustFraction, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidFutureInjectionWatchlist& watchlist, std::vector<std::uint8_t>& injectionConsumedInOut,
    SurfaceFluidTransportWorkspace& workspaceInOut, SurfaceFluidSubstepScratch& scratchInOut,
    SurfaceFluidGravityCurrentOutcome& outcomeInOut, SpeculativeFluidWaveScratch& waveScratchInOut,
    core::WorkQueue* workQueue, double activeComponentCeilingRemainingSeconds = -1.0);

// Evaluates all eligible spatially disjoint active fluid components above the next global event floor concurrently
// inside compact L1 per-worker workspaces and commits the maximal conflict-free causally closed prefix.
[[nodiscard]] std::size_t advanceSpeculativeActiveComponentsWave(
    std::span<const SurfaceFluidScheduledInjection> positiveInjections, std::size_t nextPendingCursor,
    double safeMaximumSpreadTimeSeconds, double exposedCrustFraction, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidFutureInjectionWatchlist& watchlist, std::span<const std::uint8_t> injectionConsumed,
    SurfaceFluidTransportWorkspace& workspaceInOut, std::vector<SurfaceFluidActiveComponent>& componentsInOut,
    SurfaceFluidSubstepScratch& scratchInOut, std::uint32_t& activeComponentCountInOut,
    SurfaceFluidGravityCurrentOutcome& outcomeInOut, SpeculativeFluidWaveScratch& waveScratchInOut,
    core::WorkQueue* workQueue);

} // namespace derivean::simulation::crustalSurface
