#pragma once

#include "crustal-surface/fn/AdvanceSurfaceFluidGravityCurrent.hpp"
#include "crustal-surface/fn/SurfaceFluidComponentTracker.hpp"
#include "crustal-surface/fn/SurfaceFluidGravityCurrentKernel.hpp"
#include "crustal-surface/fn/SurfaceFluidTransportGeometry.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

// Reusable scratch buffers allocated once per gravity-current solve and shared across dense and sparse substeps.
struct SurfaceFluidSubstepScratch {
    SurfaceFluidNextStateBuffers nextBuffers;
    std::vector<SurfaceFluidOutflowSlotState> cellSlotOutflowStates;
    std::vector<double> cellSlotTransferVolumes;
    std::vector<double> outflowRates;
    std::vector<SurfaceFluidDonorScalarState> donorScalars;
    std::vector<double> activeHeadDropOverArea;
    std::vector<std::uint8_t> isMobile;
    std::vector<std::int32_t> cellOwnerComponent;
    std::vector<double> cellRetiredRemainingTimeSeconds;
    std::vector<std::uint32_t> activeHeadDropCells;
    std::vector<std::uint32_t> updatedCells;
    std::vector<std::uint32_t> updatedStamp;
    std::uint32_t substepStampCounter = 0U;
    std::vector<std::uint32_t> breadthFirstSearchStamp;
    std::uint32_t breadthFirstSearchStampCounter = 0U;
    std::vector<SurfaceFluidOutflowChunkSummary> chunkOutflowSummaries;
    std::vector<SurfaceFluidGatherChunkSummary> chunkGatherSummaries;
};

void ensureSurfaceFluidSubstepBuffersAllocated(SurfaceFluidSubstepScratch& scratch, std::uint32_t cellCount,
                                               std::size_t activeSpeciesCount,
                                               std::span<const double> bedElevationMeters);

void resetSurfaceFluidDonorScratchForCells(std::span<const std::uint32_t> cells,
                                           std::vector<SurfaceFluidDonorScalarState>& donors,
                                           std::vector<double>& outflowRates) noexcept;

void executeDenseSurfaceFluidSubstep(std::uint32_t componentIndex, double segmentEndRemainingSeconds,
                                     double safeMaximumSpreadTimeSeconds, double exposedCrustFraction,
                                     std::size_t denseThreshold, const SurfaceFluidTransportGeometry& geometry,
                                     SurfaceFluidTransportWorkspace& workspace,
                                     std::vector<SurfaceFluidActiveComponent>& components,
                                     SurfaceFluidSubstepScratch& scratch, std::uint32_t& activeComponentCountInOut,
                                     SurfaceFluidGravityCurrentOutcome& outcomeInOut, core::WorkQueue* workQueue);

void executeSparseSurfaceFluidSubstep(std::uint32_t componentIndex, double segmentEndRemainingSeconds,
                                      double safeMaximumSpreadTimeSeconds, double exposedCrustFraction,
                                      const SurfaceFluidTransportGeometry& geometry,
                                      SurfaceFluidTransportWorkspace& workspace,
                                      std::vector<SurfaceFluidActiveComponent>& components,
                                      SurfaceFluidSubstepScratch& scratch, std::uint32_t& activeComponentCountInOut,
                                      SurfaceFluidGravityCurrentOutcome& outcomeInOut, core::WorkQueue* workQueue);

} // namespace derivean::simulation::crustalSurface
