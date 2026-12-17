#pragma once

#include "crustal-surface/fn/AdvanceSurfaceFluidGravityCurrent.hpp"
#include "crustal-surface/fn/SurfaceFluidTransportGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalSurface {

struct SurfaceFluidActiveComponent {
    bool active = false;
    bool inDenseMode = false;
    bool speculativeBlocked = false;
    double remainingTimeSeconds = 0.0;
    std::uint32_t remainingSubsteps = 0U;
    std::uint32_t totalSubstepsTaken = 0U;
    std::size_t denseMobileCellCount = 0U;
    double maximumMobileThicknessMeters = 0.0;
    std::vector<std::uint32_t> mobileCells;
};

// Flat CSR mapping each Voronoi cell in any positive-duration injection's sourceCells union 1-ring
// to the sorted list of injection indices targeting that neighborhood.
struct SurfaceFluidFutureInjectionWatchlist {
    std::vector<std::uint32_t> cellOffsets;
    std::vector<std::uint32_t> injectionIndices;
};

[[nodiscard]] inline bool surfaceFluidRemainingTimesEqual(double leftSeconds, double rightSeconds) noexcept {
    return std::abs(leftSeconds - rightSeconds) <= 1.0e-12 * std::max({leftSeconds, rightSeconds, 1.0e-12});
}

[[nodiscard]] SurfaceFluidFutureInjectionWatchlist buildFutureInjectionWatchlist(
    const SurfaceFluidTransportGeometry& geometry, std::span<const SurfaceFluidScheduledInjection> positiveInjections);

void coolRetiredCellIfNeeded(std::uint32_t cellIndex, double targetRemainingTimeSeconds,
                             const SurfaceFluidTransportGeometry& geometry, double exposedCrustFraction,
                             SurfaceFluidTransportWorkspace& workspace,
                             std::span<const std::int32_t> cellOwnerComponent,
                             std::span<double> cellRetiredRemainingTimeSeconds) noexcept;

void mergeFluidComponents(std::uint32_t targetIndex, std::uint32_t sourceIndex,
                          std::vector<SurfaceFluidActiveComponent>& components,
                          std::vector<std::int32_t>& cellOwnerComponent, std::uint32_t& activeComponentCountInOut);

void assignInjectedMobileCellsToComponents(
    std::span<const std::uint32_t> touchedMobileCells, double injectRemainingTimeSeconds, std::uint32_t maximumSubsteps,
    const SurfaceFluidTransportGeometry& geometry, const SurfaceFluidTransportWorkspace& workspace,
    std::vector<SurfaceFluidActiveComponent>& components, std::vector<std::int32_t>& cellOwnerComponent,
    std::vector<double>& cellRetiredRemainingTimeSeconds, std::vector<std::uint32_t>& breadthFirstSearchStamp,
    std::uint32_t& breadthFirstSearchStampCounter, std::uint32_t& activeComponentCountInOut);

void retireFluidComponent(std::uint32_t componentIndex, const SurfaceFluidTransportGeometry& geometry,
                          SurfaceFluidTransportWorkspace& workspace,
                          std::vector<SurfaceFluidActiveComponent>& components, std::vector<std::uint8_t>& isMobile,
                          std::vector<std::int32_t>& cellOwnerComponent,
                          std::vector<double>& cellRetiredRemainingTimeSeconds,
                          std::uint32_t& activeComponentCountInOut, double& unfinishedVolumeSumOut,
                          double& unfinishedDurationMaxOut, std::uint32_t& unfinishedComponentCountOut,
                          bool countAsUnfinished = true);

void propagatePendingCarryOverToConnectedActivePatch(const SurfaceFluidTransportGeometry& geometry,
                                                     std::span<const double> cellRetiredRemainingTimeSeconds,
                                                     SurfaceFluidTransportWorkspace& workspaceInOut,
                                                     double& unfinishedVolumeSumInOut);

} // namespace derivean::simulation::crustalSurface
