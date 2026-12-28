#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/CoupledSurfaceFlowTarget.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Binds a live LocalSurfaceFlowPatch to a CoupledSurfaceFlowTarget with default centered local coordinates
// (row 0 at +halfExtent North, increasing toward South matching LocalSurfaceFlowPatch cell indexing).
[[nodiscard]] CoupledSurfaceFlowTarget makeCoupledSurfaceFlowTargetFromPatch(
    surfaceFlowPatch::LocalSurfaceFlowPatch& patch, std::uint32_t carrierFluidPropertyRowIndex,
    std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>*
        cellDissolvedSoluteMassKilogramsPerSquareMeter = nullptr) noexcept;

// Maps one StratifiedMatterVolume column center to the overlapping surface-flow cell index, if inside bounds.
[[nodiscard]] std::optional<std::size_t> mapStratifiedColumnToSurfaceFlowCellIndex(
    const stratifiedContinuum::StratifiedMatterVolume& volume, std::uint32_t eastIndex, std::uint32_t northIndex,
    const CoupledSurfaceFlowTarget& target) noexcept;

[[nodiscard]] double computeStratifiedColumnTopElevationMeters(
    const stratifiedContinuum::StratifiedMatterVolume& volume, std::size_t columnIndex) noexcept;

// Resolves a column's active unobstructed air-interval floor elevation closest to referenceBedElevationMeters,
// preserving sub-arch channels beneath natural overhangs and raising beds when arches collapse or debris lands.
[[nodiscard]] double resolveColumnActiveSurfaceFlowBedElevationMeters(
    const stratifiedContinuum::StratifiedMatterVolume& volume, std::size_t columnIndex,
    double referenceBedElevationMeters) noexcept;

[[nodiscard]] double computeSurfaceFlowCellMobileFluidMassKilograms(const CoupledSurfaceFlowTarget& target,
                                                                    std::size_t cellIndex) noexcept;

void depositConservedFluidAndSolutesIntoSurfaceFlowCell(
    CoupledSurfaceFlowTarget& target, std::size_t cellIndex, double addedFluidMassKilograms,
    double incomingFluidDensityKilogramsPerCubicMeter, double incomingTemperatureKelvin,
    const std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>&
        addedSoluteMassKilograms) noexcept;

void withdrawConservedFluidAndSolutesFromSurfaceFlowCell(
    CoupledSurfaceFlowTarget& target, std::size_t cellIndex, double requestedFluidMassKilograms,
    double& withdrawnFluidMassKilogramsOut,
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>&
        withdrawnSoluteMassKilogramsOut) noexcept;

// Re-synchronizes surface-flow cell bed elevations deterministically from overlapping StratifiedMatterVolume
// active air-interval floors while leaving mobile fluid depths and total fluid mass strictly invariant.
void synchronizeSurfaceFlowBedElevations(const stratifiedContinuum::StratifiedMatterVolume& volume,
                                         CoupledSurfaceFlowTarget* surfaceFlowTarget);

// Applies strictly geometric column bed-elevation deltas (|delta| > 1e-6 m), scaled by column-to-cell area ratio,
// onto surface-flow bed elevations so non-geometric pore wetting never overwrites partially overlapped channels.
void synchronizeSurfaceFlowBedElevationDeltas(const stratifiedContinuum::StratifiedMatterVolume& volumeBefore,
                                              const stratifiedContinuum::StratifiedMatterVolume& volumeAfter,
                                              CoupledSurfaceFlowTarget* surfaceFlowTarget);

// Conservatively advects surface-flow dissolved solutes along exact paired edge volume fluxes and open-boundary
// outflows emitted by simulation::surfaceFlow::evolveSurfaceFlowWithFluxes (1T == NT bitwise deterministic),
// recording exported boundary solutes in boundaryFluxesInOut.surfaceFlowOpenBoundarySoluteMassKilograms.
void advectSurfaceFlowSolutesAlongEdges(const CoupledSurfaceFlowTarget& target,
                                        const std::vector<double>& preStepMobileVolumesCubicMeters,
                                        const std::vector<double>& edgeVolumeFluxesCubicMeters,
                                        const std::vector<double>& boundaryVolumeFluxesCubicMeters,
                                        CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut);

} // namespace derivean::engine::stratifiedDaytimeCoupling
