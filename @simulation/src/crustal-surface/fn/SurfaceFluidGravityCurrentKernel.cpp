// Cohesive gravity-current chunk kernels (524 lines): Pass 1a head-drop-weighted spectral conductance, Pass 1
// outflow discharge + monotone CFL, Pass 2 packed donor transfers, and Pass 3 templated gather + radiative cooling.
#include "crustal-surface/fn/SurfaceFluidGravityCurrentKernel.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/SurfaceFluidHighwayKernels.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <type_traits>

namespace derivean::simulation::crustalSurface {
namespace {

inline void evaluateCellOutflow(std::uint32_t cellIndex, const SurfaceFluidTransportGeometry& geometry,
                                const SurfaceFluidTransportWorkspace& workspace, const double* activeHeadDropOverArea,
                                double significantCoolingThicknessFloor, double exposedCrustFraction,
                                SurfaceFluidOutflowSlotState* cellSlotOutflowStates, double* outflowRates,
                                SurfaceFluidOutflowChunkSummary& chunkSummaryInOut) noexcept {
    const auto& rheology = workspace.cellRheology[cellIndex];
    const double thicknessMeters = workspace.thicknessMeters[cellIndex];
    const double temperatureKelvin = workspace.temperatureKelvin[cellIndex];
    const double ambientSkinKelvin = geometry.ambientSkinTemperatureKelvin[cellIndex];
    if (ambientSkinKelvin <= rheology.lockupTemperatureKelvin || temperatureKelvin > ambientSkinKelvin + 1.0e-2) {
        chunkSummaryInOut.anyCellCanCoolOrAboveAmbient = true;
    }
    const double gravity = geometry.clampedGravityMetersPerSecondSquared[cellIndex];
    const double viscousMobility =
        computeSurfaceFluidViscousMobility(rheology, thicknessMeters, temperatureKelvin, gravity);
    const double freeSurfaceMeters = workspace.freeSurfaceMeters[cellIndex];
    const double* freeSurfaceData = workspace.freeSurfaceMeters.data();
    const double selfHeadDropOverArea = activeHeadDropOverArea[cellIndex];

    double totalRate = 0.0;
    double totalEquilibriumVolume = 0.0;
    const std::uint8_t neighborCount = geometry.neighborCounts[cellIndex];
    const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * maximumSurfaceFluidNeighborSlots;
    const SurfaceFluidOutflowNeighborEdge* edges = geometry.outflowNeighborEdges.data() + baseSlot;
    SurfaceFluidOutflowSlotState* slotStates = cellSlotOutflowStates + baseSlot;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const auto& edge = edges[slot];
        const double headDropMeters = freeSurfaceMeters - freeSurfaceData[edge.neighborCellIndex];
        if (headDropMeters > 0.0) {
            chunkSummaryInOut.maximumHeadDropMeters = std::max(chunkSummaryInOut.maximumHeadDropMeters, headDropMeters);
            const double discharge =
                computeSurfaceFluidEdgeDischarge(viscousMobility, thicknessMeters, gravity, headDropMeters, edge);
            // Smooth head-drop-weighted spectral monotone equilibrium capacity:
            // DeltaV_max = dEta^2 / (S_i / A_i + S_j / A_j), strictly C^1 continuous across dEta -> 0+ (zero 1-ULP
            // cliff) with all eigenvalues of (I - A^-1 L_c) proven in [0, 1] for arbitrary meshes and cell areas.
            const double denominator = selfHeadDropOverArea + activeHeadDropOverArea[edge.neighborCellIndex];
            const double equilibriumVolume =
                (denominator > 0.0) ? ((headDropMeters * headDropMeters) / denominator) : 0.0;
            slotStates[slot] = SurfaceFluidOutflowSlotState{
                .dischargeRateCubicMetersPerSecond = discharge,
                .maximumEquilibriumVolumeCubicMeters = equilibriumVolume,
            };
            totalRate += discharge;
            totalEquilibriumVolume += equilibriumVolume;
        } else {
            slotStates[slot] = SurfaceFluidOutflowSlotState{};
        }
    }
    outflowRates[cellIndex] = totalRate;

    updateSurfaceFluidCellSubstepLimit(rheology, geometry.cellAreaSquareMeters[cellIndex], thicknessMeters,
                                       temperatureKelvin, geometry.ambientSkinFourthPower[cellIndex], totalRate,
                                       totalEquilibriumVolume, significantCoolingThicknessFloor, exposedCrustFraction,
                                       chunkSummaryInOut.minimumSubstepSeconds);
}

inline void populateDonorScalarState(std::uint32_t cellIndex, const SurfaceFluidTransportGeometry& geometry,
                                     const SurfaceFluidTransportWorkspace& workspace,
                                     const SurfaceFluidOutflowSlotState* cellSlotOutflowStates,
                                     const double* outflowRates, double substepSeconds,
                                     double* cellSlotTransferVolumesOut,
                                     SurfaceFluidDonorScalarState* donorScalarsOut) noexcept {
    const double totalRate = outflowRates[cellIndex];
    const double thicknessMeters = workspace.thicknessMeters[cellIndex];
    if (!(totalRate > 0.0) || !(thicknessMeters > 0.0)) {
        donorScalarsOut[cellIndex].totalOutflowVolumeCubicMeters = 0.0;
        return;
    }

    const std::uint8_t neighborCount = geometry.neighborCounts[cellIndex];
    const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * maximumSurfaceFluidNeighborSlots;
    const SurfaceFluidOutflowSlotState* slotStates = cellSlotOutflowStates + baseSlot;
    double* slotTransfers = cellSlotTransferVolumesOut + baseSlot;

    double rawTotalTransferVolume = 0.0;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const double rawTransfer = computeSurfaceFluidMonotoneTransferVolume(
            slotStates[slot].dischargeRateCubicMetersPerSecond, slotStates[slot].maximumEquilibriumVolumeCubicMeters,
            substepSeconds);
        slotTransfers[slot] = rawTransfer;
        rawTotalTransferVolume += rawTransfer;
    }
    if (!(rawTotalTransferVolume > 0.0)) {
        donorScalarsOut[cellIndex].totalOutflowVolumeCubicMeters = 0.0;
        return;
    }

    const double cellVolume = geometry.cellAreaSquareMeters[cellIndex] * thicknessMeters;
    const double maximumCellOutflowVolume = 0.85 * cellVolume;
    double finalTotalOutflowVolume = rawTotalTransferVolume;
    if (rawTotalTransferVolume > maximumCellOutflowVolume) {
        const double outflowScale = maximumCellOutflowVolume / rawTotalTransferVolume;
        finalTotalOutflowVolume = 0.0;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const double scaledTransfer = slotTransfers[slot] * outflowScale;
            slotTransfers[slot] = scaledTransfer;
            finalTotalOutflowVolume += scaledTransfer;
        }
    }

    donorScalarsOut[cellIndex] = SurfaceFluidDonorScalarState{
        .totalOutflowVolumeCubicMeters = finalTotalOutflowVolume,
        .inverseThicknessPerMeter = 1.0 / thicknessMeters,
        .temperatureKelvin = workspace.temperatureKelvin[cellIndex],
        .sourceTemperatureKelvin = workspace.sourceTemperatureKelvin[cellIndex],
    };
}

inline void copyFrozenCellToNextBuffers(std::uint32_t cellIndex, const SurfaceFluidTransportWorkspace& workspace,
                                        std::size_t activeSpeciesCount,
                                        SurfaceFluidNextStateBuffers& nextBuffers) noexcept {
    nextBuffers.thicknessMeters[cellIndex] = workspace.thicknessMeters[cellIndex];
    nextBuffers.freeSurfaceMeters[cellIndex] = workspace.freeSurfaceMeters[cellIndex];
    nextBuffers.temperatureKelvin[cellIndex] = workspace.temperatureKelvin[cellIndex];
    nextBuffers.sourceTemperatureKelvin[cellIndex] = workspace.sourceTemperatureKelvin[cellIndex];
    nextBuffers.cellRheology[cellIndex] = workspace.cellRheology[cellIndex];
    const std::size_t speciesOffset = static_cast<std::size_t>(cellIndex) * activeSpeciesCount;
    std::memcpy(nextBuffers.speciesThicknessMeters.data() + speciesOffset,
                workspace.speciesThicknessMeters.data() + speciesOffset, activeSpeciesCount * sizeof(double));
    nextBuffers.isMobile[cellIndex] = 0U;
}

template <std::size_t FixedSpeciesCount>
[[nodiscard]] inline bool gatherAndCoolCell(std::uint32_t cellIndex, bool wasMobile,
                                            const SurfaceFluidTransportGeometry& geometry,
                                            const SurfaceFluidTransportWorkspace& workspace,
                                            std::size_t runtimeSpeciesCount, const double* cellSlotTransferVolumes,
                                            const SurfaceFluidDonorScalarState* donorScalars,
                                            double exposedCrustFraction, double substepSeconds,
                                            double* incomingSpeciesScratch, SurfaceFluidNextStateBuffers& nextBuffers,
                                            std::uint8_t* isActiveOut, std::uint8_t* isPendingMobileOut,
                                            double* pendingRemainingTimeSecondsOut) noexcept {
    const std::size_t activeSpeciesCount = FixedSpeciesCount != 0U ? FixedSpeciesCount : runtimeSpeciesCount;
    const double cellArea = geometry.cellAreaSquareMeters[cellIndex];
    if (!(cellArea > 0.0)) {
        if (isActiveOut[cellIndex] != 0U) {
            copyFrozenCellToNextBuffers(cellIndex, workspace, activeSpeciesCount, nextBuffers);
        }
        return false;
    }

    const std::uint8_t neighborCount = geometry.neighborCounts[cellIndex];
    const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * maximumSurfaceFluidNeighborSlots;
    const double outflow = donorScalars[cellIndex].totalOutflowVolumeCubicMeters;

    const double oldVolume = workspace.thicknessMeters[cellIndex] * cellArea;
    const double retainedVolume = std::max(0.0, oldVolume - outflow);

    double inflow = 0.0;
    double incomingEnthalpy = 0.0;
    double incomingSourceEnthalpy = 0.0;
    std::array<double, (FixedSpeciesCount > 0U) ? FixedSpeciesCount : 1U> fixedIncomingSpecies{};
    if constexpr (FixedSpeciesCount == 0U) {
        for (std::size_t activeSlot = 0U; activeSlot < activeSpeciesCount; ++activeSlot) {
            incomingSpeciesScratch[activeSlot] = 0.0;
        }
    }
    bool allRheologiesEqual = true;
    double matchedInflowWeight = 0.0;
    const SurfaceFluidRheologyParameters* referenceRheology =
        retainedVolume > 0.0 ? &workspace.cellRheology[cellIndex] : nullptr;
    WeightedSurfaceFluidRheologyAccumulator incomingRheology{};

    const double* oldSpeciesData = workspace.speciesThicknessMeters.data();
    const SurfaceFluidReverseNeighborLink* links = geometry.reverseNeighborLinks.data() + baseSlot;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const auto& link = links[slot];
        const auto& neighborDonor = donorScalars[link.neighborCellIndex];
        if (!(neighborDonor.totalOutflowVolumeCubicMeters > 0.0)) {
            continue;
        }
        const double transferredVolume = cellSlotTransferVolumes[link.reverseFlatSlotIndex];
        if (!(transferredVolume > 0.0)) {
            continue;
        }
        const std::uint32_t neighbor = link.neighborCellIndex;
        inflow += transferredVolume;
        incomingEnthalpy += transferredVolume * neighborDonor.temperatureKelvin;
        incomingSourceEnthalpy += transferredVolume * neighborDonor.sourceTemperatureKelvin;

        const double* neighborSpecies = oldSpeciesData + static_cast<std::size_t>(neighbor) * activeSpeciesCount;
        const double volumeOverThickness = transferredVolume * neighborDonor.inverseThicknessPerMeter;
        if constexpr (FixedSpeciesCount > 0U) {
            for (std::size_t activeSlot = 0U; activeSlot < FixedSpeciesCount; ++activeSlot) {
                fixedIncomingSpecies[activeSlot] += volumeOverThickness * neighborSpecies[activeSlot];
            }
        } else {
            for (std::size_t activeSlot = 0U; activeSlot < activeSpeciesCount; ++activeSlot) {
                const double speciesThickness = neighborSpecies[activeSlot];
                if (speciesThickness > 0.0) {
                    incomingSpeciesScratch[activeSlot] += volumeOverThickness * speciesThickness;
                }
            }
        }

        const auto& neighborRheology = workspace.cellRheology[neighbor];
        if (allRheologiesEqual) {
            if (referenceRheology == nullptr) {
                referenceRheology = &neighborRheology;
                matchedInflowWeight += transferredVolume;
            } else if (surfaceFluidRheologyPrimaryFieldsEqual(*referenceRheology, neighborRheology)) {
                matchedInflowWeight += transferredVolume;
            } else {
                allRheologiesEqual = false;
                if (matchedInflowWeight > 0.0) {
                    accumulateWeightedSurfaceFluidRheology(incomingRheology, *referenceRheology, matchedInflowWeight);
                }
                accumulateWeightedSurfaceFluidRheology(incomingRheology, neighborRheology, transferredVolume);
            }
        } else {
            accumulateWeightedSurfaceFluidRheology(incomingRheology, neighborRheology, transferredVolume);
        }
    }

    if (!wasMobile && !(inflow > 0.0)) {
        if (isActiveOut[cellIndex] != 0U) {
            copyFrozenCellToNextBuffers(cellIndex, workspace, activeSpeciesCount, nextBuffers);
        }
        return false;
    }

    const double inverseCellArea = geometry.inverseCellAreaPerSquareMeter[cellIndex];
    const double retainScale = oldVolume > 0.0 ? (retainedVolume / oldVolume) : 0.0;
    const double newVolume = retainedVolume + inflow;
    const std::size_t selfSpeciesOffset = static_cast<std::size_t>(cellIndex) * activeSpeciesCount;
    const double* selfOldSpecies = oldSpeciesData + selfSpeciesOffset;
    double* selfNextSpecies = nextBuffers.speciesThicknessMeters.data() + selfSpeciesOffset;
    double updatedThicknessMeters = 0.0;
    if constexpr (FixedSpeciesCount > 0U) {
        for (std::size_t activeSlot = 0U; activeSlot < FixedSpeciesCount; ++activeSlot) {
            const double nextSpeciesThickness = std::max(0.0, selfOldSpecies[activeSlot] * retainScale +
                                                                  fixedIncomingSpecies[activeSlot] * inverseCellArea);
            selfNextSpecies[activeSlot] = nextSpeciesThickness;
            updatedThicknessMeters += nextSpeciesThickness;
        }
    } else {
        for (std::size_t activeSlot = 0U; activeSlot < activeSpeciesCount; ++activeSlot) {
            const double nextSpeciesThickness = std::max(0.0, selfOldSpecies[activeSlot] * retainScale +
                                                                  incomingSpeciesScratch[activeSlot] * inverseCellArea);
            selfNextSpecies[activeSlot] = nextSpeciesThickness;
            updatedThicknessMeters += nextSpeciesThickness;
        }
    }

    auto& targetRheology = nextBuffers.cellRheology[cellIndex];
    if (inflow > 0.0 && newVolume > 0.0) {
        if (allRheologiesEqual && referenceRheology != nullptr) {
            targetRheology = *referenceRheology;
        } else {
            targetRheology = workspace.cellRheology[cellIndex];
            blendSurfaceFluidCellRheology(targetRheology, retainedVolume, incomingRheology, newVolume);
        }
    } else {
        targetRheology = workspace.cellRheology[cellIndex];
    }

    const double mixedTemperature =
        newVolume > 0.0 ? ((retainedVolume * workspace.temperatureKelvin[cellIndex] + incomingEnthalpy) / newVolume)
                        : workspace.temperatureKelvin[cellIndex];
    const double mixedSourceTemperature =
        newVolume > 0.0
            ? ((retainedVolume * workspace.sourceTemperatureKelvin[cellIndex] + incomingSourceEnthalpy) / newVolume)
            : workspace.sourceTemperatureKelvin[cellIndex];
    nextBuffers.thicknessMeters[cellIndex] = updatedThicknessMeters;
    nextBuffers.freeSurfaceMeters[cellIndex] = geometry.bedElevationMeters[cellIndex] + updatedThicknessMeters;
    nextBuffers.sourceTemperatureKelvin[cellIndex] = mixedSourceTemperature;

    const double cooledTemperature = coolSurfaceFluidRadiatively(
        mixedTemperature, geometry.ambientSkinTemperatureKelvin[cellIndex], updatedThicknessMeters,
        targetRheology.fluidDensityKilogramsPerCubicMeter, targetRheology.effectiveHeatCapacityJoulesPerKilogramKelvin,
        targetRheology.thermalEmissivity, exposedCrustFraction, substepSeconds);
    nextBuffers.temperatureKelvin[cellIndex] = cooledTemperature;
    isActiveOut[cellIndex] = 1U;
    isPendingMobileOut[cellIndex] = 0U;
    pendingRemainingTimeSecondsOut[cellIndex] = 0.0;

    const bool nowMobile =
        updatedThicknessMeters > 1.0e-6 && cooledTemperature > targetRheology.lockupTemperatureKelvin;
    nextBuffers.isMobile[cellIndex] = nowMobile ? 1U : 0U;
    return nowMobile;
}

template <std::size_t FixedSpeciesCount>
[[nodiscard]] SurfaceFluidGatherChunkSummary gatherAndCoolDenseLoop(
    std::uint32_t beginCell, std::uint32_t endCell, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile,
    const double* cellSlotTransferVolumes, const SurfaceFluidDonorScalarState* donorScalars,
    double exposedCrustFraction, double substepSeconds, double* speciesScratchPointer,
    SurfaceFluidNextStateBuffers& nextBuffers, std::uint8_t* isActiveOut, std::uint8_t* isPendingMobileOut,
    double* pendingRemainingTimeSecondsOut) noexcept {
    SurfaceFluidGatherChunkSummary summary{};
    const std::size_t runtimeSpeciesCount = workspace.activeSpeciesCount;
    for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
        if (gatherAndCoolCell<FixedSpeciesCount>(
                cellIndex, isMobile[cellIndex] != 0U, geometry, workspace, runtimeSpeciesCount, cellSlotTransferVolumes,
                donorScalars, exposedCrustFraction, substepSeconds, speciesScratchPointer, nextBuffers, isActiveOut,
                isPendingMobileOut, pendingRemainingTimeSecondsOut)) {
            ++summary.mobileCellCount;
            summary.maximumMobileThicknessMeters =
                std::max(summary.maximumMobileThicknessMeters, nextBuffers.thicknessMeters[cellIndex]);
        }
    }
    return summary;
}

template <std::size_t FixedSpeciesCount>
[[nodiscard]] SurfaceFluidGatherChunkSummary gatherAndCoolSparseLoop(
    std::span<const std::uint32_t> cellIndices, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile,
    const double* cellSlotTransferVolumes, const SurfaceFluidDonorScalarState* donorScalars,
    double exposedCrustFraction, double substepSeconds, double* speciesScratchPointer,
    SurfaceFluidNextStateBuffers& nextBuffers, std::uint8_t* isActiveOut, std::uint8_t* isPendingMobileOut,
    double* pendingRemainingTimeSecondsOut) noexcept {
    SurfaceFluidGatherChunkSummary summary{};
    const std::size_t runtimeSpeciesCount = workspace.activeSpeciesCount;
    for (const std::uint32_t cellIndex : cellIndices) {
        if (gatherAndCoolCell<FixedSpeciesCount>(
                cellIndex, isMobile[cellIndex] != 0U, geometry, workspace, runtimeSpeciesCount, cellSlotTransferVolumes,
                donorScalars, exposedCrustFraction, substepSeconds, speciesScratchPointer, nextBuffers, isActiveOut,
                isPendingMobileOut, pendingRemainingTimeSecondsOut)) {
            ++summary.mobileCellCount;
            summary.maximumMobileThicknessMeters =
                std::max(summary.maximumMobileThicknessMeters, nextBuffers.thicknessMeters[cellIndex]);
        }
    }
    return summary;
}

template <typename MobilePredicate>
[[nodiscard]] double computeCellActiveHeadDropOverArea(std::uint32_t cellIndex,
                                                       const SurfaceFluidTransportGeometry& geometry,
                                                       const double* freeSurfaceData,
                                                       MobilePredicate&& isCellMobile) noexcept {
    const bool selfMobile = isCellMobile(cellIndex);
    const double selfFreeSurface = freeSurfaceData[cellIndex];
    const std::uint8_t neighborCount = geometry.neighborCounts[cellIndex];
    const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * maximumSurfaceFluidNeighborSlots;
    const SurfaceFluidOutflowNeighborEdge* edges = geometry.outflowNeighborEdges.data() + baseSlot;
    double headDropSumMeters = 0.0;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t neighbor = edges[slot].neighborCellIndex;
        const double neighborFreeSurface = freeSurfaceData[neighbor];
        if (selfMobile && selfFreeSurface > neighborFreeSurface) {
            headDropSumMeters += selfFreeSurface - neighborFreeSurface;
        } else if (isCellMobile(neighbor) && neighborFreeSurface > selfFreeSurface) {
            headDropSumMeters += neighborFreeSurface - selfFreeSurface;
        }
    }
    return headDropSumMeters * geometry.inverseCellAreaPerSquareMeter[cellIndex];
}

} // namespace

void computeDenseActiveHeadDropSumsRange(std::uint32_t beginCell, std::uint32_t endCell,
                                         const SurfaceFluidTransportGeometry& geometry,
                                         const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile,
                                         double* activeHeadDropOverAreaOut) noexcept {
    const double* freeSurfaceData = workspace.freeSurfaceMeters.data();
    const auto isCellMobile = [isMobile](std::uint32_t cell) noexcept {
        return isMobile[cell] != 0U;
    };
    for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
        activeHeadDropOverAreaOut[cellIndex] =
            computeCellActiveHeadDropOverArea(cellIndex, geometry, freeSurfaceData, isCellMobile);
    }
}

void computeSparseActiveHeadDropSumsRange(std::span<const std::uint32_t> cellIndices,
                                          const SurfaceFluidTransportGeometry& geometry,
                                          const SurfaceFluidTransportWorkspace& workspace,
                                          const std::int32_t* cellOwnerComponent, std::int32_t ownerComponentIndex,
                                          double* activeHeadDropOverAreaOut) noexcept {
    const double* freeSurfaceData = workspace.freeSurfaceMeters.data();
    const auto isCellMobile = [cellOwnerComponent, ownerComponentIndex](std::uint32_t cell) noexcept {
        return cellOwnerComponent[cell] == ownerComponentIndex;
    };
    for (const std::uint32_t cellIndex : cellIndices) {
        activeHeadDropOverAreaOut[cellIndex] =
            computeCellActiveHeadDropOverArea(cellIndex, geometry, freeSurfaceData, isCellMobile);
    }
}

SurfaceFluidOutflowChunkSummary evaluateDenseOutflowRange(
    std::uint32_t beginCell, std::uint32_t endCell, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile, const double* activeHeadDropOverArea,
    double remainingDurationSeconds, double significantCoolingThicknessFloor, double exposedCrustFraction,
    SurfaceFluidOutflowSlotState* cellSlotOutflowStates, double* outflowRates) noexcept {
    SurfaceFluidOutflowChunkSummary summary{.minimumSubstepSeconds = remainingDurationSeconds};
    for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
        if (isMobile[cellIndex] != 0U) {
            evaluateCellOutflow(cellIndex, geometry, workspace, activeHeadDropOverArea,
                                significantCoolingThicknessFloor, exposedCrustFraction, cellSlotOutflowStates,
                                outflowRates, summary);
        } else {
            outflowRates[cellIndex] = 0.0;
        }
    }
    return summary;
}

SurfaceFluidOutflowChunkSummary evaluateSparseOutflowRange(
    std::span<const std::uint32_t> cellIndices, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidTransportWorkspace& workspace, const double* activeHeadDropOverArea,
    double remainingDurationSeconds, double significantCoolingThicknessFloor, double exposedCrustFraction,
    SurfaceFluidOutflowSlotState* cellSlotOutflowStates, double* outflowRates) noexcept {
    SurfaceFluidOutflowChunkSummary summary{.minimumSubstepSeconds = remainingDurationSeconds};
    for (const std::uint32_t cellIndex : cellIndices) {
        evaluateCellOutflow(cellIndex, geometry, workspace, activeHeadDropOverArea, significantCoolingThicknessFloor,
                            exposedCrustFraction, cellSlotOutflowStates, outflowRates, summary);
    }
    return summary;
}

void computeDenseDonorScaleRange(std::uint32_t beginCell, std::uint32_t endCell,
                                 const SurfaceFluidTransportGeometry& geometry,
                                 const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile,
                                 const SurfaceFluidOutflowSlotState* cellSlotOutflowStates, const double* outflowRates,
                                 double substepSeconds, double* cellSlotTransferVolumesOut,
                                 SurfaceFluidDonorScalarState* donorScalarsOut) noexcept {
    for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
        if (isMobile[cellIndex] != 0U) {
            populateDonorScalarState(cellIndex, geometry, workspace, cellSlotOutflowStates, outflowRates,
                                     substepSeconds, cellSlotTransferVolumesOut, donorScalarsOut);
        } else {
            donorScalarsOut[cellIndex].totalOutflowVolumeCubicMeters = 0.0;
        }
    }
}

void computeSparseDonorScaleRange(std::span<const std::uint32_t> cellIndices,
                                  const SurfaceFluidTransportGeometry& geometry,
                                  const SurfaceFluidTransportWorkspace& workspace,
                                  const SurfaceFluidOutflowSlotState* cellSlotOutflowStates, const double* outflowRates,
                                  double substepSeconds, double* cellSlotTransferVolumesOut,
                                  SurfaceFluidDonorScalarState* donorScalarsOut) noexcept {
    for (const std::uint32_t cellIndex : cellIndices) {
        populateDonorScalarState(cellIndex, geometry, workspace, cellSlotOutflowStates, outflowRates, substepSeconds,
                                 cellSlotTransferVolumesOut, donorScalarsOut);
    }
}

template <typename RunFixedSpeciesLoop>
SurfaceFluidGatherChunkSummary dispatchGatherAndCoolBySpeciesCount(std::size_t activeSpeciesCount,
                                                                   RunFixedSpeciesLoop&& runFixedSpeciesLoop) {
    std::array<double, maximumIndexedSpeciesKey> stackSpeciesScratch{};
    std::vector<double> overflowSpeciesScratch;
    double* speciesScratchPointer = stackSpeciesScratch.data();
    if (activeSpeciesCount > stackSpeciesScratch.size()) {
        overflowSpeciesScratch.resize(activeSpeciesCount, 0.0);
        speciesScratchPointer = overflowSpeciesScratch.data();
    }
    switch (activeSpeciesCount) {
    case 1U:
        return runFixedSpeciesLoop(std::integral_constant<std::size_t, 1U>{}, speciesScratchPointer);
    case 2U:
        return runFixedSpeciesLoop(std::integral_constant<std::size_t, 2U>{}, speciesScratchPointer);
    case 3U:
        return runFixedSpeciesLoop(std::integral_constant<std::size_t, 3U>{}, speciesScratchPointer);
    case 4U:
        return runFixedSpeciesLoop(std::integral_constant<std::size_t, 4U>{}, speciesScratchPointer);
    case 5U:
        return runFixedSpeciesLoop(std::integral_constant<std::size_t, 5U>{}, speciesScratchPointer);
    case 6U:
        return runFixedSpeciesLoop(std::integral_constant<std::size_t, 6U>{}, speciesScratchPointer);
    case 7U:
        return runFixedSpeciesLoop(std::integral_constant<std::size_t, 7U>{}, speciesScratchPointer);
    case 8U:
        return runFixedSpeciesLoop(std::integral_constant<std::size_t, 8U>{}, speciesScratchPointer);
    default:
        return runFixedSpeciesLoop(std::integral_constant<std::size_t, 0U>{}, speciesScratchPointer);
    }
}

SurfaceFluidGatherChunkSummary gatherAndCoolDenseRange(
    std::uint32_t beginCell, std::uint32_t endCell, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile,
    const double* cellSlotTransferVolumes, const SurfaceFluidDonorScalarState* donorScalars,
    double exposedCrustFraction, double substepSeconds, SurfaceFluidNextStateBuffers& nextBuffers,
    std::uint8_t* isActiveOut, std::uint8_t* isPendingMobileOut, double* pendingRemainingTimeSecondsOut) {
    return dispatchGatherAndCoolBySpeciesCount(
        workspace.activeSpeciesCount,
        [&]<std::size_t FixedSpeciesCount>(std::integral_constant<std::size_t, FixedSpeciesCount>,
                                           double* speciesScratchPointer) {
            return gatherAndCoolDenseLoop<FixedSpeciesCount>(
                beginCell, endCell, geometry, workspace, isMobile, cellSlotTransferVolumes, donorScalars,
                exposedCrustFraction, substepSeconds, speciesScratchPointer, nextBuffers, isActiveOut,
                isPendingMobileOut, pendingRemainingTimeSecondsOut);
        });
}

SurfaceFluidGatherChunkSummary gatherAndCoolSparseRange(
    std::span<const std::uint32_t> cellIndices, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile,
    const double* cellSlotTransferVolumes, const SurfaceFluidDonorScalarState* donorScalars,
    double exposedCrustFraction, double substepSeconds, SurfaceFluidNextStateBuffers& nextBuffers,
    std::uint8_t* isActiveOut, std::uint8_t* isPendingMobileOut, double* pendingRemainingTimeSecondsOut) {
    return dispatchGatherAndCoolBySpeciesCount(
        workspace.activeSpeciesCount,
        [&]<std::size_t FixedSpeciesCount>(std::integral_constant<std::size_t, FixedSpeciesCount>,
                                           double* speciesScratchPointer) {
            return gatherAndCoolSparseLoop<FixedSpeciesCount>(
                cellIndices, geometry, workspace, isMobile, cellSlotTransferVolumes, donorScalars, exposedCrustFraction,
                substepSeconds, speciesScratchPointer, nextBuffers, isActiveOut, isPendingMobileOut,
                pendingRemainingTimeSecondsOut);
        });
}

} // namespace derivean::simulation::crustalSurface
