// Cohesive gravity-current chunk kernels (~420 lines): inlined Pass 1 single-division outflow discharge + CFL,
// Pass 2 packed 32-byte donor state, and Pass 3 templated canonical Voronoi neighbor gather + radiative cooling.
#include "crustal-surface/fn/SurfaceFluidGravityCurrentKernel.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth = 5.670374419e-8;

[[nodiscard]] inline double computeViscousMobilityFactor(const SurfaceFluidRheologyParameters& rheology,
                                                         double thicknessMeters, double temperatureKelvin,
                                                         double gravity) noexcept {
    double mobilityNumerator =
        rheology.fluidDensityKilogramsPerCubicMeter * gravity * thicknessMeters * thicknessMeters * thicknessMeters;
    if (rheology.liquidusTemperatureKelvin > rheology.solidusTemperatureKelvin) {
        const double crystalFraction =
            std::clamp((rheology.liquidusTemperatureKelvin - temperatureKelvin) /
                           (rheology.liquidusTemperatureKelvin - rheology.solidusTemperatureKelvin),
                       0.0, rheology.lockupCrystalFraction * 0.99);
        const double mobileLiquidRatio = 1.0 - crystalFraction / rheology.lockupCrystalFraction;
        mobilityNumerator *= mobileLiquidRatio * mobileLiquidRatio * std::sqrt(mobileLiquidRatio);
    }
    return mobilityNumerator / (3.0 * std::max(rheology.liquidViscosityPascalSeconds, 1.0e-6));
}

inline void evaluateCellOutflow(std::uint32_t cellIndex, const SurfaceFluidTransportGeometry& geometry,
                                const SurfaceFluidTransportWorkspace& workspace,
                                double significantCoolingThicknessFloor, double exposedCrustFraction,
                                double* cellSlotOutflowRates, double* outflowRates,
                                double& localMinimumSubstepSeconds) noexcept {
    const auto& rheology = workspace.cellRheology[cellIndex];
    const double thicknessMeters = workspace.thicknessMeters[cellIndex];
    const double temperatureKelvin = workspace.temperatureKelvin[cellIndex];
    const double gravity = geometry.clampedGravityMetersPerSecondSquared[cellIndex];
    const double viscousMobility = computeViscousMobilityFactor(rheology, thicknessMeters, temperatureKelvin, gravity);
    const double freeSurfaceMeters = workspace.freeSurfaceMeters[cellIndex];
    const double* freeSurfaceData = workspace.freeSurfaceMeters.data();

    double totalRate = 0.0;
    const std::uint8_t neighborCount = geometry.neighborCounts[cellIndex];
    const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * maximumSurfaceFluidNeighborSlots;
    const SurfaceFluidOutflowNeighborEdge* edges = geometry.outflowNeighborEdges.data() + baseSlot;
    double* slotRates = cellSlotOutflowRates + baseSlot;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const auto& edge = edges[slot];
        const double headDropMeters = freeSurfaceMeters - freeSurfaceData[edge.neighborCellIndex];
        if (headDropMeters > 0.0) {
            const double viscousDischarge = viscousMobility * headDropMeters * edge.edgeWidthOverCenterDistance;
            const double inertialPrefix = thicknessMeters * edge.edgeWidthMeters;
            double discharge = 0.0;
            if (viscousDischarge < 1.0e100 && inertialPrefix < 1.0e100) {
                const double inertialSquared =
                    inertialPrefix * inertialPrefix * gravity * std::max(thicknessMeters, headDropMeters);
                discharge = (viscousDischarge * viscousDischarge <= inertialSquared) ? viscousDischarge
                                                                                     : std::sqrt(inertialSquared);
            } else {
                const double inertialDischarge =
                    inertialPrefix * std::sqrt(gravity * std::max(thicknessMeters, headDropMeters));
                discharge = std::min(viscousDischarge, inertialDischarge);
            }
            slotRates[slot] = discharge;
            totalRate += discharge;
        } else {
            slotRates[slot] = 0.0;
        }
    }
    outflowRates[cellIndex] = totalRate;

    const double cellArea = geometry.cellAreaSquareMeters[cellIndex];
    if (totalRate > 0.0) {
        localMinimumSubstepSeconds =
            std::min(localMinimumSubstepSeconds, (0.25 * cellArea * thicknessMeters) / totalRate);
    }
    if (thicknessMeters >= significantCoolingThicknessFloor) {
        const double meltingBandKelvin =
            std::max(rheology.liquidusTemperatureKelvin - rheology.solidusTemperatureKelvin, 20.0);
        const double radiativeFlux =
            rheology.thermalEmissivity * exposedCrustFraction * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
            std::max(0.0, computeFourthPowerValue(temperatureKelvin) - geometry.ambientSkinFourthPower[cellIndex]);
        const double coolingRate =
            radiativeFlux / std::max(rheology.fluidDensityKilogramsPerCubicMeter *
                                         rheology.effectiveHeatCapacityJoulesPerKilogramKelvin * thicknessMeters,
                                     1.0);
        if (coolingRate > 0.0) {
            localMinimumSubstepSeconds = std::min(localMinimumSubstepSeconds, (0.20 * meltingBandKelvin) / coolingRate);
        }
    }
}

inline void populateDonorScalarState(std::uint32_t cellIndex, const SurfaceFluidTransportGeometry& geometry,
                                     const SurfaceFluidTransportWorkspace& workspace, const double* outflowRates,
                                     double substepSeconds, SurfaceFluidDonorScalarState* donorScalarsOut) noexcept {
    const double totalRate = outflowRates[cellIndex];
    const double thicknessMeters = workspace.thicknessMeters[cellIndex];
    if (totalRate > 0.0 && thicknessMeters > 0.0) {
        const double cellVolume = geometry.cellAreaSquareMeters[cellIndex] * thicknessMeters;
        const double outflowScale = (totalRate * substepSeconds > 0.45 * cellVolume)
                                        ? ((0.45 * cellVolume) / (totalRate * substepSeconds))
                                        : 1.0;
        donorScalarsOut[cellIndex] = SurfaceFluidDonorScalarState{
            .scaledSubstepFactor = outflowScale * substepSeconds,
            .inverseThicknessPerMeter = 1.0 / thicknessMeters,
            .temperatureKelvin = workspace.temperatureKelvin[cellIndex],
            .sourceTemperatureKelvin = workspace.sourceTemperatureKelvin[cellIndex],
        };
    } else {
        donorScalarsOut[cellIndex].scaledSubstepFactor = 0.0;
    }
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
                                            std::size_t runtimeSpeciesCount, const double* cellSlotOutflowRates,
                                            const SurfaceFluidDonorScalarState* donorScalars,
                                            double exposedCrustFraction, double substepSeconds,
                                            double* incomingSpeciesScratch, SurfaceFluidNextStateBuffers& nextBuffers,
                                            std::uint8_t* isActiveOut) noexcept {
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
    double outflow = 0.0;
    const double selfFactor = donorScalars[cellIndex].scaledSubstepFactor;
    if (selfFactor > 0.0) {
        const double* ownRates = cellSlotOutflowRates + baseSlot;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const double discharge = ownRates[slot];
            if (discharge > 0.0) {
                outflow += selfFactor * discharge;
            }
        }
    }

    const double oldVolume = workspace.thicknessMeters[cellIndex] * cellArea;
    const double retainedVolume = std::max(0.0, oldVolume - outflow);

    double inflow = 0.0;
    double incomingEnthalpy = 0.0;
    double incomingSourceEnthalpy = 0.0;
    for (std::size_t activeSlot = 0U; activeSlot < activeSpeciesCount; ++activeSlot) {
        incomingSpeciesScratch[activeSlot] = 0.0;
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
        if (!(neighborDonor.scaledSubstepFactor > 0.0)) {
            continue;
        }
        const double discharge = cellSlotOutflowRates[link.reverseFlatSlotIndex];
        if (!(discharge > 0.0)) {
            continue;
        }
        const std::uint32_t neighbor = link.neighborCellIndex;
        const double transferredVolume = neighborDonor.scaledSubstepFactor * discharge;
        inflow += transferredVolume;
        incomingEnthalpy += transferredVolume * neighborDonor.temperatureKelvin;
        incomingSourceEnthalpy += transferredVolume * neighborDonor.sourceTemperatureKelvin;

        const double* neighborSpecies = oldSpeciesData + static_cast<std::size_t>(neighbor) * activeSpeciesCount;
        const double volumeOverThickness = transferredVolume * neighborDonor.inverseThicknessPerMeter;
        for (std::size_t activeSlot = 0U; activeSlot < activeSpeciesCount; ++activeSlot) {
            const double speciesThickness = neighborSpecies[activeSlot];
            if (speciesThickness > 0.0) {
                incomingSpeciesScratch[activeSlot] += volumeOverThickness * speciesThickness;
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
    for (std::size_t activeSlot = 0U; activeSlot < activeSpeciesCount; ++activeSlot) {
        const double nextSpeciesThickness = std::max(0.0, selfOldSpecies[activeSlot] * retainScale +
                                                              incomingSpeciesScratch[activeSlot] * inverseCellArea);
        selfNextSpecies[activeSlot] = nextSpeciesThickness;
        updatedThicknessMeters += nextSpeciesThickness;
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

    const bool nowMobile =
        updatedThicknessMeters > 1.0e-6 && cooledTemperature > targetRheology.lockupTemperatureKelvin;
    nextBuffers.isMobile[cellIndex] = nowMobile ? 1U : 0U;
    return nowMobile;
}

template <std::size_t FixedSpeciesCount>
[[nodiscard]] SurfaceFluidGatherChunkSummary gatherAndCoolDenseLoop(
    std::uint32_t beginCell, std::uint32_t endCell, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile, const double* cellSlotOutflowRates,
    const SurfaceFluidDonorScalarState* donorScalars, double exposedCrustFraction, double substepSeconds,
    double* speciesScratchPointer, SurfaceFluidNextStateBuffers& nextBuffers, std::uint8_t* isActiveOut) noexcept {
    SurfaceFluidGatherChunkSummary summary{};
    const std::size_t runtimeSpeciesCount = workspace.activeSpeciesCount;
    for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
        if (gatherAndCoolCell<FixedSpeciesCount>(
                cellIndex, isMobile[cellIndex] != 0U, geometry, workspace, runtimeSpeciesCount, cellSlotOutflowRates,
                donorScalars, exposedCrustFraction, substepSeconds, speciesScratchPointer, nextBuffers, isActiveOut)) {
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
    const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile, const double* cellSlotOutflowRates,
    const SurfaceFluidDonorScalarState* donorScalars, double exposedCrustFraction, double substepSeconds,
    double* speciesScratchPointer, SurfaceFluidNextStateBuffers& nextBuffers, std::uint8_t* isActiveOut) noexcept {
    SurfaceFluidGatherChunkSummary summary{};
    const std::size_t runtimeSpeciesCount = workspace.activeSpeciesCount;
    for (const std::uint32_t cellIndex : cellIndices) {
        if (gatherAndCoolCell<FixedSpeciesCount>(
                cellIndex, isMobile[cellIndex] != 0U, geometry, workspace, runtimeSpeciesCount, cellSlotOutflowRates,
                donorScalars, exposedCrustFraction, substepSeconds, speciesScratchPointer, nextBuffers, isActiveOut)) {
            ++summary.mobileCellCount;
            summary.maximumMobileThicknessMeters =
                std::max(summary.maximumMobileThicknessMeters, nextBuffers.thicknessMeters[cellIndex]);
        }
    }
    return summary;
}

} // namespace

double evaluateDenseOutflowRange(std::uint32_t beginCell, std::uint32_t endCell,
                                 const SurfaceFluidTransportGeometry& geometry,
                                 const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile,
                                 double remainingDurationSeconds, double significantCoolingThicknessFloor,
                                 double exposedCrustFraction, double* cellSlotOutflowRates,
                                 double* outflowRates) noexcept {
    double localMinimumSubstep = remainingDurationSeconds;
    for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
        if (isMobile[cellIndex] != 0U) {
            evaluateCellOutflow(cellIndex, geometry, workspace, significantCoolingThicknessFloor, exposedCrustFraction,
                                cellSlotOutflowRates, outflowRates, localMinimumSubstep);
        } else {
            outflowRates[cellIndex] = 0.0;
        }
    }
    return localMinimumSubstep;
}

double evaluateSparseOutflowRange(std::span<const std::uint32_t> cellIndices,
                                  const SurfaceFluidTransportGeometry& geometry,
                                  const SurfaceFluidTransportWorkspace& workspace, double remainingDurationSeconds,
                                  double significantCoolingThicknessFloor, double exposedCrustFraction,
                                  double* cellSlotOutflowRates, double* outflowRates) noexcept {
    double localMinimumSubstep = remainingDurationSeconds;
    for (const std::uint32_t cellIndex : cellIndices) {
        evaluateCellOutflow(cellIndex, geometry, workspace, significantCoolingThicknessFloor, exposedCrustFraction,
                            cellSlotOutflowRates, outflowRates, localMinimumSubstep);
    }
    return localMinimumSubstep;
}

void computeDenseDonorScaleRange(std::uint32_t beginCell, std::uint32_t endCell,
                                 const SurfaceFluidTransportGeometry& geometry,
                                 const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile,
                                 const double* outflowRates, double substepSeconds,
                                 SurfaceFluidDonorScalarState* donorScalarsOut) noexcept {
    for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
        if (isMobile[cellIndex] != 0U) {
            populateDonorScalarState(cellIndex, geometry, workspace, outflowRates, substepSeconds, donorScalarsOut);
        } else {
            donorScalarsOut[cellIndex].scaledSubstepFactor = 0.0;
        }
    }
}

void computeSparseDonorScaleRange(std::span<const std::uint32_t> cellIndices,
                                  const SurfaceFluidTransportGeometry& geometry,
                                  const SurfaceFluidTransportWorkspace& workspace, const double* outflowRates,
                                  double substepSeconds, SurfaceFluidDonorScalarState* donorScalarsOut) noexcept {
    for (const std::uint32_t cellIndex : cellIndices) {
        populateDonorScalarState(cellIndex, geometry, workspace, outflowRates, substepSeconds, donorScalarsOut);
    }
}

SurfaceFluidGatherChunkSummary gatherAndCoolDenseRange(
    std::uint32_t beginCell, std::uint32_t endCell, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile, const double* cellSlotOutflowRates,
    const SurfaceFluidDonorScalarState* donorScalars, double exposedCrustFraction, double substepSeconds,
    SurfaceFluidNextStateBuffers& nextBuffers, std::uint8_t* isActiveOut) {
    const std::size_t activeSpeciesCount = workspace.activeSpeciesCount;
    std::array<double, maximumIndexedSpeciesKey> stackSpeciesScratch{};
    std::vector<double> overflowSpeciesScratch;
    double* speciesScratchPointer = stackSpeciesScratch.data();
    if (activeSpeciesCount > stackSpeciesScratch.size()) {
        overflowSpeciesScratch.resize(activeSpeciesCount, 0.0);
        speciesScratchPointer = overflowSpeciesScratch.data();
    }
    switch (activeSpeciesCount) {
    case 1U:
        return gatherAndCoolDenseLoop<1U>(beginCell, endCell, geometry, workspace, isMobile, cellSlotOutflowRates,
                                          donorScalars, exposedCrustFraction, substepSeconds, speciesScratchPointer,
                                          nextBuffers, isActiveOut);
    case 2U:
        return gatherAndCoolDenseLoop<2U>(beginCell, endCell, geometry, workspace, isMobile, cellSlotOutflowRates,
                                          donorScalars, exposedCrustFraction, substepSeconds, speciesScratchPointer,
                                          nextBuffers, isActiveOut);
    case 3U:
        return gatherAndCoolDenseLoop<3U>(beginCell, endCell, geometry, workspace, isMobile, cellSlotOutflowRates,
                                          donorScalars, exposedCrustFraction, substepSeconds, speciesScratchPointer,
                                          nextBuffers, isActiveOut);
    default:
        return gatherAndCoolDenseLoop<0U>(beginCell, endCell, geometry, workspace, isMobile, cellSlotOutflowRates,
                                          donorScalars, exposedCrustFraction, substepSeconds, speciesScratchPointer,
                                          nextBuffers, isActiveOut);
    }
}

SurfaceFluidGatherChunkSummary gatherAndCoolSparseRange(
    std::span<const std::uint32_t> cellIndices, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidTransportWorkspace& workspace, const std::uint8_t* isMobile, const double* cellSlotOutflowRates,
    const SurfaceFluidDonorScalarState* donorScalars, double exposedCrustFraction, double substepSeconds,
    SurfaceFluidNextStateBuffers& nextBuffers, std::uint8_t* isActiveOut) {
    const std::size_t activeSpeciesCount = workspace.activeSpeciesCount;
    std::array<double, maximumIndexedSpeciesKey> stackSpeciesScratch{};
    std::vector<double> overflowSpeciesScratch;
    double* speciesScratchPointer = stackSpeciesScratch.data();
    if (activeSpeciesCount > stackSpeciesScratch.size()) {
        overflowSpeciesScratch.resize(activeSpeciesCount, 0.0);
        speciesScratchPointer = overflowSpeciesScratch.data();
    }
    switch (activeSpeciesCount) {
    case 1U:
        return gatherAndCoolSparseLoop<1U>(cellIndices, geometry, workspace, isMobile, cellSlotOutflowRates,
                                           donorScalars, exposedCrustFraction, substepSeconds, speciesScratchPointer,
                                           nextBuffers, isActiveOut);
    case 2U:
        return gatherAndCoolSparseLoop<2U>(cellIndices, geometry, workspace, isMobile, cellSlotOutflowRates,
                                           donorScalars, exposedCrustFraction, substepSeconds, speciesScratchPointer,
                                           nextBuffers, isActiveOut);
    case 3U:
        return gatherAndCoolSparseLoop<3U>(cellIndices, geometry, workspace, isMobile, cellSlotOutflowRates,
                                           donorScalars, exposedCrustFraction, substepSeconds, speciesScratchPointer,
                                           nextBuffers, isActiveOut);
    default:
        return gatherAndCoolSparseLoop<0U>(cellIndices, geometry, workspace, isMobile, cellSlotOutflowRates,
                                           donorScalars, exposedCrustFraction, substepSeconds, speciesScratchPointer,
                                           nextBuffers, isActiveOut);
    }
}

} // namespace derivean::simulation::crustalSurface
