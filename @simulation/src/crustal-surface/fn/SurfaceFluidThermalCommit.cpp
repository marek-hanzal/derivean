#include "crustal-surface/fn/SurfaceFluidThermalCommit.hpp"

#include "crustal-surface/fn/DistributeBuoyantFluidByPermeability.hpp"
#include "crustal-surface/fn/EvolveSurfaceFluidTransport.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double maximumConductiveCoolingSkinThicknessMeters = 5.0;

} // namespace

double resolveSurfaceFluidSpreadDurationSeconds(const SurfaceFluidSourceRecord& record,
                                                double stepDurationSeconds) noexcept {
    if (record.remainingCoolingDurationSeconds.has_value()) {
        return std::max(*record.remainingCoolingDurationSeconds, 0.0);
    }
    if (record.timingMode == SurfaceFluidSourceTimingMode::continuousIntervalFlux) {
        return 0.5 * std::max(stepDurationSeconds, 0.0);
    }
    return std::max(stepDurationSeconds, 0.0);
}

SurfaceFluidRheologyParameters buildSurfaceFluidRecordRheology(const SurfaceFluidSourceRecord& record,
                                                               double lockupFraction) noexcept {
    SurfaceFluidRheologyParameters rheology{};
    rheology.solidusTemperatureKelvin = std::max(record.solidusTemperatureKelvin, 1.0);
    rheology.liquidusTemperatureKelvin = std::max(record.liquidusTemperatureKelvin, rheology.solidusTemperatureKelvin);
    rheology.lockupCrystalFraction = lockupFraction;
    rheology.fluidDensityKilogramsPerCubicMeter = std::max(record.fluidDensityKilogramsPerCubicMeter, 1.0);
    rheology.logLiquidViscosity = std::log(std::max(record.liquidViscosityPascalSeconds, 1.0e-6));
    rheology.specificHeatJoulesPerKilogramKelvin = std::max(record.specificHeatCapacityJoulesPerKilogramKelvin, 100.0);
    rheology.latentHeatOfFusionJoulesPerKilogram = std::max(record.latentHeatOfFusionJoulesPerKilogram, 0.0);
    rheology.thermalEmissivity = std::clamp(record.thermalEmissivity, 0.1, 1.0);
    finalizeSurfaceFluidRheology(rheology);
    return rheology;
}

std::uint32_t resolveSourceRefractorySpecies(
    const SurfaceFluidSourceRecord& record, const SpeciesPropertyLookup& lookup,
    std::array<SurfaceFluidSpeciesComponent, maximumSurfaceFluidSpeciesCount>& resolvedOut) noexcept {
    std::uint32_t count = 0U;
    double fractionSum = 0.0;
    const std::uint32_t declaredCount =
        std::min<std::uint32_t>(record.refractorySpeciesCount, maximumSurfaceFluidSpeciesCount);
    for (std::uint32_t index = 0U; index < declaredCount; ++index) {
        const auto& component = record.refractorySpecies[index];
        if (component.speciesKey == 0U || !(component.volumeFraction > 0.0) ||
            !std::isfinite(component.volumeFraction)) {
            continue;
        }
        bool merged = false;
        for (std::uint32_t existing = 0U; existing < count; ++existing) {
            if (resolvedOut[existing].speciesKey == component.speciesKey) {
                resolvedOut[existing].volumeFraction += component.volumeFraction;
                merged = true;
                break;
            }
        }
        if (!merged) {
            resolvedOut[count++] = component;
        }
        fractionSum += component.volumeFraction;
    }

    if (count > 0U && fractionSum > 0.0) {
        std::sort(resolvedOut.begin(), resolvedOut.begin() + count,
                  [](const SurfaceFluidSpeciesComponent& left, const SurfaceFluidSpeciesComponent& right) noexcept {
                      return left.speciesKey < right.speciesKey;
                  });
        for (std::uint32_t index = 0U; index < count; ++index) {
            resolvedOut[index].volumeFraction /= fractionSum;
        }
        return count;
    }

    const std::uint8_t fallbackKey =
        record.dominantFluidComponent > 0U
            ? static_cast<std::uint8_t>(std::min<std::uint32_t>(record.dominantFluidComponent, 255U))
            : (lookup.defaultMantleSpeciesKey > 0U ? lookup.defaultMantleSpeciesKey : static_cast<std::uint8_t>(1U));
    resolvedOut[0] = SurfaceFluidSpeciesComponent{.speciesKey = fallbackKey, .volumeFraction = 1.0};
    return 1U;
}

void commitDepositedSurfaceFluidCell(const SurfaceFluidRheologyParameters& rheology,
                                     std::span<const SpeciesThicknessContribution> speciesContributions,
                                     std::uint32_t cellIndex, double depositedThickness,
                                     double initialFluidTemperatureKelvin, double stepDurationSeconds,
                                     CrustalSurfaceState& stateInOut,
                                     std::vector<StratigraphyCellSpeciesUpdate>& capUpdatesOut,
                                     std::uint32_t knownCapInventorySlot, bool useKnownCapSlot) {
    const double priorTotalCrustalThicknessMeters = computeCellTotalCrustalThicknessMeters(stateInOut, cellIndex);
    stateInOut.emplacedSurfaceFluidThicknessMeters[cellIndex] += static_cast<float>(depositedThickness);
    const double existingCap =
        std::max(static_cast<double>(stateInOut.layerThicknessMeters[surfaceCapLayerIndex][cellIndex]), 0.0);
    mixLayerMultiSpeciesCompositionIntoBuffer(stateInOut, surfaceCapLayerIndex, cellIndex, existingCap,
                                              speciesContributions, capUpdatesOut, knownCapInventorySlot,
                                              useKnownCapSlot);
    if (depositedThickness > 0.0 && cellIndex < stateInOut.plasticDamage.size()) {
        const double thermalLithosphereMeters =
            cellIndex < stateInOut.thermalLithosphereThicknessMeters.size()
                ? std::max(static_cast<double>(stateInOut.thermalLithosphereThicknessMeters[cellIndex]), 0.0)
                : 0.0;
        const double keelThicknessMeters =
            cellIndex < stateInOut.depletedMantleKeelThicknessMeters.size()
                ? std::max(static_cast<double>(stateInOut.depletedMantleKeelThicknessMeters[cellIndex]), 0.0)
                : 0.0;
        const double mechanicalLithosphereMeters =
            std::max(thermalLithosphereMeters + keelThicknessMeters, priorTotalCrustalThicknessMeters);
        const double annealedDamage = annealDamageFromNewIntactCrustalEmplacement(
            static_cast<double>(stateInOut.plasticDamage[cellIndex]), mechanicalLithosphereMeters, depositedThickness);
        stateInOut.plasticDamage[cellIndex] = static_cast<float>(annealedDamage);
    }

    if (stepDurationSeconds > 0.0) {
        const double ambientSkin =
            std::max(static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[cellIndex]), 1.0);
        const double excessTemperature = std::max(initialFluidTemperatureKelvin - ambientSkin, 0.0);
        const double sourceLiquidFraction = computeFluidLiquidFraction(
            initialFluidTemperatureKelvin, rheology.solidusTemperatureKelvin, rheology.liquidusTemperatureKelvin);
        const double ambientLiquidFraction = computeFluidLiquidFraction(ambientSkin, rheology.solidusTemperatureKelvin,
                                                                        rheology.liquidusTemperatureKelvin);
        const double solidifiedFraction = std::max(sourceLiquidFraction - ambientLiquidFraction, 0.0);
        const double specificEnthalpyRelease = rheology.specificHeatJoulesPerKilogramKelvin * excessTemperature +
                                               rheology.latentHeatOfFusionJoulesPerKilogram * solidifiedFraction;
        const double deliveredHeatFlux =
            (depositedThickness * rheology.fluidDensityKilogramsPerCubicMeter * specificEnthalpyRelease) /
            stepDurationSeconds;
        const double blackbodyCeilingFlux =
            rheology.thermalEmissivity * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
            std::max(0.0,
                     computeFourthPowerValue(initialFluidTemperatureKelvin) - computeFourthPowerValue(ambientSkin));
        const double realizedHeatFlux = std::min(deliveredHeatFlux, blackbodyCeilingFlux);
        if (realizedHeatFlux > 0.0) {
            stateInOut.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex] += static_cast<float>(realizedHeatFlux);
        }
    }
}

void decayResidualSurfaceFluidHeatFlux(const SpeciesPropertyLookup& lookup, double stepDurationSeconds,
                                       CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue) noexcept {
    if (!(stepDurationSeconds > 0.0)) {
        return;
    }
    const std::uint32_t cellCount = stateInOut.cellCount;
    const auto& capInventory = stateInOut.layerMultiSpeciesInventories[surfaceCapLayerIndex];
    const auto& capCells = capInventory.cellIndices;
    constexpr std::uint32_t chunkSize = 4096U;
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(cellCount) + chunkSize - 1U) / chunkSize);

    const auto decayChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * chunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + chunkSize, cellCount));
        std::size_t capCursor =
            capCells.empty()
                ? 0U
                : static_cast<std::size_t>(std::ranges::lower_bound(capCells, beginCell) - capCells.begin());

        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double priorFlux =
                std::max(static_cast<double>(stateInOut.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex]), 0.0);
            if (!(priorFlux > 0.0)) {
                stateInOut.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex] = 0.0F;
                continue;
            }
            const double emplacedThickness =
                std::max(static_cast<double>(stateInOut.emplacedSurfaceFluidThicknessMeters[cellIndex]), 0.0);
            const double surfaceCapThickness =
                std::max(static_cast<double>(stateInOut.layerThicknessMeters[surfaceCapLayerIndex][cellIndex]), 0.0);
            const double physicalFluidThickness = emplacedThickness > 0.0 ? emplacedThickness : surfaceCapThickness;
            if (!(physicalFluidThickness > 0.0)) {
                stateInOut.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex] = 0.0F;
                continue;
            }
            while (capCursor < capCells.size() && capCells[capCursor] < cellIndex) {
                ++capCursor;
            }
            const std::uint32_t capSlot = (capCursor < capCells.size() && capCells[capCursor] == cellIndex)
                                              ? static_cast<std::uint32_t>(capCursor)
                                              : invalidStratigraphyInventorySlot;
            const double ambientSkin =
                std::max(static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[cellIndex]), 100.0);
            const double effectiveSkinThickness =
                std::min(physicalFluidThickness, maximumConductiveCoolingSkinThicknessMeters);
            const SurfaceLayerThermalProperties thermalProperties = computeLayerThermalPropertiesWithSlot(
                stateInOut, lookup, surfaceCapLayerIndex, cellIndex, capSlot, true);
            const double linearizedRadiation = 4.0 * thermalProperties.thermalEmissivity *
                                               material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                                               ambientSkin * ambientSkin * ambientSkin;
            const double coolingTimescaleSeconds =
                (thermalProperties.volumetricHeatCapacityJoulesPerCubicMeterKelvin * effectiveSkinThickness) /
                std::max(linearizedRadiation, 1.0e-6);
            const double retainedFlux =
                priorFlux * std::exp(-std::min(stepDurationSeconds / coolingTimescaleSeconds, 60.0));
            stateInOut.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex] =
                retainedFlux > 1.0e-6 ? static_cast<float>(retainedFlux) : 0.0F;
        }
    };

    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, decayChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            decayChunk(chunkIndex);
        }
    }
}

} // namespace derivean::simulation::crustalSurface
