// Cohesive planetary cooling-regime classifier (342 lines): fuses five full-planet magma-ocean, fluid-lid, thin-lid,
// cooling-timescale, and atmosphere-activity scans into one parallel deterministic chunked reduction (1T == NT).
#include "planet-evolution/fn/EvaluatePlanetCoolingRegime.hpp"

#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::planetEvolution::detail {
namespace {

struct CoolingRegimeChunkReduction {
    double weightedTemperature = 0.0;
    double weightedMantleTemperature = 0.0;
    double weightedSolidAngle = 0.0;
    double minimumCrustMassPerArea = 1.0e30;
    double minimumMantleMassPerArea = 1.0e30;
    std::uint32_t fluidLidCount = 0U;
    std::uint32_t thinLidCount = 0U;
    std::uint8_t allZeroCompetence = 1U;
    std::uint8_t allDeepMolten = 1U;
    std::uint8_t anyHotSilicateSurface = 0U;
    std::uint8_t anySurfaceWaterOrHotCrust = 0U;
};

[[nodiscard]] CrustCoolingTimescales finalizeCrustCoolingTimescales(
    const planetColumns::PlanetColumns& columns, double weightedTemperature, double weightedMantleTemperature,
    double weightedSolidAngle, double minimumCrustMassPerArea, double minimumMantleMassPerArea) noexcept {
    CrustCoolingTimescales timescales{};
    const double meanSurfaceTemperature =
        weightedSolidAngle > 0.0 ? std::max(weightedTemperature / weightedSolidAngle, 200.0) : 1400.0;
    const double meanMantleTemperature =
        weightedSolidAngle > 0.0 ? std::max(weightedMantleTemperature / weightedSolidAngle, 1400.0) : 1900.0;
    const double blanketing = (columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0)
                                  ? std::max(columns.atmosphere.greenhouseBlanketingFactor, 1.0)
                                  : 1.0;
    constexpr double referenceEmissivity = 0.94;
    constexpr double stefanBoltzmann = 5.670374419e-8;
    const double temperatureFourth =
        meanSurfaceTemperature * meanSurfaceTemperature * meanSurfaceTemperature * meanSurfaceTemperature;
    const double radiativeFluxWattsPerSquareMeter =
        std::max((referenceEmissivity * stefanBoltzmann * temperatureFourth) / blanketing, 100.0);
    const double effectiveMinimumCrustMassPerArea = std::max(minimumCrustMassPerArea, 1.0e5);
    const double crustBandEnthalpyPerSquareMeter =
        effectiveMinimumCrustMassPerArea * (0.15 * planetColumns::basaltLatentHeatOfFusionJoulesPerKilogram +
                                            30.0 * planetColumns::basaltSpecificHeatCapacityJoulesPerKilogramKelvin);
    const auto& mantlePhase = planetColumns::upperMantlePhaseProperties();
    const double mantleLiquidFraction = planetColumns::mantleLiquidFractionFromTemperature(meanMantleTemperature);
    const double mantleMobility = columnThermal::smoothMeltMobilityFactor(mantleLiquidFraction);
    const double mantleBandEnthalpyPerSquareMeter =
        mantleMobility * std::max(minimumMantleMassPerArea, 1.0e6) *
        (0.05 * mantlePhase.latentHeatJoulesPerKilogram + 25.0 * mantlePhase.specificHeatJoulesPerKilogramKelvin);
    constexpr double silicateQuenchTemperatureDropKelvin = 20.0;
    const double rawSilicateQuenchSeconds =
        (effectiveMinimumCrustMassPerArea * planetColumns::basaltSpecificHeatCapacityJoulesPerKilogramKelvin *
         silicateQuenchTemperatureDropKelvin) /
        radiativeFluxWattsPerSquareMeter;
    timescales.crustAndMantleLockUpSeconds =
        (crustBandEnthalpyPerSquareMeter + mantleBandEnthalpyPerSquareMeter) / radiativeFluxWattsPerSquareMeter;
    timescales.silicateRadiativeQuenchSeconds =
        std::clamp(rawSilicateQuenchSeconds, 60.0, 1000.0 * chronology::secondsPerJulianYear);
    timescales.meanSurfaceTemperatureKelvin = meanSurfaceTemperature;
    return timescales;
}

} // namespace

PlanetCoolingRegimeSummary evaluatePlanetCoolingRegimeSummary(const planetColumns::PlanetColumns& columns,
                                                              core::WorkQueue* workQueue) {
    PlanetCoolingRegimeSummary summary{};
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U || !columns.grid) {
        return summary;
    }
    const auto& grid = *columns.grid;
    const bool atmosphereHasGlobalVolatiles =
        columns.parameters.enableAtmosphere && (columns.atmosphere.totalAtmosphericGasMassKilograms() > 0.0 ||
                                                columns.atmosphere.totalPlanetaryVolatileMassKilograms() > 0.0);
    const bool needAtmosphereColumnScan = columns.parameters.enableAtmosphere && !atmosphereHasGlobalVolatiles;

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<CoolingRegimeChunkReduction> chunkBuffer(chunkCount);
    CoolingRegimeChunkReduction* chunkResults = chunkBuffer.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum weightedTemperatureSum{};
            world::CompensatedSum weightedMantleTemperatureSum{};
            world::CompensatedSum weightedSolidAngleSum{};
            double minimumCrustMassPerArea = 1.0e30;
            double minimumMantleMassPerArea = 1.0e30;
            std::uint32_t fluidLidCount = 0U;
            std::uint32_t thinLidCount = 0U;
            std::uint8_t allZeroCompetence = 1U;
            std::uint8_t allDeepMolten = 1U;
            std::uint8_t anyHotSilicateSurface = 0U;
            std::uint8_t anySurfaceWaterOrHotCrust = 0U;

            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(index);
                const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
                const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
                const double surfaceLiquid = columns.surfaceLiquidFraction[columnIndex];
                const double lithosphereThickness = columns.lithosphereThicknessMeters[columnIndex];
                world::accumulate(weightedTemperatureSum, solidAngle * surfaceTemperature);
                world::accumulate(weightedMantleTemperatureSum,
                                  solidAngle * columns.mantleTemperatureKelvin[columnIndex]);
                world::accumulate(weightedSolidAngleSum, solidAngle);

                const double inverseArea = 1.0 / std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                const double crustMassPerArea =
                    (columns.basaltMassKilograms[columnIndex] + columns.felsicMassKilograms[columnIndex] +
                     columns.surfaceIronMassKilograms[columnIndex]) *
                    inverseArea;
                const double mantleMassPerArea = columns.mantleMassKilograms[columnIndex] * inverseArea;
                minimumCrustMassPerArea = std::min(minimumCrustMassPerArea, crustMassPerArea);
                minimumMantleMassPerArea = std::min(minimumMantleMassPerArea, mantleMassPerArea);

                const double accessibleMeltFraction = planetColumns::computeSurfaceAccessibleCrustMeltFraction(
                    surfaceTemperature, surfaceLiquid, lithosphereThickness);
                if (accessibleMeltFraction < zeroCompetenceSafetyMeltThreshold) {
                    allZeroCompetence = 0U;
                    allDeepMolten = 0U;
                } else if (accessibleMeltFraction < zeroCompetenceHighMeltThreshold) {
                    allDeepMolten = 0U;
                }
                if (surfaceTemperature > hotSilicateRockRainTemperatureThresholdKelvin) {
                    anyHotSilicateSurface = 1U;
                }
                if (planetColumns::hasSurfaceAccessibleFluidLidMelt(surfaceTemperature, surfaceLiquid,
                                                                    lithosphereThickness) &&
                    columnImpacts::computeColumnSolidCrustCompetence(columns, columnIndex) < 0.99) {
                    ++fluidLidCount;
                }
                if (lithosphereThickness < 2000.0 || planetColumns::hasSurfaceAccessiblePercolatingMelt(
                                                         surfaceTemperature, surfaceLiquid, lithosphereThickness)) {
                    ++thinLidCount;
                }
                if (needAtmosphereColumnScan &&
                    (columns.waterMassKilograms[columnIndex] > 0.0 ||
                     surfaceTemperature > hotSilicateRockRainTemperatureThresholdKelvin ||
                     columns.crustTemperatureKelvin[columnIndex] > hotSilicateRockRainTemperatureThresholdKelvin)) {
                    anySurfaceWaterOrHotCrust = 1U;
                }
            }

            chunkResults[chunkIndex] = CoolingRegimeChunkReduction{
                .weightedTemperature = world::combined(weightedTemperatureSum),
                .weightedMantleTemperature = world::combined(weightedMantleTemperatureSum),
                .weightedSolidAngle = world::combined(weightedSolidAngleSum),
                .minimumCrustMassPerArea = minimumCrustMassPerArea,
                .minimumMantleMassPerArea = minimumMantleMassPerArea,
                .fluidLidCount = fluidLidCount,
                .thinLidCount = thinLidCount,
                .allZeroCompetence = allZeroCompetence,
                .allDeepMolten = allDeepMolten,
                .anyHotSilicateSurface = anyHotSilicateSurface,
                .anySurfaceWaterOrHotCrust = anySurfaceWaterOrHotCrust,
            };
        });

    world::CompensatedSum weightedTemperatureSum{};
    world::CompensatedSum weightedMantleTemperatureSum{};
    world::CompensatedSum weightedSolidAngleSum{};
    double minimumCrustMassPerArea = 1.0e30;
    double minimumMantleMassPerArea = 1.0e30;
    std::uint32_t fluidLidCount = 0U;
    std::uint32_t thinLidCount = 0U;
    std::uint8_t allZeroCompetence = 1U;
    std::uint8_t allDeepMolten = 1U;
    std::uint8_t anyHotSilicateSurface = 0U;
    std::uint8_t anySurfaceWaterOrHotCrust = 0U;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        const auto& chunk = chunkResults[chunkIndex];
        world::accumulate(weightedTemperatureSum, chunk.weightedTemperature);
        world::accumulate(weightedMantleTemperatureSum, chunk.weightedMantleTemperature);
        world::accumulate(weightedSolidAngleSum, chunk.weightedSolidAngle);
        minimumCrustMassPerArea = std::min(minimumCrustMassPerArea, chunk.minimumCrustMassPerArea);
        minimumMantleMassPerArea = std::min(minimumMantleMassPerArea, chunk.minimumMantleMassPerArea);
        fluidLidCount += chunk.fluidLidCount;
        thinLidCount += chunk.thinLidCount;
        allZeroCompetence = static_cast<std::uint8_t>(allZeroCompetence & chunk.allZeroCompetence);
        allDeepMolten = static_cast<std::uint8_t>(allDeepMolten & chunk.allDeepMolten);
        anyHotSilicateSurface = static_cast<std::uint8_t>(anyHotSilicateSurface | chunk.anyHotSilicateSurface);
        anySurfaceWaterOrHotCrust =
            static_cast<std::uint8_t>(anySurfaceWaterOrHotCrust | chunk.anySurfaceWaterOrHotCrust);
    }

    const std::uint32_t thresholdCount = (cellCount + 99U) / 100U;
    summary.coolingTimescales = finalizeCrustCoolingTimescales(
        columns, world::combined(weightedTemperatureSum), world::combined(weightedMantleTemperatureSum),
        world::combined(weightedSolidAngleSum), minimumCrustMassPerArea, minimumMantleMassPerArea);
    summary.moltenStatus = ZeroCompetenceMoltenStatus{
        .allZeroCompetence = (allZeroCompetence != 0U),
        .allDeepMolten = (allDeepMolten != 0U),
        .anyHotSilicateSurface = (anyHotSilicateSurface != 0U),
    };
    summary.hasActiveFluidLid = (fluidLidCount >= thresholdCount);
    summary.requiresThinLidSubwindowing = (thinLidCount >= thresholdCount);
    summary.hasActiveAtmospherePath =
        columns.parameters.enableAtmosphere && (atmosphereHasGlobalVolatiles || anySurfaceWaterOrHotCrust != 0U);
    return summary;
}

CrustCoolingTimescales estimateCrustCoolingTimescales(const planetColumns::PlanetColumns& columns,
                                                      core::WorkQueue* workQueue) {
    return evaluatePlanetCoolingRegimeSummary(columns, workQueue).coolingTimescales;
}

ZeroCompetenceMoltenStatus inspectZeroCompetenceMagmaOcean(const planetColumns::PlanetColumns& columns) {
    return evaluatePlanetCoolingRegimeSummary(columns, nullptr).moltenStatus;
}

bool hasActiveFluidLidSolidification(const planetColumns::PlanetColumns& columns) noexcept {
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U) {
        return false;
    }
    const std::uint32_t thresholdCount = (cellCount + 99U) / 100U;
    std::uint32_t fluidLidCount = 0U;
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        if (planetColumns::hasSurfaceAccessibleFluidLidMelt(columns.surfaceTemperatureKelvin[columnIndex],
                                                            columns.surfaceLiquidFraction[columnIndex],
                                                            columns.lithosphereThicknessMeters[columnIndex]) &&
            columnImpacts::computeColumnSolidCrustCompetence(columns, columnIndex) < 0.99) {
            if (++fluidLidCount >= thresholdCount) {
                return true;
            }
        }
    }
    return false;
}

bool requiresThinLithosphereSubwindowing(const planetColumns::PlanetColumns& columns) noexcept {
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U) {
        return false;
    }
    const std::uint32_t thresholdCount = (cellCount + 99U) / 100U;
    std::uint32_t thinLidCount = 0U;
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        if (columns.lithosphereThicknessMeters[columnIndex] < 2000.0 ||
            planetColumns::hasSurfaceAccessiblePercolatingMelt(columns.surfaceTemperatureKelvin[columnIndex],
                                                               columns.surfaceLiquidFraction[columnIndex],
                                                               columns.lithosphereThicknessMeters[columnIndex])) {
            if (++thinLidCount >= thresholdCount) {
                return true;
            }
        }
    }
    return false;
}

bool hasActiveAtmospherePath(const planetColumns::PlanetColumns& columns) noexcept {
    if (!columns.parameters.enableAtmosphere) {
        return false;
    }
    if (columns.atmosphere.totalAtmosphericGasMassKilograms() > 0.0 ||
        columns.atmosphere.totalPlanetaryVolatileMassKilograms() > 0.0) {
        return true;
    }
    const std::uint32_t cellCount = columns.columnCount();
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        if (columns.waterMassKilograms[columnIndex] > 0.0 ||
            columns.surfaceTemperatureKelvin[columnIndex] > hotSilicateRockRainTemperatureThresholdKelvin ||
            columns.crustTemperatureKelvin[columnIndex] > hotSilicateRockRainTemperatureThresholdKelvin) {
            return true;
        }
    }
    return false;
}

time::ExactSeconds computeNextCoupledSubstepEndFromSummary(const planetColumns::PlanetColumns& columns,
                                                           const PlanetCoolingRegimeSummary& regimeSummary,
                                                           const time::ExactSeconds& substepCursor,
                                                           const time::ExactSeconds& intervalEnd) noexcept {
    const time::ExactSeconds remainingInterval = intervalEnd - substepCursor;
    const double remainingSeconds = remainingInterval.toDouble();
    const bool needsRapidAtmosphereSubstep =
        regimeSummary.hasActiveAtmospherePath &&
        (regimeSummary.hasActiveFluidLid || regimeSummary.requiresThinLidSubwindowing ||
         columns.atmosphere.carbonDioxidePartialPressurePascals > 2.0e5) &&
        remainingSeconds > maximumRapidAtmosphereCoupledStepSeconds;
    const double effectiveMaximumSubstepSeconds =
        needsRapidAtmosphereSubstep ? maximumRapidAtmosphereCoupledStepSeconds : maximumCoupledPhysicalStepSeconds;
    const std::uint32_t remainingSubsteps =
        static_cast<std::uint32_t>(std::max(1.0, std::ceil(remainingSeconds / effectiveMaximumSubstepSeconds)));
    return (remainingSubsteps <= 1U)
               ? intervalEnd
               : (substepCursor + time::scaleExactSecondsByFraction(remainingInterval, 1U, remainingSubsteps));
}

time::ExactSeconds computeNextCoupledSubstepEnd(const planetColumns::PlanetColumns& columns,
                                                const time::ExactSeconds& substepCursor,
                                                const time::ExactSeconds& intervalEnd,
                                                bool atmospherePathActiveAtStart) noexcept {
    PlanetCoolingRegimeSummary summary{};
    summary.hasActiveAtmospherePath = atmospherePathActiveAtStart;
    if (atmospherePathActiveAtStart) {
        summary.hasActiveFluidLid = hasActiveFluidLidSolidification(columns);
        if (!summary.hasActiveFluidLid) {
            summary.requiresThinLidSubwindowing = requiresThinLithosphereSubwindowing(columns);
        }
    }
    return computeNextCoupledSubstepEndFromSummary(columns, summary, substepCursor, intervalEnd);
}

bool shouldUseSubwindowedThermalBolidePathFromSummary(const planetColumns::PlanetColumns& columns,
                                                      const PlanetCoolingRegimeSummary& regimeSummary,
                                                      const time::PhysicalInterval& substepInterval) noexcept {
    const bool thinLidLongStep = regimeSummary.requiresThinLidSubwindowing &&
                                 substepInterval.durationSeconds.toDouble() > thinLithosphereSubwindowThresholdSeconds;
    return (columns.parameters.enableBolideBombardment || regimeSummary.hasActiveAtmospherePath) &&
           ((regimeSummary.hasActiveFluidLid && substepInterval.durationSeconds > time::ExactSeconds{1}) ||
            thinLidLongStep);
}

bool shouldUseSubwindowedThermalBolidePath(const planetColumns::PlanetColumns& columns,
                                           const time::PhysicalInterval& substepInterval,
                                           bool atmospherePathActiveAtStart) noexcept {
    if (!columns.parameters.enableBolideBombardment && !atmospherePathActiveAtStart) {
        return false;
    }
    PlanetCoolingRegimeSummary summary{};
    summary.hasActiveAtmospherePath = atmospherePathActiveAtStart;
    summary.hasActiveFluidLid = hasActiveFluidLidSolidification(columns);
    summary.requiresThinLidSubwindowing = requiresThinLithosphereSubwindowing(columns);
    return shouldUseSubwindowedThermalBolidePathFromSummary(columns, summary, substepInterval);
}

} // namespace derivean::simulation::planetEvolution::detail
