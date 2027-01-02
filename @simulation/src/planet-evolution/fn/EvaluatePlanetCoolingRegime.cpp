// Cohesive planetary cooling-regime classifier (463 lines): fuses five full-planet magma-ocean, fluid-lid, thin-lid,
// cooling-timescale, and atmosphere-activity scans into one parallel deterministic chunked reduction (1T == NT).
#include "planet-evolution/fn/EvaluatePlanetCoolingRegime.hpp"

#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"

#include <hwy/highway.h>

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

    const double* solidAngleData = grid.cellSolidAnglesSteradians.data();
    const double* cellAreaData = grid.cellAreasSquareMeters.data();
    const double* surfaceTemperatureData = columns.surfaceTemperatureKelvin.data();
    const double* mantleTemperatureData = columns.mantleTemperatureKelvin.data();
    const double* surfaceLiquidData = columns.surfaceLiquidFraction.data();
    const double* lithosphereData = columns.lithosphereThicknessMeters.data();
    const double* basaltMassData = columns.basaltMassKilograms.data();
    const double* felsicMassData = columns.felsicMassKilograms.data();
    const double* surfaceIronMassData = columns.surfaceIronMassKilograms.data();
    const double* mantleMassData = columns.mantleMassKilograms.data();
    const double* waterMassData = columns.waterMassKilograms.data();
    const double* crustTemperatureData = columns.crustTemperatureKelvin.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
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
            std::size_t index = beginIndex;

            if (laneCount <= 16U) {
                const auto zeroVector = highway::Zero(doubleTag);
                const auto oneVector = highway::Set(doubleTag, 1.0);
                const auto hotRockRainVector = highway::Set(doubleTag, hotSilicateRockRainTemperatureThresholdKelvin);
                const auto fluidLidTemperatureVector =
                    highway::Set(doubleTag, planetColumns::surfaceAccessibleFluidLidTemperatureKelvin);
                const auto fluidLidThicknessVector =
                    highway::Set(doubleTag, planetColumns::surfaceAccessibleFluidLidThicknessMeters);
                const auto basaltSolidusVector = highway::Set(doubleTag, planetColumns::basaltSolidusTemperatureKelvin);
                const auto thinLidVector = highway::Set(doubleTag, 2000.0);
                const auto percolationThresholdVector =
                    highway::Set(doubleTag, planetColumns::crustMeltPercolationThreshold);
                const auto zeroCompetenceSafetyVector = highway::Set(doubleTag, zeroCompetenceSafetyMeltThreshold);
                const auto zeroCompetenceHighVector = highway::Set(doubleTag, zeroCompetenceHighMeltThreshold);

                planetColumns::HighwayCompensatedAccumulator weightedTemperatureAccumulator(doubleTag);
                planetColumns::HighwayCompensatedAccumulator weightedMantleTemperatureAccumulator(doubleTag);
                planetColumns::HighwayCompensatedAccumulator weightedSolidAngleAccumulator(doubleTag);
                auto minimumCrustVector = highway::Set(doubleTag, 1.0e30);
                auto minimumMantleVector = highway::Set(doubleTag, 1.0e30);

                for (; index + laneCount <= endIndex; index += laneCount) {
                    const auto solidAngleVector = highway::LoadU(doubleTag, solidAngleData + index);
                    const auto surfaceTemperatureVector = highway::LoadU(doubleTag, surfaceTemperatureData + index);
                    const auto mantleTemperatureVector = highway::LoadU(doubleTag, mantleTemperatureData + index);
                    const auto surfaceLiquidVector = highway::LoadU(doubleTag, surfaceLiquidData + index);
                    const auto lithosphereVector = highway::LoadU(doubleTag, lithosphereData + index);
                    weightedTemperatureAccumulator.accumulate(highway::Mul(solidAngleVector, surfaceTemperatureVector));
                    weightedMantleTemperatureAccumulator.accumulate(
                        highway::Mul(solidAngleVector, mantleTemperatureVector));
                    weightedSolidAngleAccumulator.accumulate(solidAngleVector);

                    const auto inverseAreaVector = highway::Div(
                        oneVector, highway::Max(highway::LoadU(doubleTag, cellAreaData + index), oneVector));
                    const auto crustMassVector =
                        highway::Add(highway::Add(highway::LoadU(doubleTag, basaltMassData + index),
                                                  highway::LoadU(doubleTag, felsicMassData + index)),
                                     highway::LoadU(doubleTag, surfaceIronMassData + index));
                    minimumCrustVector =
                        highway::Min(minimumCrustVector, highway::Mul(crustMassVector, inverseAreaVector));
                    minimumMantleVector = highway::Min(
                        minimumMantleVector,
                        highway::Mul(highway::LoadU(doubleTag, mantleMassData + index), inverseAreaVector));

                    const auto accessibleMask =
                        highway::Or(highway::Gt(surfaceTemperatureVector, fluidLidTemperatureVector),
                                    highway::Lt(lithosphereVector, fluidLidThicknessVector));
                    const auto finiteAccessibleMask =
                        highway::And(accessibleMask, highway::And(highway::IsFinite(surfaceTemperatureVector),
                                                                  highway::And(highway::IsFinite(surfaceLiquidVector),
                                                                               highway::IsFinite(lithosphereVector))));
                    const auto accessibleMeltVector = highway::IfThenElseZero(
                        finiteAccessibleMask, highway::Clamp(surfaceLiquidVector, zeroVector, oneVector));
                    if (!highway::AllFalse(doubleTag, highway::Lt(accessibleMeltVector, zeroCompetenceSafetyVector))) {
                        allZeroCompetence = 0U;
                        allDeepMolten = 0U;
                    } else if (!highway::AllFalse(doubleTag,
                                                  highway::Lt(accessibleMeltVector, zeroCompetenceHighVector))) {
                        allDeepMolten = 0U;
                    }
                    if (!highway::AllFalse(doubleTag, highway::Gt(surfaceTemperatureVector, hotRockRainVector))) {
                        anyHotSilicateSurface = 1U;
                    }
                    const auto percolatingMeltMask =
                        highway::And(accessibleMask, highway::Gt(surfaceLiquidVector, percolationThresholdVector));
                    const auto thinLidMask =
                        highway::Or(highway::Lt(lithosphereVector, thinLidVector), percolatingMeltMask);
                    thinLidCount += static_cast<std::uint32_t>(highway::CountTrue(doubleTag, thinLidMask));

                    const auto candidateFluidLidMask =
                        highway::Or(highway::Gt(surfaceTemperatureVector, basaltSolidusVector),
                                    highway::And(accessibleMask, highway::Gt(surfaceLiquidVector, zeroVector)));
                    if (!highway::AllFalse(doubleTag, candidateFluidLidMask)) {
                        for (std::size_t lane = 0U; lane < laneCount; ++lane) {
                            const std::uint32_t columnIndex = static_cast<std::uint32_t>(index + lane);
                            if (planetColumns::hasSurfaceAccessibleFluidLidMelt(surfaceTemperatureData[columnIndex],
                                                                                surfaceLiquidData[columnIndex],
                                                                                lithosphereData[columnIndex]) &&
                                columnImpacts::computeColumnSolidCrustCompetence(columns, columnIndex) < 0.99) {
                                ++fluidLidCount;
                            }
                        }
                    }
                    if (needAtmosphereColumnScan && anySurfaceWaterOrHotCrust == 0U) {
                        const auto activeAtmosphereMask =
                            highway::Or(highway::Gt(highway::LoadU(doubleTag, waterMassData + index), zeroVector),
                                        highway::Or(highway::Gt(surfaceTemperatureVector, hotRockRainVector),
                                                    highway::Gt(highway::LoadU(doubleTag, crustTemperatureData + index),
                                                                hotRockRainVector)));
                        if (!highway::AllFalse(doubleTag, activeAtmosphereMask)) {
                            anySurfaceWaterOrHotCrust = 1U;
                        }
                    }
                }
                weightedTemperatureAccumulator.flushInto(weightedTemperatureSum);
                weightedMantleTemperatureAccumulator.flushInto(weightedMantleTemperatureSum);
                weightedSolidAngleAccumulator.flushInto(weightedSolidAngleSum);
                minimumCrustMassPerArea =
                    std::min(minimumCrustMassPerArea, highway::ReduceMin(doubleTag, minimumCrustVector));
                minimumMantleMassPerArea =
                    std::min(minimumMantleMassPerArea, highway::ReduceMin(doubleTag, minimumMantleVector));
            }

            for (; index < endIndex; ++index) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(index);
                const double solidAngle = solidAngleData[columnIndex];
                const double surfaceTemperature = surfaceTemperatureData[columnIndex];
                const double surfaceLiquid = surfaceLiquidData[columnIndex];
                const double lithosphereThickness = lithosphereData[columnIndex];
                world::accumulate(weightedTemperatureSum, solidAngle * surfaceTemperature);
                world::accumulate(weightedMantleTemperatureSum, solidAngle * mantleTemperatureData[columnIndex]);
                world::accumulate(weightedSolidAngleSum, solidAngle);

                const double inverseArea = 1.0 / std::max(cellAreaData[columnIndex], 1.0);
                const double crustMassPerArea =
                    (basaltMassData[columnIndex] + felsicMassData[columnIndex] + surfaceIronMassData[columnIndex]) *
                    inverseArea;
                const double mantleMassPerArea = mantleMassData[columnIndex] * inverseArea;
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
                    (waterMassData[columnIndex] > 0.0 ||
                     surfaceTemperature > hotSilicateRockRainTemperatureThresholdKelvin ||
                     crustTemperatureData[columnIndex] > hotSilicateRockRainTemperatureThresholdKelvin)) {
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
