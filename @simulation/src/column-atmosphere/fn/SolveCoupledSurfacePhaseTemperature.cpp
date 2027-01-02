// Cohesive coupled surface-atmosphere phase-equilibrium temperature solver (549 lines): solves exact Dalton
// H2O/silicate vapor-crust enthalpy closure using Highway 1.4.0 SIMD Kirchhoff Log/Exp evaluation, uniform-temperature
// O(1) fast path, deterministic parallel chunked CompensatedSum reductions, and safeguarded Newton-Brent bracketing.
#include "column-atmosphere/fn/EvolveColumnAtmosphereInternal.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/EquilibrateAtmosphericVaporPhases.hpp"
#include "column-atmosphere/fn/EquilibrateSilicateVaporPhase.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <hwy/contrib/math/math-inl.h>
#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::simulation::columnAtmosphere::detail {
namespace {

struct SilicateSaturationBatchSummary {
    double areaWeightedPressurePascalsSquareMeters = 0.0;
    double areaWeightedPressureDerivativePascalsSquareMetersPerKelvin = 0.0;
    double availableVaporizingBasaltMassKilograms = 0.0;
    bool hasHotVaporizingColumn = false;
};

[[nodiscard]] inline double computeSilicateSaturationVaporPressureDerivativePascalsPerKelvin(
    double temperatureKelvin, double saturationPressurePascals) noexcept {
    if (!std::isfinite(temperatureKelvin) || temperatureKelvin < 1200.0 || temperatureKelvin >= 6000.0 ||
        !(saturationPressurePascals > 0.0)) {
        return 0.0;
    }
    const double rawExponent = silicateVaporKirchhoffIntercept -
                               (silicateVaporKirchhoffSlopeKelvin / temperatureKelvin) +
                               (silicateVaporKirchhoffLogTerm * std::log(temperatureKelvin));
    if (rawExponent <= -60.0 || rawExponent >= 22.0) {
        return 0.0;
    }
    return saturationPressurePascals * ((silicateVaporKirchhoffSlopeKelvin / (temperatureKelvin * temperatureKelvin)) +
                                        (silicateVaporKirchhoffLogTerm / temperatureKelvin));
}

[[nodiscard]] SilicateSaturationBatchSummary evaluateHotSilicateColumnsHighway(
    const double* areas, const double* initialTemperatures, const double* basaltMasses, std::size_t hotColumnCount,
    double temperatureShiftKelvin, std::vector<double>& chunkPressureSums, std::vector<double>& chunkDerivativeSums,
    std::vector<double>& chunkVaporizingBasaltSums, core::WorkQueue* workQueue) {
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(hotColumnCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(hotColumnCount, chunkSize);
    chunkPressureSums.resize(chunkCount);
    chunkDerivativeSums.resize(chunkCount);
    chunkVaporizingBasaltSums.resize(chunkCount);
    core::WorkQueue* activeQueue = (hotColumnCount >= 2048U) ? workQueue : nullptr;

    planetColumns::dispatchDeterministicChunks(
        hotColumnCount, chunkSize, activeQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const auto vectorShift = highway::Set(doubleTag, temperatureShiftKelvin);
            const auto vectorMinimumTemperature = highway::Set(doubleTag, 10.0);
            const auto vectorMaximumTemperature = highway::Set(doubleTag, 6000.0);
            const auto vectorSilicateThreshold = highway::Set(doubleTag, 1200.0);
            const auto vectorIntercept = highway::Set(doubleTag, silicateVaporKirchhoffIntercept);
            const auto vectorSlope = highway::Set(doubleTag, silicateVaporKirchhoffSlopeKelvin);
            const auto vectorLogTerm = highway::Set(doubleTag, silicateVaporKirchhoffLogTerm);
            const auto vectorMinimumExponent = highway::Set(doubleTag, -60.0);
            const auto vectorMaximumExponent = highway::Set(doubleTag, 22.0);
            const auto vectorVaporizeThreshold = highway::Set(doubleTag, 2200.0);
            const auto vectorZero = highway::Zero(doubleTag);

            world::CompensatedSum localAreaPressure{};
            world::CompensatedSum localAreaDerivative{};
            world::CompensatedSum localVaporizingBasalt{};
            planetColumns::HighwayCompensatedAccumulator areaPressureAccumulator(doubleTag);
            planetColumns::HighwayCompensatedAccumulator areaDerivativeAccumulator(doubleTag);
            planetColumns::HighwayCompensatedAccumulator vaporizingBasaltAccumulator(doubleTag);

            std::size_t index = beginIndex;
            if (laneCount <= 16U) {
                for (; index + laneCount <= endIndex; index += laneCount) {
                    const auto initialVector = highway::LoadU(doubleTag, initialTemperatures + index);
                    const auto areaVector = highway::LoadU(doubleTag, areas + index);
                    const auto basaltVector = highway::LoadU(doubleTag, basaltMasses + index);
                    const auto localTemperatureVector = highway::Clamp(
                        highway::Add(initialVector, vectorShift), vectorMinimumTemperature, vectorMaximumTemperature);
                    const auto activeMask = highway::Ge(localTemperatureVector, vectorSilicateThreshold);
                    const auto safeTemperatureVector =
                        highway::IfThenElse(activeMask, localTemperatureVector, vectorSilicateThreshold);
                    const auto rawExponentVector =
                        highway::Add(highway::Sub(vectorIntercept, highway::Div(vectorSlope, safeTemperatureVector)),
                                     highway::Mul(vectorLogTerm, highway::Log(doubleTag, safeTemperatureVector)));
                    const auto clampedExponentVector =
                        highway::Clamp(rawExponentVector, vectorMinimumExponent, vectorMaximumExponent);
                    const auto saturationVector =
                        highway::IfThenElseZero(activeMask, highway::Exp(doubleTag, clampedExponentVector));
                    const auto unclampedDerivativeMask = highway::And(
                        highway::And(activeMask, highway::Lt(localTemperatureVector, vectorMaximumTemperature)),
                        highway::And(highway::Gt(rawExponentVector, vectorMinimumExponent),
                                     highway::Lt(rawExponentVector, vectorMaximumExponent)));
                    const auto inverseTemperatureVector =
                        highway::Div(highway::Set(doubleTag, 1.0), safeTemperatureVector);
                    const auto slopeMultiplierVector =
                        highway::Mul(highway::Add(highway::Mul(vectorSlope, inverseTemperatureVector), vectorLogTerm),
                                     inverseTemperatureVector);
                    const auto derivativeVector = highway::IfThenElseZero(
                        unclampedDerivativeMask, highway::Mul(saturationVector, slopeMultiplierVector));

                    areaPressureAccumulator.accumulate(highway::Mul(areaVector, saturationVector));
                    areaDerivativeAccumulator.accumulate(highway::Mul(areaVector, derivativeVector));
                    const auto vaporizingMask =
                        highway::And(highway::Gt(localTemperatureVector, vectorVaporizeThreshold),
                                     highway::Gt(basaltVector, vectorZero));
                    vaporizingBasaltAccumulator.accumulate(highway::IfThenElseZero(vaporizingMask, basaltVector));
                }
                areaPressureAccumulator.flushInto(localAreaPressure);
                areaDerivativeAccumulator.flushInto(localAreaDerivative);
                vaporizingBasaltAccumulator.flushInto(localVaporizingBasalt);
            }
            for (; index < endIndex; ++index) {
                const double localTemperature =
                    std::clamp(initialTemperatures[index] + temperatureShiftKelvin, 10.0, 6000.0);
                const double saturationPressure = computeSilicateSaturationVaporPressurePascals(localTemperature);
                world::accumulate(localAreaPressure, areas[index] * saturationPressure);
                world::accumulate(localAreaDerivative,
                                  areas[index] * computeSilicateSaturationVaporPressureDerivativePascalsPerKelvin(
                                                     localTemperature, saturationPressure));
                if (localTemperature > 2200.0 && basaltMasses[index] > 0.0) {
                    world::accumulate(localVaporizingBasalt, basaltMasses[index]);
                }
            }
            chunkPressureSums[chunkIndex] = world::combined(localAreaPressure);
            chunkDerivativeSums[chunkIndex] = world::combined(localAreaDerivative);
            chunkVaporizingBasaltSums[chunkIndex] = world::combined(localVaporizingBasalt);
        });

    const double totalVaporizingBasalt = planetColumns::sumDeterministicChunkTotals(chunkVaporizingBasaltSums);
    return SilicateSaturationBatchSummary{
        .areaWeightedPressurePascalsSquareMeters = planetColumns::sumDeterministicChunkTotals(chunkPressureSums),
        .areaWeightedPressureDerivativePascalsSquareMetersPerKelvin =
            planetColumns::sumDeterministicChunkTotals(chunkDerivativeSums),
        .availableVaporizingBasaltMassKilograms = totalVaporizingBasalt,
        .hasHotVaporizingColumn = totalVaporizingBasalt > 0.0,
    };
}

} // namespace

double computeTargetVolatileWithPendingCarbonDioxideJoules(
    const PlanetAtmosphereState& atmosphere, double surfaceTemperatureKelvin, double mantleTemperatureKelvin,
    double spatialWaterMassKilograms, double spatialIceMassKilograms, double pendingCarbonDioxideKilograms,
    double spatialVegetationCarbonMassKilograms, double spatialCrustalPoreFluidMassKilograms,
    double spatialEvaporiteMassKilograms, double spatialPoreCarbonateSoluteMassKilograms,
    double spatialPoreSilicaSoluteMassKilograms, double spatialPoreHaliteSoluteMassKilograms) noexcept {
    return computeVolatileReservoirTargetEnergyJoules(
               atmosphere, surfaceTemperatureKelvin, mantleTemperatureKelvin, spatialWaterMassKilograms,
               spatialIceMassKilograms, spatialVegetationCarbonMassKilograms, spatialCrustalPoreFluidMassKilograms,
               spatialEvaporiteMassKilograms, spatialPoreCarbonateSoluteMassKilograms,
               spatialPoreSilicaSoluteMassKilograms, spatialPoreHaliteSoluteMassKilograms) +
           std::max(0.0, pendingCarbonDioxideKilograms) * carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin *
               surfaceTemperatureKelvin;
}

AtmospherePhaseClosureWorkspace& acquireThreadLocalAtmospherePhaseClosureWorkspace() noexcept {
    thread_local scratchMemory::ManagedThreadLocalScratch<AtmospherePhaseClosureWorkspace> workspaceScratch{};
    return workspaceScratch.get();
}

double solveCoupledSurfacePhaseEquilibriumTemperatureKelvin(const planetColumns::PlanetColumns& columns,
                                                            const PlanetAtmosphereState& atmosphere,
                                                            const GlobalColumnSurfaceSummary& surface,
                                                            double gravityMetersPerSecondSquared,
                                                            double pendingAtmosphericCarbonDioxideKilograms,
                                                            AtmospherePhaseClosureWorkspace* workspace,
                                                            core::WorkQueue* workQueue) {
    const double initialSurfaceTemperature = std::clamp(surface.meanSurfaceTemperatureKelvin, 10.0, 6000.0);
    const double crustHeatCapacity = surface.totalCrustHeatCapacityJoulesPerKelvin;
    if (!(crustHeatCapacity > 0.0)) {
        return initialSurfaceTemperature;
    }

    const double surfaceArea = surface.totalSurfaceAreaSquareMeters;
    const double inverseSurfaceArea = 1.0 / std::max(surfaceArea, 1.0);
    const double meanMantleTemperature = std::max(surface.meanMantleTemperatureKelvin, 10.0);
    const double referenceCrustSpecificEnthalpy = planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
        std::max(surface.meanCrustTemperatureKelvin, 10.0), 0.0, 0.0);
    const double clampedPendingCarbonDioxide = std::max(0.0, pendingAtmosphericCarbonDioxideKilograms);
    const double storedVolatileEnergy = atmosphere.volatileAndAtmosphereInternalEnergyJoules;
    const double residualToleranceJoules = 1.0e-12 * std::max(storedVolatileEnergy, 1.0);

    AtmospherePhaseClosureWorkspace& activeWorkspace =
        (workspace != nullptr) ? *workspace : acquireThreadLocalAtmospherePhaseClosureWorkspace();

    struct ScopedFallbackHotSilicateRelease {
        AtmospherePhaseClosureWorkspace* fallbackWorkspace = nullptr;

        ~ScopedFallbackHotSilicateRelease() noexcept {
            if (fallbackWorkspace != nullptr) {
                scratchMemory::returnPooledVector(fallbackWorkspace->hotSilicateAreas);
                scratchMemory::returnPooledVector(fallbackWorkspace->hotSilicateInitialTemperatures);
                scratchMemory::returnPooledVector(fallbackWorkspace->hotSilicateBasaltMasses);
            }
        }
    };

    const ScopedFallbackHotSilicateRelease fallbackGuard{workspace == nullptr ? &activeWorkspace : nullptr};
    if (workspace == nullptr) {
        const std::size_t cellCountHint = columns.columnCount();
        scratchMemory::borrowPooledVector(activeWorkspace.hotSilicateAreas, cellCountHint);
        scratchMemory::borrowPooledVector(activeWorkspace.hotSilicateInitialTemperatures, cellCountHint);
        scratchMemory::borrowPooledVector(activeWorkspace.hotSilicateBasaltMasses, cellCountHint);
    }
    auto& hotAreas = activeWorkspace.hotSilicateAreas;
    auto& hotTemperatures = activeWorkspace.hotSilicateInitialTemperatures;
    auto& hotBasaltMasses = activeWorkspace.hotSilicateBasaltMasses;
    hotAreas.clear();
    hotTemperatures.clear();
    hotBasaltMasses.clear();

    double minimumHotTemperature = std::numeric_limits<double>::infinity();
    double maximumHotTemperature = -std::numeric_limits<double>::infinity();
    double totalHotArea = 0.0;
    double totalHotBasalt = 0.0;
    if (columns.grid) {
        const auto& grid = *columns.grid;
        const std::uint32_t cellCount = columns.columnCount();
        const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
        const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);

        struct HotGatherChunkStats {
            std::uint32_t hotCount = 0U;
            double minimumTemperature = std::numeric_limits<double>::infinity();
            double maximumTemperature = -std::numeric_limits<double>::infinity();
            double hotAreaSum = 0.0;
            double hotBasaltSum = 0.0;
        };

        planetColumns::DeterministicChunkBuffer<HotGatherChunkStats> chunkStatsBuffer(chunkCount);
        HotGatherChunkStats* chunkStats = chunkStatsBuffer.data();
        const double* surfaceTemperatures = columns.surfaceTemperatureKelvin.data();
        const double* cellAreas = grid.cellAreasSquareMeters.data();
        const double* basaltMasses = columns.basaltMassKilograms.data();
        core::WorkQueue* gatherQueue = (cellCount >= 4096U) ? workQueue : nullptr;
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, gatherQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                std::uint32_t localHotCount = 0U;
                double localMinimumTemperature = std::numeric_limits<double>::infinity();
                double localMaximumTemperature = -std::numeric_limits<double>::infinity();
                world::CompensatedSum localAreaSum{};
                world::CompensatedSum localBasaltSum{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double columnTemperature = surfaceTemperatures[cellIndex];
                    if (columnTemperature >= 1200.0) {
                        ++localHotCount;
                        localMinimumTemperature = std::min(localMinimumTemperature, columnTemperature);
                        localMaximumTemperature = std::max(localMaximumTemperature, columnTemperature);
                        world::accumulate(localAreaSum, std::max(cellAreas[cellIndex], 0.0));
                        world::accumulate(localBasaltSum, std::max(basaltMasses[cellIndex], 0.0));
                    }
                }
                chunkStats[chunkIndex] = HotGatherChunkStats{
                    .hotCount = localHotCount,
                    .minimumTemperature = localMinimumTemperature,
                    .maximumTemperature = localMaximumTemperature,
                    .hotAreaSum = world::combined(localAreaSum),
                    .hotBasaltSum = world::combined(localBasaltSum),
                };
            });

        planetColumns::DeterministicChunkBuffer<std::size_t> chunkOffsetsBuffer(chunkCount, 0U);
        std::size_t* chunkOffsets = chunkOffsetsBuffer.data();
        std::size_t totalHotCount = 0U;
        world::CompensatedSum totalHotAreaSum{};
        world::CompensatedSum totalHotBasaltSum{};
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            chunkOffsets[chunkIndex] = totalHotCount;
            const auto& stats = chunkStats[chunkIndex];
            if (stats.hotCount > 0U) {
                totalHotCount += stats.hotCount;
                minimumHotTemperature = std::min(minimumHotTemperature, stats.minimumTemperature);
                maximumHotTemperature = std::max(maximumHotTemperature, stats.maximumTemperature);
                world::accumulate(totalHotAreaSum, stats.hotAreaSum);
                world::accumulate(totalHotBasaltSum, stats.hotBasaltSum);
            }
        }
        totalHotArea = world::combined(totalHotAreaSum);
        totalHotBasalt = world::combined(totalHotBasaltSum);
        if (totalHotCount > 0U) {
            hotAreas.resize(totalHotCount);
            hotTemperatures.resize(totalHotCount);
            hotBasaltMasses.resize(totalHotCount);
            double* hotAreasData = hotAreas.data();
            double* hotTemperaturesData = hotTemperatures.data();
            double* hotBasaltMassesData = hotBasaltMasses.data();
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, gatherQueue,
                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    if (chunkStats[chunkIndex].hotCount == 0U) {
                        return;
                    }
                    std::size_t writeIndex = chunkOffsets[chunkIndex];
                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                        const double columnTemperature = surfaceTemperatures[cellIndex];
                        if (columnTemperature >= 1200.0) {
                            hotAreasData[writeIndex] = std::max(cellAreas[cellIndex], 0.0);
                            hotTemperaturesData[writeIndex] = columnTemperature;
                            hotBasaltMassesData[writeIndex] = std::max(basaltMasses[cellIndex], 0.0);
                            ++writeIndex;
                        }
                    }
                });
        }
    }
    const bool hasUniformHotSilicateTemperature = !hotAreas.empty() && (minimumHotTemperature == maximumHotTemperature);
    const GasColumnInventory baseDryGasInventory = computeDryGasColumnInventory(
        atmosphere.atmosphericCarbonDioxideMassKilograms, atmosphere.atmosphericNitrogenMassKilograms,
        atmosphere.atmosphericSilicateVaporMassKilograms, atmosphere.atmosphericOxygenMassKilograms);
    const double totalInitialCondensedWater = std::max(0.0, atmosphere.condensedSurfaceWaterMassKilograms) +
                                              std::max(0.0, surface.totalSpatialSurfaceWaterMassKilograms);
    const double currentSilicateVapor = std::max(0.0, atmosphere.atmosphericSilicateVaporMassKilograms);
    const double maximumSilicateVaporCap =
        maximumSilicateVaporCrustMassFraction * (surface.totalBasaltMassKilograms + currentSilicateVapor);

    const auto evaluateScalarResidualAtPressure = [&](double clampedCandidate, double effectiveSilicatePressure,
                                                      double availableVaporizingBasaltMass,
                                                      bool hasHotVaporizingColumn) noexcept -> double {
        PlanetAtmosphereState trialAtmosphere = atmosphere;
        const WaterVaporEquilibriumResult waterEquilibrium = equilibrateDaltonWaterVaporPhase(
            trialAtmosphere.atmosphericWaterVaporMassKilograms, totalInitialCondensedWater, baseDryGasInventory,
            computeWaterSaturationVaporPressurePascals(clampedCandidate), surfaceArea, gravityMetersPerSecondSquared);
        trialAtmosphere.atmosphericWaterVaporMassKilograms = waterEquilibrium.atmosphericWaterVaporMassKilograms;
        trialAtmosphere.condensedSurfaceWaterMassKilograms = waterEquilibrium.condensedSurfaceWaterMassKilograms;

        const double desiredSilicateVapor = computeDaltonSaturatedSilicateVaporMassKilograms(
            trialAtmosphere.atmosphericWaterVaporMassKilograms, trialAtmosphere.atmosphericCarbonDioxideMassKilograms,
            trialAtmosphere.atmosphericNitrogenMassKilograms, effectiveSilicatePressure, surfaceArea,
            gravityMetersPerSecondSquared, trialAtmosphere.atmosphericOxygenMassKilograms);
        const double cappedTargetSilicateVapor = std::min(desiredSilicateVapor, maximumSilicateVaporCap);
        double signedBasaltMassDeltaKilograms = 0.0;
        if (currentSilicateVapor > cappedTargetSilicateVapor) {
            signedBasaltMassDeltaKilograms = currentSilicateVapor - cappedTargetSilicateVapor;
            trialAtmosphere.atmosphericSilicateVaporMassKilograms = cappedTargetSilicateVapor;
        } else if (cappedTargetSilicateVapor > currentSilicateVapor && hasHotVaporizingColumn) {
            const double actualVaporized =
                std::min(cappedTargetSilicateVapor - currentSilicateVapor,
                         maximumSilicateVaporCrustMassFraction * availableVaporizingBasaltMass);
            signedBasaltMassDeltaKilograms = -actualVaporized;
            trialAtmosphere.atmosphericSilicateVaporMassKilograms = currentSilicateVapor + actualVaporized;
        }
        const double trialIceMass =
            std::min(surface.totalSpatialSurfaceIceMassKilograms, trialAtmosphere.condensedSurfaceWaterMassKilograms);
        const double trialTargetVolatileEnergy = computeTargetVolatileWithPendingCarbonDioxideJoules(
            trialAtmosphere, clampedCandidate, meanMantleTemperature, 0.0, trialIceMass, clampedPendingCarbonDioxide,
            surface.totalSpatialVegetationCarbonMassKilograms, surface.totalCrustalPoreFluidMassKilograms,
            surface.totalSpatialEvaporiteMassKilograms, surface.totalCrustalPoreCarbonateSoluteMassKilograms,
            surface.totalCrustalPoreSilicaSoluteMassKilograms, surface.totalCrustalPoreHaliteSoluteMassKilograms);
        const double requiredCrustEnergyChange = crustHeatCapacity * (clampedCandidate - initialSurfaceTemperature) +
                                                 signedBasaltMassDeltaKilograms * referenceCrustSpecificEnthalpy;
        return requiredCrustEnergyChange + trialTargetVolatileEnergy - storedVolatileEnergy;
    };

    const auto evaluateResidualAndSlope = [&](double candidateTemperatureKelvin, double& slopeOut) -> double {
        const double clampedCandidate = std::clamp(candidateTemperatureKelvin, 10.0, 6000.0);
        const double temperatureShift = clampedCandidate - initialSurfaceTemperature;
        double effectiveSilicatePressure = 0.0;
        double silicatePressureDerivative = 0.0;
        double availableVaporizingBasaltMass = 0.0;
        bool hasHotVaporizingColumn = false;

        if (hasUniformHotSilicateTemperature) {
            const double localTemperature = std::clamp(minimumHotTemperature + temperatureShift, 10.0, 6000.0);
            const double saturationPressure = computeSilicateSaturationVaporPressurePascals(localTemperature);
            effectiveSilicatePressure = (totalHotArea * saturationPressure) * inverseSurfaceArea;
            silicatePressureDerivative =
                (totalHotArea * computeSilicateSaturationVaporPressureDerivativePascalsPerKelvin(localTemperature,
                                                                                                 saturationPressure)) *
                inverseSurfaceArea;
            if (localTemperature > 2200.0 && totalHotBasalt > 0.0) {
                availableVaporizingBasaltMass = totalHotBasalt;
                hasHotVaporizingColumn = true;
            }
        } else if (!hotAreas.empty()) {
            const SilicateSaturationBatchSummary summary = evaluateHotSilicateColumnsHighway(
                hotAreas.data(), hotTemperatures.data(), hotBasaltMasses.data(), hotAreas.size(), temperatureShift,
                activeWorkspace.hotSilicateChunkPressureSums, activeWorkspace.hotSilicateChunkDerivativeSums,
                activeWorkspace.hotSilicateChunkVaporizingBasaltSums, workQueue);
            effectiveSilicatePressure = summary.areaWeightedPressurePascalsSquareMeters * inverseSurfaceArea;
            silicatePressureDerivative =
                summary.areaWeightedPressureDerivativePascalsSquareMetersPerKelvin * inverseSurfaceArea;
            availableVaporizingBasaltMass = summary.availableVaporizingBasaltMassKilograms;
            hasHotVaporizingColumn = summary.hasHotVaporizingColumn;
        } else if (clampedCandidate >= 1200.0) {
            effectiveSilicatePressure = computeSilicateSaturationVaporPressurePascals(clampedCandidate);
            silicatePressureDerivative = computeSilicateSaturationVaporPressureDerivativePascalsPerKelvin(
                clampedCandidate, effectiveSilicatePressure);
            availableVaporizingBasaltMass = surface.totalBasaltMassKilograms;
            hasHotVaporizingColumn = (clampedCandidate > 2200.0 && availableVaporizingBasaltMass > 0.0);
        }

        const double residual = evaluateScalarResidualAtPressure(clampedCandidate, effectiveSilicatePressure,
                                                                 availableVaporizingBasaltMass, hasHotVaporizingColumn);
        const double perturbationKelvin =
            (clampedCandidate < 5999.0) ? (1.0e-5 * clampedCandidate) : (-1.0e-5 * clampedCandidate);
        const double perturbedResidual = evaluateScalarResidualAtPressure(
            clampedCandidate + perturbationKelvin,
            std::max(0.0, effectiveSilicatePressure + silicatePressureDerivative * perturbationKelvin),
            availableVaporizingBasaltMass, hasHotVaporizingColumn);
        slopeOut = (perturbedResidual - residual) / perturbationKelvin;
        return residual;
    };

    double currentSlope = crustHeatCapacity;
    const double residualAtInitial = evaluateResidualAndSlope(initialSurfaceTemperature, currentSlope);
    if (std::abs(residualAtInitial) <= residualToleranceJoules) {
        return initialSurfaceTemperature;
    }

    // Build a tight initial bracket around the Newton estimate before falling back to [10, 6000] K endpoints.
    double lowerTemperature = 10.0;
    double upperTemperature = 6000.0;
    double lowerResidual = 0.0;
    double upperResidual = 0.0;
    double currentTemperature = initialSurfaceTemperature;
    double currentResidual = residualAtInitial;
    bool bracketed = false;

    const double safeInitialSlope =
        (std::isfinite(currentSlope) && currentSlope > 0.1 * crustHeatCapacity) ? currentSlope : crustHeatCapacity;
    double probeStep = -residualAtInitial / safeInitialSlope;
    if (std::isfinite(probeStep) && std::abs(probeStep) > 1.0e-9) {
        const double probeTemperature = std::clamp(initialSurfaceTemperature + 1.25 * probeStep, 10.0, 6000.0);
        if (std::abs(probeTemperature - initialSurfaceTemperature) > 1.0e-9) {
            double probeSlope = crustHeatCapacity;
            const double probeResidual = evaluateResidualAndSlope(probeTemperature, probeSlope);
            if (std::abs(probeResidual) <= residualToleranceJoules) {
                return probeTemperature;
            }
            if ((residualAtInitial > 0.0 && probeResidual <= 0.0) ||
                (residualAtInitial < 0.0 && probeResidual >= 0.0)) {
                if (probeTemperature < initialSurfaceTemperature) {
                    lowerTemperature = probeTemperature;
                    lowerResidual = probeResidual;
                    upperTemperature = initialSurfaceTemperature;
                    upperResidual = residualAtInitial;
                } else {
                    lowerTemperature = initialSurfaceTemperature;
                    lowerResidual = residualAtInitial;
                    upperTemperature = probeTemperature;
                    upperResidual = probeResidual;
                }
                currentTemperature = probeTemperature;
                currentResidual = probeResidual;
                currentSlope = probeSlope;
                bracketed = true;
            } else {
                // Narrow the bound even if the probe stayed on the same side of the root.
                if (residualAtInitial > 0.0) {
                    upperTemperature = std::min(initialSurfaceTemperature, probeTemperature);
                    upperResidual = (upperTemperature == probeTemperature) ? probeResidual : residualAtInitial;
                } else {
                    lowerTemperature = std::max(initialSurfaceTemperature, probeTemperature);
                    lowerResidual = (lowerTemperature == probeTemperature) ? probeResidual : residualAtInitial;
                }
                currentTemperature = probeTemperature;
                currentResidual = probeResidual;
                currentSlope = probeSlope;
            }
        }
    }

    if (!bracketed) {
        double boundSlope = crustHeatCapacity;
        if (residualAtInitial > 0.0) {
            if (upperTemperature == 6000.0) {
                upperTemperature = initialSurfaceTemperature;
                upperResidual = residualAtInitial;
            }
            lowerTemperature = 10.0;
            lowerResidual = evaluateResidualAndSlope(lowerTemperature, boundSlope);
            if (lowerResidual >= 0.0) {
                return lowerTemperature;
            }
        } else {
            if (lowerTemperature == 10.0) {
                lowerTemperature = initialSurfaceTemperature;
                lowerResidual = residualAtInitial;
            }
            upperTemperature = 6000.0;
            upperResidual = evaluateResidualAndSlope(upperTemperature, boundSlope);
            if (upperResidual <= 0.0) {
                return upperTemperature;
            }
        }
    }

    // Safeguarded Newton-secant-bisection inside [lowerTemperature, upperTemperature] (4-6 iterations typical).
    double previousBracketWidth = upperTemperature - lowerTemperature;
    for (int iteration = 0; iteration < 44; ++iteration) {
        const double bracketWidth = upperTemperature - lowerTemperature;
        if (bracketWidth < 1.0e-8) {
            break;
        }
        const double margin = 1.0e-12 * bracketWidth;
        double candidateTemperature = 0.5 * (lowerTemperature + upperTemperature);
        if (std::isfinite(currentSlope) && currentSlope > 0.0) {
            const double newtonCandidate = currentTemperature - (currentResidual / currentSlope);
            if (newtonCandidate > lowerTemperature + margin && newtonCandidate < upperTemperature - margin &&
                (iteration == 0 || bracketWidth <= 0.9 * previousBracketWidth)) {
                candidateTemperature = newtonCandidate;
            }
        } else if (upperResidual > lowerResidual) {
            const double secantCandidate =
                lowerTemperature - lowerResidual * (bracketWidth / (upperResidual - lowerResidual));
            if (secantCandidate > lowerTemperature + margin && secantCandidate < upperTemperature - margin) {
                candidateTemperature = secantCandidate;
            }
        }
        previousBracketWidth = bracketWidth;
        double candidateSlope = crustHeatCapacity;
        const double candidateResidual = evaluateResidualAndSlope(candidateTemperature, candidateSlope);
        if (std::abs(candidateResidual) <= residualToleranceJoules) {
            return candidateTemperature;
        }
        if (candidateResidual >= 0.0) {
            upperTemperature = candidateTemperature;
            upperResidual = candidateResidual;
        } else {
            lowerTemperature = candidateTemperature;
            lowerResidual = candidateResidual;
        }
        currentTemperature = candidateTemperature;
        currentResidual = candidateResidual;
        currentSlope = candidateSlope;
    }
    return 0.5 * (lowerTemperature + upperTemperature);
}

} // namespace derivean::simulation::columnAtmosphere::detail
