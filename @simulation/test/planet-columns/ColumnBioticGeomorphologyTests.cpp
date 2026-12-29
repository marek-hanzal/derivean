// Cohesive Milestone 5 Slice B2 mechanical biotic geomorphology verification suite (801 lines): controlled A/B fluvial
// root-cohesion & top-down soil stripping, Raupach/Okin aeolian stabilization, and Gabet/Roering bioturbation creep.
#include "planet-columns/ColumnBioticGeomorphologyTests.hpp"

#include "SimulationTestSupport.hpp"
#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-aeolian/constant/ColumnAeolianConstants.hpp"
#include "column-aeolian/fn/EvaluateAeolianMoistureAndBedformLaws.hpp"
#include "column-aeolian/fn/EvaluateColumnAeolianTransport.hpp"
#include "column-aeolian/fn/EvolveColumnAeolian.hpp"
#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/fn/EvaluateCoastalWaveAbrasion.hpp"
#include "column-erosion/fn/EvaluateColumnBioturbationCreep.hpp"
#include "column-erosion/fn/EvaluateSurfaceErosionLaws.hpp"
#include "column-erosion/fn/EvolveColumnSurfaceErosion.hpp"
#include "column-hydrosphere/fn/EvaluateColumnHydrologicDrainage.hpp"
#include "column-hydrosphere/fn/EvaluatePlanetarySurfaceWindField.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "planet-columns/RockCycleTestHelpers.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <numbers>
#include <stop_token>
#include <vector>

namespace derivean::simulation::test {
namespace {

using rockCycle::bitwiseRockCycleArraysEqual;
using rockCycle::buildBaseRockCyclePlanet;
using rockCycle::configureColumnCrustAndThermalState;
using rockCycle::sumVectorCompensated;

[[nodiscard]] bool verifySiliciclasticSubPartitionInvariant(const planetColumns::PlanetColumns& columns) noexcept {
    const std::uint32_t cellCount = columns.columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double silicate = columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex];
        const double cover = columns.coarseSiliciclasticMassKilograms[cellIndex] +
                             columns.fineSiliciclasticMassKilograms[cellIndex] +
                             columns.soilRegolithMassKilograms[cellIndex];
        if (columns.coarseSiliciclasticMassKilograms[cellIndex] < 0.0 ||
            columns.fineSiliciclasticMassKilograms[cellIndex] < 0.0 ||
            columns.soilRegolithMassKilograms[cellIndex] < 0.0 || cover > silicate + 1.0e-9 * std::max(silicate, 1.0)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] columnHydrosphere::HydrosphereErosionClimateContext buildUniformHumidClimateContext(
    std::uint32_t cellCount, double grossPrecipitationMetersPerSecond, double potentialEvaporationMetersPerSecond) {
    columnHydrosphere::HydrosphereErosionClimateContext context{};
    context.valid = true;
    context.subBoilingMask.assign(cellCount, 1U);
    context.grossPrecipitationMetersPerSecond.assign(cellCount, grossPrecipitationMetersPerSecond);
    context.potentialEvaporationMetersPerSecond.assign(cellCount, potentialEvaporationMetersPerSecond);
    context.equilibriumSnowIceFraction.assign(cellCount, 0.0f);
    context.equilibriumGlacierFraction.assign(cellCount, 0.0f);
    context.snowfallMassBalanceMetersPerSecond.assign(cellCount, 0.0);
    return context;
}

void checkFluvialBioticAttenuationAndSoilStripping(int& failures) {
    // 1. Direct Istanbulluoglu & Bras (2005) / Collins et al. (2004) fluvial vegetation laws.
    requireSimulationNear(failures, "fluvial attenuation exact 1.0 at zero vegetation",
                          columnErosion::evaluateFluvialVegetationErodibilityAttenuation(0.0, 0.0), 1.0, 1.0e-15, "");
    requireSimulationNear(failures, "fluvial threshold multiplier exact 1.0 at zero root cohesion",
                          columnErosion::evaluateFluvialRootCohesionThresholdMultiplier(0.0), 1.0, 1.0e-15, "");
    const auto forestTraits = columnBiosphere::evaluateColumnVegetationTraits(8.0);
    const double forestAttenuation = columnErosion::evaluateFluvialVegetationErodibilityAttenuation(
        forestTraits.canopyCoverFraction, forestTraits.rootCohesionFraction);
    const double forestThresholdMultiplier =
        columnErosion::evaluateFluvialRootCohesionThresholdMultiplier(forestTraits.rootCohesionFraction);
    requireSimulationCondition(failures, forestAttenuation >= 0.22 && forestAttenuation <= 0.25,
                               "closed forest fluvial attenuation lies near 0.22-0.25");
    requireSimulationCondition(failures, forestThresholdMultiplier > 3.8 && forestThresholdMultiplier <= 4.0,
                               "closed forest fluvial critical threshold rises toward 4x");

    // 2. Controlled A/B fluvial catchment: bare abiotic vs vegetated soil-mantled catchment + dry valley sink + ocean.
    auto built = buildBaseRockCyclePlanet(2U, 290.0, true);
    requireSimulationCondition(failures, built.has_value(), "build base planet for fluvial biotic A/B test");
    if (!built) {
        return;
    }
    auto basePlanet = std::move(*built);
    const auto& grid = *basePlanet.grid;
    const std::uint32_t cellCount = basePlanet.columnCount();
    constexpr double soilDensity = planetColumns::soilRegolithDensityKilogramsPerCubicMeter;
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

    std::uint32_t highlandCell = 0U;
    std::uint32_t inlandSinkCell = 0U;
    double bestHighlandX = -2.0;
    double bestSinkScore = -2.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        if (direction.coordinateX > 0.30) {
            const double sinkScore = direction.coordinateY + 0.5 * direction.coordinateX;
            if (sinkScore > bestSinkScore) {
                bestSinkScore = sinkScore;
                inlandSinkCell = cellIndex;
            }
        }
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        if (direction.coordinateX < -0.25) {
            configureColumnCrustAndThermalState(basePlanet, cellIndex, 7'000.0, 0.0, 320.0, 290.0);
            basePlanet.waterMassKilograms[cellIndex] = 2'000.0 * area * waterDensity;
        } else {
            const bool isInlandSink = (cellIndex == inlandSinkCell);
            const double felsicMeters =
                isInlandSink ? 10'000.0 : (16'000.0 + 16'000.0 * std::max(0.0, direction.coordinateX + 0.25));
            configureColumnCrustAndThermalState(basePlanet, cellIndex, 7'000.0, felsicMeters, 340.0, 290.0);
            basePlanet.waterMassKilograms[cellIndex] = 0.0;
            basePlanet.coarseSiliciclasticMassKilograms[cellIndex] =
                100.0 * area * planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter;
            basePlanet.fineSiliciclasticMassKilograms[cellIndex] =
                50.0 * area * planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter;
            basePlanet.soilRegolithMassKilograms[cellIndex] = isInlandSink ? 0.0 : (2.0 * area * soilDensity);
            if (!isInlandSink && direction.coordinateX > bestHighlandX) {
                bestHighlandX = direction.coordinateX;
                highlandCell = cellIndex;
            }
        }
    }
    // Guarantee every neighbor of inlandSinkCell is elevated dry soil-mantled land draining into the inland sink.
    const std::uint8_t sinkNeighborCount = grid.cellPolygonVertexCounts[inlandSinkCell];
    for (std::uint8_t slot = 0U; slot < sinkNeighborCount; ++slot) {
        const std::uint32_t neighbor = grid.cellNeighborIndices[inlandSinkCell][slot];
        const double neighborArea = grid.cellAreasSquareMeters[neighbor];
        configureColumnCrustAndThermalState(basePlanet, neighbor, 7'000.0, 24'000.0, 340.0, 290.0);
        basePlanet.waterMassKilograms[neighbor] = 0.0;
        basePlanet.coarseSiliciclasticMassKilograms[neighbor] =
            100.0 * neighborArea * planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter;
        basePlanet.fineSiliciclasticMassKilograms[neighbor] =
            50.0 * neighborArea * planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter;
        basePlanet.soilRegolithMassKilograms[neighbor] = 2.0 * neighborArea * soilDensity;
    }
    planetColumns::seedPlanetStratigraphyFromBulkScalars(basePlanet);
    planetColumns::computeColumnIsostasy(basePlanet);

    const auto climate = buildUniformHumidClimateContext(cellCount, 1.5 / chronology::secondsPerJulianYear,
                                                         0.4 / chronology::secondsPerJulianYear);
    const time::PhysicalInterval interval{0, static_cast<std::int64_t>(5.0e4 * chronology::secondsPerJulianYear)};

    // A: Abiotic control (enableBiosphere = false) with zero biomass vs non-zero biomass must be bitwise identical!
    auto abioticZero = basePlanet;
    abioticZero.parameters.enableBiosphere = false;
    auto abioticWithIgnoredVegetation = abioticZero;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!(abioticWithIgnoredVegetation.waterMassKilograms[cellIndex] > 0.0)) {
            abioticWithIgnoredVegetation.vegetationCarbonMassKilograms[cellIndex] =
                8.0 * grid.cellAreasSquareMeters[cellIndex];
        }
    }
    // Zero out vegetation after step for comparison, comparing erosion arrays directly.
    const auto abioticResult =
        columnErosion::evolveColumnSurfaceErosion(abioticZero, interval, climate, std::stop_token{}, nullptr);
    const auto abioticIgnoredResult = columnErosion::evolveColumnSurfaceErosion(abioticWithIgnoredVegetation, interval,
                                                                                climate, std::stop_token{}, nullptr);
    requireSimulationCondition(failures, abioticResult.has_value() && abioticIgnoredResult.has_value(),
                               "abiotic fluvial controls succeed");
    if (abioticResult && abioticIgnoredResult) {
        requireSimulationCondition(
            failures,
            std::memcmp(&abioticResult->fluvialTransportedCrustMassKilograms,
                        &abioticIgnoredResult->fluvialTransportedCrustMassKilograms, sizeof(double)) == 0 &&
                rockCycle::bitwiseDoubleVectorsEqual(abioticZero.elevationMeters,
                                                     abioticWithIgnoredVegetation.elevationMeters) &&
                rockCycle::bitwiseDoubleVectorsEqual(abioticZero.soilRegolithMassKilograms,
                                                     abioticWithIgnoredVegetation.soilRegolithMassKilograms),
            "enableBiosphere=false enforces exact bitwise abiotic parity in fluvial erosion");
    }

    // B: Vegetated catchment (enableBiosphere = true, B = 8 kg C/m^2) on 1T and 4T.
    auto vegetatedSingle = basePlanet;
    vegetatedSingle.parameters.enableBiosphere = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!(vegetatedSingle.waterMassKilograms[cellIndex] > 0.0)) {
            vegetatedSingle.vegetationCarbonMassKilograms[cellIndex] = 8.0 * grid.cellAreasSquareMeters[cellIndex];
        }
    }
    auto vegetatedParallel = vegetatedSingle;

    const double initialSilicate = sumVectorCompensated(vegetatedSingle.basaltMassKilograms) +
                                   sumVectorCompensated(vegetatedSingle.felsicMassKilograms);
    const double initialEnergy = sumVectorCompensated(vegetatedSingle.crustInternalEnergyJoules);
    const double initialHighlandSoil = vegetatedSingle.soilRegolithMassKilograms[highlandCell];
    const double initialHighlandCoarse = vegetatedSingle.coarseSiliciclasticMassKilograms[highlandCell];
    const double initialInlandSinkSoil = vegetatedSingle.soilRegolithMassKilograms[inlandSinkCell];

    core::WorkQueue workQueue(4U);
    const auto vegetatedResult =
        columnErosion::evolveColumnSurfaceErosion(vegetatedSingle, interval, climate, std::stop_token{}, nullptr);
    const auto vegetatedParallelResult =
        columnErosion::evolveColumnSurfaceErosion(vegetatedParallel, interval, climate, std::stop_token{}, &workQueue);
    requireSimulationCondition(failures, vegetatedResult.has_value() && vegetatedParallelResult.has_value(),
                               "vegetated fluvial erosion 1T and 4T succeed");
    if (!vegetatedResult || !vegetatedParallelResult || !abioticResult) {
        return;
    }

    const double finalSilicate = sumVectorCompensated(vegetatedSingle.basaltMassKilograms) +
                                 sumVectorCompensated(vegetatedSingle.felsicMassKilograms);
    const double finalEnergy = sumVectorCompensated(vegetatedSingle.crustInternalEnergyJoules);
    const double silicateDrift = std::abs(finalSilicate - initialSilicate) / std::max(initialSilicate, 1.0);
    const double energyDrift = std::abs(finalEnergy - initialEnergy) / std::max(initialEnergy, 1.0);

    bool anyOceanSoilNonZero = false;
    double totalOceanFineGain = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (vegetatedSingle.waterMassKilograms[cellIndex] > 0.0) {
            if (vegetatedSingle.soilRegolithMassKilograms[cellIndex] > 0.0) {
                anyOceanSoilNonZero = true;
            }
            totalOceanFineGain += vegetatedSingle.fineSiliciclasticMassKilograms[cellIndex] -
                                  basePlanet.fineSiliciclasticMassKilograms[cellIndex];
        }
    }
    const double fluvialAttenuationRatio = vegetatedResult->fluvialTransportedCrustMassKilograms /
                                           std::max(abioticResult->fluvialTransportedCrustMassKilograms, 1.0);
    const double highlandSoilStripped = initialHighlandSoil - vegetatedSingle.soilRegolithMassKilograms[highlandCell];
    std::printf("[biotic-geomorphology] fluvial A/B: abiotic=%.3e kg vegetated=%.3e kg ratio=%.3f "
                "maxIncision=%.2f->%.2f m highlandSoilStripped=%.3e kg sinkSoil=0->%.3e kg oceanFineGain=%.3e kg "
                "silicateDrift=%.2e energyDrift=%.2e\n",
                abioticResult->fluvialTransportedCrustMassKilograms,
                vegetatedResult->fluvialTransportedCrustMassKilograms, fluvialAttenuationRatio,
                abioticResult->maximumFluvialIncisionDepthMeters, vegetatedResult->maximumFluvialIncisionDepthMeters,
                highlandSoilStripped, vegetatedSingle.soilRegolithMassKilograms[inlandSinkCell], totalOceanFineGain,
                silicateDrift, energyDrift);

    requireSimulationCondition(failures, fluvialAttenuationRatio > 0.05 && fluvialAttenuationRatio < 0.45,
                               "vegetated catchment erodes significantly slower than bare abiotic catchment");
    requireSimulationCondition(failures,
                               vegetatedResult->maximumFluvialIncisionDepthMeters <
                                   0.60 * abioticResult->maximumFluvialIncisionDepthMeters,
                               "vegetated catchment maximum incision depth is sharply attenuated");
    requireSimulationCondition(
        failures,
        vegetatedSingle.soilRegolithMassKilograms[highlandCell] < initialHighlandSoil &&
            (vegetatedSingle.soilRegolithMassKilograms[highlandCell] <= 0.0 ||
             vegetatedSingle.coarseSiliciclasticMassKilograms[highlandCell] == initialHighlandCoarse),
        "fluvial incision strips highland soil top-down before touching underlying clastics");
    requireSimulationCondition(failures,
                               vegetatedSingle.soilRegolithMassKilograms[inlandSinkCell] > initialInlandSinkSoil,
                               "eroded soil deposits as fertile alluvial soil in dry inland valley sink");
    requireSimulationCondition(failures, !anyOceanSoilNonZero && totalOceanFineGain > 0.0,
                               "eroded soil reaching submerged ocean converts cleanly into marine fine mud");
    requireSimulationCondition(failures, silicateDrift < 1.0e-13 && energyDrift < 1.0e-13,
                               "biotic fluvial transport conserves silicate mass and energy to < 1e-13");
    requireSimulationCondition(failures, verifySiliciclasticSubPartitionInvariant(vegetatedSingle),
                               "biotic fluvial transport preserves coarse + fine + soil <= basalt + felsic");
    requireSimulationCondition(failures, planetColumns::validatePlanetColumnsState(vegetatedSingle).has_value(),
                               "biotic fluvial transport leaves valid PlanetColumns fields");
    requireSimulationCondition(failures, bitwiseRockCycleArraysEqual(vegetatedSingle, vegetatedParallel),
                               "biotic fluvial transport preserves 1T == 4T exact bitwise parity");

    // 3. Direct gentle-slope critical stream-power threshold gate: bare incises while rooted forest stops incision.
    const double bareGentleIncision = columnErosion::computeImplicitFluvialElevationIncisionMeters(
        0.18, 1.5e-10, 1'000.0, 400.0, 100'000.0, 1.0e5 * chronology::secondsPerJulianYear,
        columnErosion::fluvialCriticalStreamPowerThreshold);
    const double forestGentleIncision = columnErosion::computeImplicitFluvialElevationIncisionMeters(
        0.18, 1.5e-10 * forestAttenuation, 1'000.0, 400.0, 100'000.0, 1.0e5 * chronology::secondsPerJulianYear,
        columnErosion::fluvialCriticalStreamPowerThreshold * forestThresholdMultiplier);
    requireSimulationCondition(
        failures, bareGentleIncision > 0.0 && forestGentleIncision == 0.0,
        "root-cohesion critical stream-power threshold halts incision on gentle vegetated slopes");
}

void checkRaupachOkinAeolianStabilization(int& failures) {
    // 1. Direct Raupach (1993) + Okin (2008) C^1 stress-partitioning law checks.
    requireSimulationNear(failures, "Raupach/Okin R_veg exact 1.0 at LAI=0",
                          columnAeolian::evaluateAeolianVegetationStressRatio(0.0), 1.0, 1.0e-15, "");
    requireSimulationNear(failures, "Raupach/Okin R_veg exact 1.0 for NaN",
                          columnAeolian::evaluateAeolianVegetationStressRatio(std::numeric_limits<double>::quiet_NaN()),
                          1.0, 1.0e-15, "");

    // Exact Raupach formula at sparse cover lambda = 0.25 (LAI = 0.25 / 0.35).
    const double sparseLeafArea = 0.25 / columnAeolian::aeolianVegetationFrontalAreaPerLeafAreaIndex;
    const double expectedSparseRatio = 1.0 / std::sqrt((1.0 - 0.5 * 0.25) * (1.0 + 45.0 * 0.25));
    requireSimulationNear(failures, "Raupach exact match at lambda=0.25",
                          columnAeolian::evaluateAeolianVegetationStressRatio(sparseLeafArea), expectedSparseRatio,
                          1.0e-12, "");

    // C^1 continuity across lambda_0 = 0.40 transition.
    const double transitionLeafArea = columnAeolian::raupachOkinTransitionRoughnessDensity /
                                      columnAeolian::aeolianVegetationFrontalAreaPerLeafAreaIndex;
    constexpr double stepLeafArea = 1.0e-6;
    const double ratioCenter = columnAeolian::evaluateAeolianVegetationStressRatio(transitionLeafArea);
    const double ratioLeft = columnAeolian::evaluateAeolianVegetationStressRatio(transitionLeafArea - stepLeafArea);
    const double ratioRight = columnAeolian::evaluateAeolianVegetationStressRatio(transitionLeafArea + stepLeafArea);
    const double slopeLeft = (ratioCenter - ratioLeft) / stepLeafArea;
    const double slopeRight = (ratioRight - ratioCenter) / stepLeafArea;
    const double slopeRelativeJump = std::abs(slopeRight - slopeLeft) / std::max(std::abs(slopeLeft), 1.0e-9);
    requireSimulationCondition(failures, slopeRelativeJump < 1.0e-4,
                               "Raupach-to-Okin transition is C^1 smooth across lambda=0.40");

    // Strict monotonic decrease and finite positive floor >= 0.08 across physical biomass [0..22 kg C/m^2] and LAI
    // through lambda >= 2.0.
    double previousRatio = 1.0;
    bool strictlyDecreasing = true;
    for (int step = 1; step <= 44; ++step) {
        const double biomass = 0.5 * static_cast<double>(step);
        const double leafArea = columnBiosphere::evaluateColumnVegetationTraits(biomass).leafAreaIndex;
        const double currentRatio = columnAeolian::evaluateAeolianVegetationStressRatio(leafArea);
        if (!std::isfinite(currentRatio) || currentRatio >= previousRatio ||
            currentRatio < columnAeolian::minimumAeolianVegetationStressRatio) {
            strictlyDecreasing = false;
            break;
        }
        previousRatio = currentRatio;
    }
    previousRatio = 1.0;
    for (int step = 1; step <= 40; ++step) {
        const double leafArea = 0.25 * static_cast<double>(step);
        const double currentRatio = columnAeolian::evaluateAeolianVegetationStressRatio(leafArea);
        if (!std::isfinite(currentRatio) || currentRatio >= previousRatio ||
            currentRatio < columnAeolian::minimumAeolianVegetationStressRatio) {
            strictlyDecreasing = false;
            break;
        }
        previousRatio = currentRatio;
    }
    const double steppeLeafArea = columnBiosphere::evaluateColumnVegetationTraits(2.0).leafAreaIndex;
    const double steppeRatio = columnAeolian::evaluateAeolianVegetationStressRatio(steppeLeafArea);
    const double forestLeafArea = columnBiosphere::evaluateColumnVegetationTraits(22.0).leafAreaIndex;
    const double forestRatio = columnAeolian::evaluateAeolianVegetationStressRatio(forestLeafArea);
    const double extremeRatio = columnAeolian::evaluateAeolianVegetationStressRatio(100.0);
    requireSimulationCondition(failures, strictlyDecreasing,
                               "Raupach-Okin R_veg is strictly decreasing and >= 0.08 across all biomass");
    requireSimulationCondition(failures,
                               std::isfinite(forestRatio) &&
                                   forestRatio >= columnAeolian::minimumAeolianVegetationStressRatio &&
                                   forestRatio < steppeRatio &&
                                   std::abs(extremeRatio - columnAeolian::minimumAeolianVegetationStressRatio) < 1.0e-9,
                               "closed canopy B=22 and extreme LAI stay finite >= 0.08 without NaN/div0");

    // 2. Controlled A/B aeolian transport & macro deflation test: hyper-arid desert (B=0) vs vegetated steppe (B=2).
    auto built = buildBaseRockCyclePlanet(2U, 300.0, true);
    requireSimulationCondition(failures, built.has_value(), "build base planet for aeolian biotic A/B test");
    if (!built) {
        return;
    }
    auto desertPlanet = std::move(*built);
    const auto& grid = *desertPlanet.grid;
    const std::uint32_t cellCount = desertPlanet.columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const double felsicMeters = 20'000.0 + 14'000.0 * std::max(0.0, grid.cellDirections[cellIndex].coordinateX);
        configureColumnCrustAndThermalState(desertPlanet, cellIndex, 7'000.0, felsicMeters, 340.0, 300.0);
        desertPlanet.waterMassKilograms[cellIndex] = 0.0;
        desertPlanet.soilRegolithMassKilograms[cellIndex] =
            0.8 * area * planetColumns::soilRegolithDensityKilogramsPerCubicMeter;
    }
    planetColumns::computeColumnIsostasy(desertPlanet);

    auto steppePlanet = desertPlanet;
    steppePlanet.parameters.enableBiosphere = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        steppePlanet.vegetationCarbonMassKilograms[cellIndex] = 2.0 * grid.cellAreasSquareMeters[cellIndex];
    }
    auto abioticControl = steppePlanet;
    abioticControl.parameters.enableBiosphere = false;

    columnHydrosphere::PlanetarySurfaceWindField windField{};
    windField.windSpeedTenMetersPerSecond.assign(cellCount, 12.0f);
    windField.windEastMetersPerSecond.assign(cellCount, 12.0f);
    windField.windNorthMetersPerSecond.assign(cellCount, 0.0f);

    columnHydrosphere::ColumnHydrologicDrainageSnapshot dryDrainage{};
    dryDrainage.grossPrecipitationMetersPerSecond.assign(cellCount, 0.0f);
    dryDrainage.budykoAridityIndex.assign(cellCount, 10.0f);
    dryDrainage.equilibriumSnowIceFraction.assign(cellCount, 0.0f);
    dryDrainage.equilibriumGlacierFraction.assign(cellCount, 0.0f);

    const auto desertTransport =
        columnAeolian::evaluateColumnAeolianTransport(desertPlanet, windField, dryDrainage, 0.0, nullptr);
    const auto abioticTransport =
        columnAeolian::evaluateColumnAeolianTransport(abioticControl, windField, dryDrainage, 0.0, nullptr);
    const auto steppeTransport =
        columnAeolian::evaluateColumnAeolianTransport(steppePlanet, windField, dryDrainage, 0.0, nullptr);

    const double thresholdLift =
        static_cast<double>(steppeTransport.moistureInhibitedThresholdVelocityMetersPerSecond[0U]) /
        std::max(static_cast<double>(desertTransport.moistureInhibitedThresholdVelocityMetersPerSecond[0U]), 1.0e-12);
    const double expectedSteppeLift = 1.0 / steppeRatio;
    requireSimulationNear(failures, "vegetated steppe raises aeolian fluid threshold by 1/R_veg", thresholdLift,
                          expectedSteppeLift, 1.0e-3, "x");
    requireSimulationCondition(
        failures,
        desertTransport.moistureInhibitedThresholdVelocityMetersPerSecond ==
                abioticTransport.moistureInhibitedThresholdVelocityMetersPerSecond &&
            desertTransport.localSaltationMassFluxKilogramsPerMeterSecond ==
                abioticTransport.localSaltationMassFluxKilogramsPerMeterSecond,
        "enableBiosphere=false and hyper-arid B=0 preserve exact bitwise aeolian transport parity");
    requireSimulationCondition(failures,
                               desertTransport.localSaltationMassFluxKilogramsPerMeterSecond[0U] > 0.0f &&
                                   steppeTransport.localSaltationMassFluxKilogramsPerMeterSecond[0U] <
                                       0.05f * desertTransport.localSaltationMassFluxKilogramsPerMeterSecond[0U],
                               "vegetated steppe sharply suppresses saltation flux relative to barren desert");

    // Macro aeolian transport & top-down soil deflation check (1T == 4T + conservation).
    const time::PhysicalInterval aeolianInterval{0,
                                                 static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear)};
    auto desertEvolved = desertPlanet;
    auto steppeEvolved = steppePlanet;
    auto desertParallel = desertPlanet;
    const double initialSilicate = sumVectorCompensated(desertEvolved.basaltMassKilograms) +
                                   sumVectorCompensated(desertEvolved.felsicMassKilograms);
    const double initialEnergy = sumVectorCompensated(desertEvolved.crustInternalEnergyJoules);
    const double initialSoil = sumVectorCompensated(desertEvolved.soilRegolithMassKilograms);

    core::WorkQueue workQueue(4U);
    const auto desertStep =
        columnAeolian::evolveColumnAeolian(desertEvolved, aeolianInterval, std::stop_token{}, nullptr);
    const auto desertParallelStep =
        columnAeolian::evolveColumnAeolian(desertParallel, aeolianInterval, std::stop_token{}, &workQueue);
    const auto steppeStep =
        columnAeolian::evolveColumnAeolian(steppeEvolved, aeolianInterval, std::stop_token{}, nullptr);
    requireSimulationCondition(failures,
                               desertStep.has_value() && desertParallelStep.has_value() && steppeStep.has_value(),
                               "aeolian evolution desert 1T/4T and vegetated steppe succeed");
    if (!desertStep || !steppeStep) {
        return;
    }

    const double finalSilicate = sumVectorCompensated(desertEvolved.basaltMassKilograms) +
                                 sumVectorCompensated(desertEvolved.felsicMassKilograms);
    const double finalEnergy = sumVectorCompensated(desertEvolved.crustInternalEnergyJoules);
    const double finalSoil = sumVectorCompensated(desertEvolved.soilRegolithMassKilograms);
    const double silicateDrift = std::abs(finalSilicate - initialSilicate) / std::max(initialSilicate, 1.0);
    const double energyDrift = std::abs(finalEnergy - initialEnergy) / std::max(initialEnergy, 1.0);
    const double macroMobilityRatio =
        steppeStep->transportedCrustMassKilograms / std::max(desertStep->transportedCrustMassKilograms, 1.0);
    std::printf("[biotic-geomorphology] aeolian A/B: steppeR=%.4f thresholdLift=%.2fx desertMass=%.3e kg "
                "steppeMass=%.3e kg mobilityRatio=%.5f soilDeflated=%.3e kg silicateDrift=%.2e energyDrift=%.2e\n",
                steppeRatio, thresholdLift, desertStep->transportedCrustMassKilograms,
                steppeStep->transportedCrustMassKilograms, macroMobilityRatio, initialSoil - finalSoil, silicateDrift,
                energyDrift);

    requireSimulationCondition(failures, macroMobilityRatio < 0.01,
                               "vegetated steppe macro aeolian mobility drops by > 99% via R_veg^3");
    requireSimulationCondition(failures, finalSoil < initialSoil,
                               "aeolian deflation strips surficial soil cleanly on bare desert slopes");
    requireSimulationCondition(failures, silicateDrift < 1.0e-13 && energyDrift < 1.0e-13,
                               "aeolian soil deflation conserves silicate mass and crustal energy to < 1e-13");
    requireSimulationCondition(failures, verifySiliciclasticSubPartitionInvariant(desertEvolved),
                               "aeolian soil deflation preserves coarse + fine + soil <= basalt + felsic");
    requireSimulationCondition(failures, bitwiseRockCycleArraysEqual(desertEvolved, desertParallel),
                               "aeolian soil deflation preserves 1T == 4T exact bitwise parity");
}

void checkGabetRoeringBioturbationSoilCreep(int& failures) {
    // 1. Direct Gabet/Roering fauna O2 gate & nonlinear slope acceleration checks.
    requireSimulationNear(failures, "fauna O2 gate is 0 at 0 Pa",
                          columnErosion::evaluateBioturbationFaunaOxygenFactor(0.0), 0.0, 1.0e-15, "");
    requireSimulationNear(failures, "fauna O2 gate is 0 at 500 Pa",
                          columnErosion::evaluateBioturbationFaunaOxygenFactor(500.0), 0.0, 1.0e-15, "");
    requireSimulationNear(failures, "fauna O2 gate is 1 at 4000 Pa",
                          columnErosion::evaluateBioturbationFaunaOxygenFactor(4'000.0), 1.0, 1.0e-15, "");

    const double anoxicDiffusivity =
        columnErosion::evaluateBioturbationEffectiveDiffusivitySquareMetersPerSecond(4.0, 0.8, 0.0);
    const double oxicDiffusivity = columnErosion::evaluateBioturbationEffectiveDiffusivitySquareMetersPerSecond(
        4.0, 0.8, atmosphereState::earthReferenceOxygenPartialPressurePascals);
    const double bareDiffusivity = columnErosion::evaluateBioturbationEffectiveDiffusivitySquareMetersPerSecond(
        0.0, 0.8, atmosphereState::earthReferenceOxygenPartialPressurePascals);
    requireSimulationNear(failures, "bioturbation diffusivity is 0 on barren B=0 land", bareDiffusivity, 0.0, 1.0e-18,
                          "m^2/s");
    requireSimulationNear(failures, "oxic/anoxic bioturbation diffusivity ratio is exact 1 / 0.15",
                          oxicDiffusivity / anoxicDiffusivity, 1.0 / 0.15, 1.0e-12, "x");

    const double gentleFlux =
        columnErosion::evaluateBioturbationNonlinearSlopeFluxSquareMetersPerSecond(oxicDiffusivity, 0.1);
    const double steepFlux =
        columnErosion::evaluateBioturbationNonlinearSlopeFluxSquareMetersPerSecond(oxicDiffusivity, 1.0);
    const double supercriticalFlux =
        columnErosion::evaluateBioturbationNonlinearSlopeFluxSquareMetersPerSecond(oxicDiffusivity, 2.5);
    const double extremeFlux =
        columnErosion::evaluateBioturbationNonlinearSlopeFluxSquareMetersPerSecond(oxicDiffusivity, 1.0e6);
    requireSimulationCondition(failures, steepFlux > 25.0 * gentleFlux,
                               "Roering nonlinear denominator accelerates flux steeply near S_c = 1.2");
    requireSimulationNear(failures, "supercritical slope flux caps denominator smoothly at 0.10 (10x)",
                          supercriticalFlux / (oxicDiffusivity * 2.5), 10.0, 1.0e-12, "x");
    requireSimulationCondition(failures, std::isfinite(extremeFlux) && extremeFlux > 0.0,
                               "extreme slope gradient stays finite with zero overflow or NaN");

    // 2. Controlled Voronoi ridge-to-valley bioturbation creep A/B test (anoxic vs oxic, 1T == 4T, exact conservation).
    auto built = buildBaseRockCyclePlanet(2U, 290.0, true);
    requireSimulationCondition(failures, built.has_value(), "build base planet for bioturbation creep test");
    if (!built) {
        return;
    }
    auto basePlanet = std::move(*built);
    const auto& grid = *basePlanet.grid;
    const std::uint32_t cellCount = basePlanet.columnCount();
    constexpr double soilDensity = planetColumns::soilRegolithDensityKilogramsPerCubicMeter;

    // Pick cell 0 as a high soil-mantled vegetated ridge and its first neighbor as a low bare dry valley.
    const std::uint32_t ridgeCell = 0U;
    const std::uint32_t valleyCell = grid.cellNeighborIndices[ridgeCell][0U];
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const bool isRidge = (cellIndex == ridgeCell);
        configureColumnCrustAndThermalState(basePlanet, cellIndex, 7'000.0, isRidge ? 32'000.0 : 18'000.0, 340.0,
                                            290.0);
        basePlanet.waterMassKilograms[cellIndex] = 0.0;
        basePlanet.soilRegolithMassKilograms[cellIndex] =
            isRidge ? (1.0 * area * soilDensity) : (0.1 * area * soilDensity);
        basePlanet.vegetationCarbonMassKilograms[cellIndex] = isRidge ? (6.0 * area) : 0.0;
    }
    planetColumns::computeColumnIsostasy(basePlanet);

    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(basePlanet.edgeCount());
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    const std::size_t edgeChunkCount =
        planetColumns::computeDeterministicChunkCount(basePlanet.edgeCount(), edgeChunkSize);
    columnErosion::ColumnErosionWorkspace workspace{};
    workspace.resize(cellCount, basePlanet.edgeCount(), cellChunkCount, edgeChunkCount);

    const double stepDurationSeconds = 5.0e6 * chronology::secondsPerJulianYear;

    auto anoxicPlanet = basePlanet;
    anoxicPlanet.parameters.enableBiosphere = true;

    auto oxicSingle = basePlanet;
    oxicSingle.parameters.enableBiosphere = true;
    const double planetArea = 4.0 * std::numbers::pi * oxicSingle.parameters.referenceRadiusMeters *
                              oxicSingle.parameters.referenceRadiusMeters;
    const double planetGravity = oxicSingle.parameters.surfaceGravityMetersPerSecondSquared;
    oxicSingle.atmosphere.atmosphericOxygenMassKilograms =
        (atmosphereState::earthReferenceOxygenPartialPressurePascals * planetArea) / planetGravity;
    oxicSingle.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
        columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(oxicSingle.atmosphere, 290.0, 1200.0);
    columnAtmosphere::refreshDerivedAtmosphereState(oxicSingle.atmosphere, planetGravity, planetArea, 290.0);
    auto oxicParallel = oxicSingle;

    auto disabledPlanet = oxicSingle;
    disabledPlanet.parameters.enableBiosphere = false;

    const double initialSilicate =
        sumVectorCompensated(oxicSingle.basaltMassKilograms) + sumVectorCompensated(oxicSingle.felsicMassKilograms);
    const double initialSoil = sumVectorCompensated(oxicSingle.soilRegolithMassKilograms);
    const double initialEnergy = sumVectorCompensated(oxicSingle.crustInternalEnergyJoules);
    const double initialRidgeSoil = oxicSingle.soilRegolithMassKilograms[ridgeCell];
    const double initialValleySoil = oxicSingle.soilRegolithMassKilograms[valleyCell];

    const auto disabledResult = columnErosion::evaluateColumnBioturbationCreep(
        disabledPlanet, *compactGeometry, stepDurationSeconds, cellChunkSize, edgeChunkSize, workspace, nullptr);
    const auto anoxicResult = columnErosion::evaluateColumnBioturbationCreep(
        anoxicPlanet, *compactGeometry, stepDurationSeconds, cellChunkSize, edgeChunkSize, workspace, nullptr);
    const auto oxicResult = columnErosion::evaluateColumnBioturbationCreep(
        oxicSingle, *compactGeometry, stepDurationSeconds, cellChunkSize, edgeChunkSize, workspace, nullptr);
    planetColumns::computeColumnIsostasy(oxicSingle, nullptr);
    core::WorkQueue workQueue(4U);
    const auto oxicParallelResult = columnErosion::evaluateColumnBioturbationCreep(
        oxicParallel, *compactGeometry, stepDurationSeconds, cellChunkSize, edgeChunkSize, workspace, &workQueue);
    planetColumns::computeColumnIsostasy(oxicParallel, &workQueue);

    const double finalSilicate =
        sumVectorCompensated(oxicSingle.basaltMassKilograms) + sumVectorCompensated(oxicSingle.felsicMassKilograms);
    const double finalSoil = sumVectorCompensated(oxicSingle.soilRegolithMassKilograms);
    const double finalEnergy = sumVectorCompensated(oxicSingle.crustInternalEnergyJoules);
    const double silicateDrift = std::abs(finalSilicate - initialSilicate) / std::max(initialSilicate, 1.0);
    const double soilDrift = std::abs(finalSoil - initialSoil) / std::max(initialSoil, 1.0);
    const double energyDrift = std::abs(finalEnergy - initialEnergy) / std::max(initialEnergy, 1.0);
    const double oxicToAnoxicRatio =
        oxicResult.transportedSoilMassKilograms / std::max(anoxicResult.transportedSoilMassKilograms, 1.0);

    std::printf("[biotic-geomorphology] bioturbation creep: anoxic=%.3e kg oxic=%.3e kg ratio=%.3fx "
                "ridgeSoilDelta=%.3e kg valleySoilDelta=+%.3e kg drifts=(sil=%.2e soil=%.2e E=%.2e)\n",
                anoxicResult.transportedSoilMassKilograms, oxicResult.transportedSoilMassKilograms, oxicToAnoxicRatio,
                oxicSingle.soilRegolithMassKilograms[ridgeCell] - initialRidgeSoil,
                oxicSingle.soilRegolithMassKilograms[valleyCell] - initialValleySoil, silicateDrift, soilDrift,
                energyDrift);

    requireSimulationCondition(failures,
                               disabledResult.transportedSoilMassKilograms == 0.0 &&
                                   disabledResult.activeEdgeCount == 0U &&
                                   bitwiseRockCycleArraysEqual(disabledPlanet, basePlanet),
                               "enableBiosphere=false keeps bioturbation creep exact zero no-op");
    requireSimulationCondition(failures,
                               oxicResult.transportedSoilMassKilograms > 0.0 && oxicResult.activeEdgeCount > 0U &&
                                   oxicSingle.soilRegolithMassKilograms[ridgeCell] < initialRidgeSoil &&
                                   oxicSingle.soilRegolithMassKilograms[valleyCell] > initialValleySoil,
                               "oxic bioturbation creeps soil from ridge into downslope valley");
    requireSimulationNear(failures, "oxic aerobic fauna creeps ~6.67x faster than anoxic root-heave baseline",
                          oxicToAnoxicRatio, 1.0 / 0.15, 1.0e-3, "x");
    requireSimulationCondition(failures, silicateDrift < 1.0e-14 && soilDrift < 1.0e-14 && energyDrift < 1.0e-14,
                               "bioturbation creep conserves silicate mass, soil mass, and crustal energy to < 1e-14");
    requireSimulationCondition(failures, verifySiliciclasticSubPartitionInvariant(oxicSingle),
                               "bioturbation creep preserves coarse + fine + soil <= basalt + felsic");
    requireSimulationCondition(failures, planetColumns::validatePlanetColumnsState(oxicSingle).has_value(),
                               "bioturbation creep leaves valid PlanetColumns fields");
    requireSimulationCondition(failures,
                               bitwiseRockCycleArraysEqual(oxicSingle, oxicParallel) &&
                                   oxicResult.activeEdgeCount == oxicParallelResult.activeEdgeCount,
                               "bioturbation creep preserves 1T == 4T exact bitwise parity");

    // 3. Positivity limiter check under thin donor soil and huge timestep.
    auto thinSoilPlanet = basePlanet;
    thinSoilPlanet.parameters.enableBiosphere = true;
    thinSoilPlanet.atmosphere.oxygenPartialPressurePascals =
        atmosphereState::earthReferenceOxygenPartialPressurePascals;
    thinSoilPlanet.soilRegolithMassKilograms[ridgeCell] = 1.0e6; // very thin soil forcing donor outflow limiter
    const double thinInitialSoil = sumVectorCompensated(thinSoilPlanet.soilRegolithMassKilograms);
    const auto thinResult = columnErosion::evaluateColumnBioturbationCreep(
        thinSoilPlanet, *compactGeometry, 1.0e12 * chronology::secondsPerJulianYear, cellChunkSize, edgeChunkSize,
        workspace, nullptr);
    const double thinFinalSoil = sumVectorCompensated(thinSoilPlanet.soilRegolithMassKilograms);
    requireSimulationCondition(failures,
                               thinResult.transportedSoilMassKilograms > 0.0 &&
                                   thinSoilPlanet.soilRegolithMassKilograms[ridgeCell] >= 0.49 * 1.0e6 &&
                                   std::abs(thinFinalSoil - thinInitialSoil) / std::max(thinInitialSoil, 1.0) <
                                       1.0e-14 &&
                                   verifySiliciclasticSubPartitionInvariant(thinSoilPlanet),
                               "bioturbation donor outflow limiter caps outgoing soil cleanly with exact conservation");

    // 4. Frozen, ice/snow/glacier-covered, molten, and submerged columns produce exact zero bioturbation creep,
    //    while partial cryosphere cover scales flux smoothly.
    const auto runBlockedCase = [&](planetColumns::PlanetColumns candidate,
                                    const columnHydrosphere::HydrosphereErosionClimateContext* climatePointer) {
        return columnErosion::evaluateColumnBioturbationCreep(candidate, *compactGeometry, stepDurationSeconds,
                                                              cellChunkSize, edgeChunkSize, workspace, nullptr,
                                                              climatePointer);
    };

    auto frozenPlanet = oxicSingle;
    frozenPlanet.soilRegolithMassKilograms[ridgeCell] = 1.0 * grid.cellAreasSquareMeters[ridgeCell] * soilDensity;
    frozenPlanet.surfaceTemperatureKelvin[ridgeCell] = 260.0;
    const auto frozenResult = runBlockedCase(frozenPlanet, nullptr);

    auto surfaceIcePlanet = oxicSingle;
    surfaceIcePlanet.soilRegolithMassKilograms[ridgeCell] = 1.0 * grid.cellAreasSquareMeters[ridgeCell] * soilDensity;
    surfaceIcePlanet.surfaceIceFraction[ridgeCell] = 1.0;
    const auto surfaceIceResult = runBlockedCase(surfaceIcePlanet, nullptr);

    auto snowClimate = buildUniformHumidClimateContext(cellCount, 0.0, 0.0);
    snowClimate.equilibriumSnowIceFraction[ridgeCell] = 1.0f;
    const auto snowCoveredResult = runBlockedCase(basePlanet, &snowClimate);
    auto snowCoveredOxic = oxicSingle;
    snowCoveredOxic.soilRegolithMassKilograms[ridgeCell] = 1.0 * grid.cellAreasSquareMeters[ridgeCell] * soilDensity;
    const auto snowCoveredOxicResult = runBlockedCase(snowCoveredOxic, &snowClimate);

    auto glacierClimate = buildUniformHumidClimateContext(cellCount, 0.0, 0.0);
    glacierClimate.equilibriumGlacierFraction[ridgeCell] = 1.0f;
    const auto glacierCoveredResult = runBlockedCase(snowCoveredOxic, &glacierClimate);

    auto partialSnowClimate = buildUniformHumidClimateContext(cellCount, 0.0, 0.0);
    partialSnowClimate.equilibriumSnowIceFraction[ridgeCell] = 0.5f;
    auto warmBaselinePlanet = basePlanet;
    warmBaselinePlanet.parameters.enableBiosphere = true;
    warmBaselinePlanet.atmosphere.oxygenPartialPressurePascals =
        atmosphereState::earthReferenceOxygenPartialPressurePascals;
    auto partialSnowPlanet = warmBaselinePlanet;
    const auto warmBaselineResult = runBlockedCase(warmBaselinePlanet, nullptr);
    const auto partialSnowResult = runBlockedCase(partialSnowPlanet, &partialSnowClimate);

    auto hotMoltenPlanet = snowCoveredOxic;
    hotMoltenPlanet.surfaceTemperatureKelvin[ridgeCell] = 600.0;
    const auto hotMoltenResult = runBlockedCase(hotMoltenPlanet, nullptr);

    auto liquidMeltPlanet = snowCoveredOxic;
    liquidMeltPlanet.surfaceLiquidFraction[ridgeCell] = 0.08;
    liquidMeltPlanet.lithosphereThicknessMeters[ridgeCell] = 2'000.0;
    const auto liquidMeltResult = runBlockedCase(liquidMeltPlanet, nullptr);

    auto deepLowerCrustMeltPlanet = snowCoveredOxic;
    deepLowerCrustMeltPlanet.surfaceLiquidFraction[ridgeCell] = 0.30;
    deepLowerCrustMeltPlanet.lithosphereThicknessMeters[ridgeCell] = 80'000.0;
    const auto deepLowerCrustMeltResult = runBlockedCase(deepLowerCrustMeltPlanet, nullptr);

    auto submergedRidgePlanet = snowCoveredOxic;
    submergedRidgePlanet.waterMassKilograms[ridgeCell] =
        10.0 * grid.cellAreasSquareMeters[ridgeCell] * planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    const auto submergedRidgeResult = runBlockedCase(submergedRidgePlanet, nullptr);

    requireSimulationCondition(
        failures,
        frozenResult.transportedSoilMassKilograms == 0.0 && frozenResult.activeEdgeCount == 0U &&
            surfaceIceResult.transportedSoilMassKilograms == 0.0 && surfaceIceResult.activeEdgeCount == 0U &&
            snowCoveredResult.transportedSoilMassKilograms == 0.0 &&
            snowCoveredOxicResult.transportedSoilMassKilograms == 0.0 && snowCoveredOxicResult.activeEdgeCount == 0U &&
            glacierCoveredResult.transportedSoilMassKilograms == 0.0 && glacierCoveredResult.activeEdgeCount == 0U &&
            hotMoltenResult.transportedSoilMassKilograms == 0.0 && hotMoltenResult.activeEdgeCount == 0U &&
            liquidMeltResult.transportedSoilMassKilograms == 0.0 && liquidMeltResult.activeEdgeCount == 0U &&
            deepLowerCrustMeltResult.transportedSoilMassKilograms > 0.0 &&
            deepLowerCrustMeltResult.activeEdgeCount > 0U && submergedRidgeResult.transportedSoilMassKilograms == 0.0 &&
            submergedRidgeResult.activeEdgeCount == 0U,
        "bioturbation creep is strictly zero on frozen, ice/snow/glacier-covered, surface-molten, and submerged "
        "columns while persisting above deep lower-crustal melt beneath an 80 km conductive lid");
    requireSimulationNear(failures, "partial 50% snow cover halves bioturbation soil creep smoothly",
                          partialSnowResult.transportedSoilMassKilograms /
                              std::max(warmBaselineResult.transportedSoilMassKilograms, 1.0),
                          0.5, 1.0e-3, "x");
}

void checkCoastalAbrasionTopDownSoilStripping(int& failures) {
    auto built = buildBaseRockCyclePlanet(2U, 294.0, true);
    requireSimulationCondition(failures, built.has_value(), "build base planet for coastal soil stripping test");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    constexpr double soilDensity = planetColumns::soilRegolithDensityKilogramsPerCubicMeter;
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const double surfaceTemperature = 276.0 + 28.0 * (1.0 - std::abs(direction.coordinateY));
        if (direction.coordinateX > 0.15) {
            configureColumnCrustAndThermalState(columns, cellIndex, 7'000.0, 26'000.0, 380.0, surfaceTemperature);
            columns.waterMassKilograms[cellIndex] = 0.0;
            columns.brittleDamage[cellIndex] = 0.50;
            columns.soilRegolithMassKilograms[cellIndex] = 4.0 * area * soilDensity;
        } else {
            configureColumnCrustAndThermalState(columns, cellIndex, 7'000.0, 0.0, 380.0, surfaceTemperature);
            columns.waterMassKilograms[cellIndex] = 2'000.0 * area * waterDensity;
            columns.soilRegolithMassKilograms[cellIndex] = 0.0;
        }
    }
    planetColumns::computeColumnIsostasy(columns);

    const double initialSilicate =
        sumVectorCompensated(columns.basaltMassKilograms) + sumVectorCompensated(columns.felsicMassKilograms);
    const double initialEnergy = sumVectorCompensated(columns.crustInternalEnergyJoules);
    const double initialLandSoil = sumVectorCompensated(columns.soilRegolithMassKilograms);
    double initialMarineFine = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (columns.waterMassKilograms[cellIndex] > 0.0) {
            initialMarineFine += columns.fineSiliciclasticMassKilograms[cellIndex];
        }
    }

    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(columns.edgeCount());
    columnErosion::ColumnErosionWorkspace workspace{};
    workspace.resize(cellCount, columns.edgeCount(),
                     planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize),
                     planetColumns::computeDeterministicChunkCount(columns.edgeCount(), edgeChunkSize));
    const auto coastalResult = columnErosion::evaluateCoastalWaveAbrasion(
        columns, *compactGeometry, 0.0, 2.0e6 * chronology::secondsPerJulianYear, cellChunkSize, edgeChunkSize,
        workspace, nullptr);

    const double finalSilicate =
        sumVectorCompensated(columns.basaltMassKilograms) + sumVectorCompensated(columns.felsicMassKilograms);
    const double finalEnergy = sumVectorCompensated(columns.crustInternalEnergyJoules);
    const double finalLandSoil = sumVectorCompensated(columns.soilRegolithMassKilograms);
    double finalMarineFine = 0.0;
    bool marineHasSoil = false;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (columns.waterMassKilograms[cellIndex] > 0.0) {
            finalMarineFine += columns.fineSiliciclasticMassKilograms[cellIndex];
            if (columns.soilRegolithMassKilograms[cellIndex] > 0.0) {
                marineHasSoil = true;
            }
        }
    }
    const double silicateDrift = std::abs(finalSilicate - initialSilicate) / std::max(initialSilicate, 1.0);
    const double energyDrift = std::abs(finalEnergy - initialEnergy) / std::max(initialEnergy, 1.0);
    requireSimulationCondition(
        failures,
        coastalResult.transportedCrustMassKilograms > 0.0 && finalLandSoil < initialLandSoil && !marineHasSoil &&
            finalMarineFine > initialMarineFine + (initialLandSoil - finalLandSoil) * 0.999 &&
            silicateDrift < 1.0e-13 && energyDrift < 1.0e-13 && verifySiliciclasticSubPartitionInvariant(columns) &&
            planetColumns::validatePlanetColumnsState(columns).has_value(),
        "coastal wave abrasion strips land donor soil top-down into marine fine mud with exact conservation");
}

} // namespace

int runColumnBioticGeomorphologyTests() {
    int failures = 0;
    checkFluvialBioticAttenuationAndSoilStripping(failures);
    checkRaupachOkinAeolianStabilization(failures);
    checkGabetRoeringBioturbationSoilCreep(failures);
    checkCoastalAbrasionTopDownSoilStripping(failures);
    return failures;
}

} // namespace derivean::simulation::test
