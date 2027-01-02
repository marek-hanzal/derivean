// Cohesive core unit test suite for Milestone 4A rock-cycle lithology, diagenesis, carbonate closure, extrusive
// volcanic edifices, hydrologic edifice decay, evaporite playas, and Hallet glacial fjord overdeepening (751 lines).
#include "RockCycleTestHelpers.hpp"
#include "SimulationTestSupport.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/DistributeSpatialCrustCarbonate.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"
#include "column-erosion/fn/EvaluateColumnLithologyErodibility.hpp"
#include "column-erosion/fn/EvolveColumnSedimentDiagenesis.hpp"
#include "column-erosion/fn/EvolveColumnSurfaceErosion.hpp"
#include "column-hydrosphere/fn/EvolveColumnHydrosphere.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "column-tectonics/constant/ColumnTectonicsMagmatismConstants.hpp"
#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::test {
namespace {

void checkMarsLikeColdDryZeroControls(int& failures) {
    auto built = rockCycle::buildBaseRockCyclePlanet(3U, 210.0, true);
    requireSimulationCondition(failures, built.has_value(), "Mars-like cold dry test planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    rockCycle::configureTemperateNitrogenCarbonDioxideAtmosphere(columns, 600.0, 20.0, 210.0);
    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear)},
    };
    const columnAtmosphere::VolcanicAtmosphereForcing zeroForcing{};
    auto atmosphereResult = columnAtmosphere::evolveColumnAtmosphere(columns, interval, zeroForcing, {});
    columnHydrosphere::HydrosphereErosionClimateContext climateContext{};
    auto hydrosphereResult =
        columnHydrosphere::evolveColumnHydrosphere(columns, interval, {}, nullptr, true, &climateContext);
    auto erosionResult = columnErosion::evolveColumnSurfaceErosion(columns, interval, climateContext, {});
    requireSimulationCondition(
        failures,
        atmosphereResult.has_value() && hydrosphereResult.has_value() && erosionResult.has_value() &&
            atmosphereResult->weatheredCarbonDioxideMassKilograms == 0.0 &&
            rockCycle::sumVectorCompensated(columns.crustCarbonateCarbonDioxideMassKilograms) == 0.0 &&
            erosionResult->glacialTransportedCrustMassKilograms == 0.0 &&
            erosionResult->activeGlacialColumnCount == 0U &&
            rockCycle::sumVectorCompensated(columns.glacialErosionDepthMeters) == 0.0,
        "Mars-like cold dry world produces exact 0.0 glacial erosion and 0.0 carbonate shelf deposition");

    // Cold-based polar ice sheet (T = 225 K < 245 K sliding threshold) with thick glacier cover produces 0.0 abrasion.
    const std::uint32_t cellCount = columns.columnCount();
    rockCycle::configureColumnCrustAndThermalState(columns, 0U, 7'000.0, 35'000.0, 400.0, 225.0);
    for (std::uint32_t cellIndex = 1U; cellIndex < cellCount; ++cellIndex) {
        columns.surfaceTemperatureKelvin[cellIndex] = 225.0;
    }
    planetColumns::computeColumnIsostasy(columns);
    columnHydrosphere::HydrosphereErosionClimateContext coldGlacierClimate{};
    coldGlacierClimate.subBoilingMask.assign(cellCount, 1U);
    coldGlacierClimate.grossPrecipitationMetersPerSecond.assign(cellCount, 0.0);
    coldGlacierClimate.potentialEvaporationMetersPerSecond.assign(cellCount, 0.0);
    coldGlacierClimate.equilibriumGlacierFraction.assign(cellCount, 0.90F);
    coldGlacierClimate.snowfallMassBalanceMetersPerSecond.assign(cellCount, 0.5 / chronology::secondsPerJulianYear);
    coldGlacierClimate.valid = true;
    auto coldGlacierErosion = columnErosion::evolveColumnSurfaceErosion(columns, interval, coldGlacierClimate, {});
    requireSimulationCondition(
        failures, coldGlacierErosion.has_value() && coldGlacierErosion->glacialTransportedCrustMassKilograms == 0.0,
        "Cold-based frozen ice sheet (T = 225 K < 245 K) produces exact 0.0 glacial abrasion");
}

void checkTemperateGlacialFjordOverdeepening(int& failures) {
    auto built = rockCycle::buildBaseRockCyclePlanet(3U, 266.0, false);
    requireSimulationCondition(failures, built.has_value(), "Glacial fjord test planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    columns.elapsedSeconds = chronology::planetGenerationEnd.epochSeconds;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::uint32_t mountainCell = 0U;
    const std::uint32_t fjordCell = grid.cellNeighborIndices[mountainCell][0U];
    std::uint32_t oceanCell = cellCount;
    for (std::uint8_t slot = 0U; slot < grid.cellPolygonVertexCounts[fjordCell]; ++slot) {
        const std::uint32_t candidate = grid.cellNeighborIndices[fjordCell][slot];
        if (candidate != mountainCell) {
            oceanCell = candidate;
            break;
        }
    }
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        rockCycle::configureColumnCrustAndThermalState(columns, cellIndex, 7'000.0, 0.0, 420.0, 268.0);
        columns.waterMassKilograms[cellIndex] = 2'800.0 * grid.cellAreasSquareMeters[cellIndex] * waterDensity;
    }
    for (std::uint8_t slot = 0U; slot < grid.cellPolygonVertexCounts[mountainCell]; ++slot) {
        const std::uint32_t neighbor = grid.cellNeighborIndices[mountainCell][slot];
        if (neighbor != fjordCell) {
            rockCycle::configureColumnCrustAndThermalState(columns, neighbor, 7'000.0, 42'000.0, 420.0, 260.0);
            columns.waterMassKilograms[neighbor] = 0.0;
        }
    }
    for (std::uint8_t slot = 0U; slot < grid.cellPolygonVertexCounts[fjordCell]; ++slot) {
        const std::uint32_t neighbor = grid.cellNeighborIndices[fjordCell][slot];
        if (neighbor != oceanCell && neighbor != mountainCell) {
            rockCycle::configureColumnCrustAndThermalState(columns, neighbor, 7'000.0, 32'000.0, 420.0, 263.0);
            columns.waterMassKilograms[neighbor] = 0.0;
        }
    }
    rockCycle::configureColumnCrustAndThermalState(columns, mountainCell, 7'000.0, 38'000.0, 420.0, 263.0);
    // 15.8 km felsic + 7 km basalt stands ~+300 m above the 2,800 m ocean at bulk continental density 2,830 kg/m^3.
    rockCycle::configureColumnCrustAndThermalState(columns, fjordCell, 7'000.0, 15'800.0, 420.0, 266.0);
    columns.waterMassKilograms[mountainCell] = 0.0;
    columns.waterMassKilograms[fjordCell] = 0.0;
    columns.brittleDamage[fjordCell] = 0.70;
    planetColumns::computeColumnIsostasy(columns);

    const double seaLevelElevation =
        columns.elevationMeters[oceanCell] +
        columns.waterMassKilograms[oceanCell] / (grid.cellAreasSquareMeters[oceanCell] * waterDensity);
    const double fjordElevationBefore = columns.elevationMeters[fjordCell];
    const double oceanSilicateBefore = columns.basaltMassKilograms[oceanCell] + columns.felsicMassKilograms[oceanCell];
    const auto balanceBefore = planetColumns::computePlanetColumnBalance(columns);

    columnHydrosphere::HydrosphereErosionClimateContext climate{};
    climate.subBoilingMask.assign(cellCount, 1U);
    climate.grossPrecipitationMetersPerSecond.assign(cellCount, 0.0);
    climate.potentialEvaporationMetersPerSecond.assign(cellCount, 0.0);
    climate.equilibriumGlacierFraction.assign(cellCount, 0.0F);
    climate.snowfallMassBalanceMetersPerSecond.assign(cellCount, 0.0);
    climate.equilibriumGlacierFraction[mountainCell] = 0.90F;
    climate.snowfallMassBalanceMetersPerSecond[mountainCell] = 1.0 / chronology::secondsPerJulianYear;
    climate.equilibriumGlacierFraction[fjordCell] = 0.75F;
    climate.snowfallMassBalanceMetersPerSecond[fjordCell] = 0.8 / chronology::secondsPerJulianYear;
    climate.valid = true;

    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear)},
    };
    auto summary = columnErosion::evolveColumnSurfaceErosion(columns, interval, climate, {});
    const double oceanSilicateAfter = columns.basaltMassKilograms[oceanCell] + columns.felsicMassKilograms[oceanCell];
    const double oceanMoraineSediment =
        columns.coarseSiliciclasticMassKilograms[oceanCell] + columns.fineSiliciclasticMassKilograms[oceanCell];
    auto verified = planetColumns::verifyPlanetColumnStepFromBalance(balanceBefore, columns);
    requireSimulationCondition(
        failures,
        summary.has_value() && summary->glacialTransportedCrustMassKilograms > 0.0 &&
            summary->activeGlacialColumnCount >= 2U && summary->maximumGlacialOverdeepeningMeters > 0.0 &&
            fjordElevationBefore > seaLevelElevation && columns.elevationMeters[fjordCell] < seaLevelElevation &&
            columns.glacialErosionDepthMeters[fjordCell] > 0.0 && oceanSilicateAfter > oceanSilicateBefore &&
            oceanMoraineSediment > 0.0 && verified.has_value(),
        "Temperate coastal outlet glacier carves fjord below sea level and deposits exact conserved marine moraine");

    // Step 2: Flood the newly overdeepened fjord cell below sea level and verify grounded marine ice deepens it
    // further while staying above flotation grounding depth and conserving mass on the calving ocean sill.
    const double floodedDepth = std::max(50.0, seaLevelElevation - columns.elevationMeters[fjordCell]);
    columns.waterMassKilograms[fjordCell] = floodedDepth * grid.cellAreasSquareMeters[fjordCell] * waterDensity;
    planetColumns::computeColumnIsostasy(columns);
    const double submergedFjordElevationBefore = columns.elevationMeters[fjordCell];
    const double submergedFjordDepthBefore = columns.glacialErosionDepthMeters[fjordCell];
    const auto submergedBalanceBefore = planetColumns::computePlanetColumnBalance(columns);
    climate.equilibriumGlacierFraction[fjordCell] = 0.0F;
    climate.snowfallMassBalanceMetersPerSecond[fjordCell] = 0.0;
    auto submergedSummary = columnErosion::evolveColumnSurfaceErosion(columns, interval, climate, {});
    auto submergedVerified = planetColumns::verifyPlanetColumnStepFromBalance(submergedBalanceBefore, columns);
    if (currentTest.verbose) {
        std::printf("  [Fjord Step 2] glacialMass=%.3e elevationBefore=%.1f elevationAfter=%.1f depthBefore=%.1f "
                    "depthAfter=%.1f verified=%d\n",
                    submergedSummary ? submergedSummary->glacialTransportedCrustMassKilograms : -1.0,
                    submergedFjordElevationBefore, columns.elevationMeters[fjordCell], submergedFjordDepthBefore,
                    columns.glacialErosionDepthMeters[fjordCell], submergedVerified.has_value() ? 1 : 0);
    }
    requireSimulationCondition(
        failures,
        submergedSummary.has_value() && submergedSummary->glacialTransportedCrustMassKilograms > 0.0 &&
            columns.elevationMeters[fjordCell] < submergedFjordElevationBefore &&
            columns.glacialErosionDepthMeters[fjordCell] > submergedFjordDepthBefore && submergedVerified.has_value(),
        "Grounded marine outlet glacier continues deepening flooded fjord floor with exact conservation");
}

void checkGlacialDenudationMonotonicity(int& failures) {
    auto built = rockCycle::buildBaseRockCyclePlanet(3U, 264.0, false);
    requireSimulationCondition(failures, built.has_value(), "Glacial monotonicity planet initializes");
    if (!built) {
        return;
    }
    auto baseColumns = std::move(*built);
    const std::uint32_t cellCount = baseColumns.columnCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        rockCycle::configureColumnCrustAndThermalState(baseColumns, cellIndex, 7'000.0, 18'000.0, 420.0, 264.0);
    }
    rockCycle::configureColumnCrustAndThermalState(baseColumns, 0U, 7'000.0, 38'000.0, 420.0, 264.0);
    planetColumns::computeColumnIsostasy(baseColumns);

    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(2.0e6 * chronology::secondsPerJulianYear)},
    };
    const auto measureDepthMeters = [&](float glacierFraction, double snowBalanceMetersPerYear) {
        auto columns = baseColumns;
        columnHydrosphere::HydrosphereErosionClimateContext climate{};
        climate.subBoilingMask.assign(cellCount, 1U);
        climate.grossPrecipitationMetersPerSecond.assign(cellCount, 0.0);
        climate.potentialEvaporationMetersPerSecond.assign(cellCount, 0.0);
        climate.equilibriumGlacierFraction.assign(cellCount, 0.0F);
        climate.snowfallMassBalanceMetersPerSecond.assign(cellCount, 0.0);
        climate.equilibriumGlacierFraction[0U] = glacierFraction;
        climate.snowfallMassBalanceMetersPerSecond[0U] = snowBalanceMetersPerYear / chronology::secondsPerJulianYear;
        climate.valid = true;
        const auto stepResult = columnErosion::evolveColumnSurfaceErosion(columns, interval, climate, {});
        requireSimulationCondition(failures, stepResult.has_value(), "Glacial cover monotonicity step succeeds");
        return columns.glacialErosionDepthMeters[0U];
    };

    constexpr std::array<float, 6U> glacierFractions{0.0F, 0.04F, 0.06F, 0.25F, 0.50F, 1.0F};
    std::array<double, 6U> coverDepths{};
    bool coverMonotonic = true;
    for (std::size_t index = 0U; index < glacierFractions.size(); ++index) {
        coverDepths[index] = measureDepthMeters(glacierFractions[index], 0.40);
        if (index > 0U && !(coverDepths[index] > coverDepths[index - 1U])) {
            coverMonotonic = false;
        }
    }
    requireSimulationCondition(
        failures,
        coverDepths[0U] == 0.0 && coverDepths[1U] > 0.0 && coverMonotonic && coverDepths[2U] < 6.0 * coverDepths[1U],
        "Hallet glacial denudation is strictly monotonic and smooth across glacier cover 0..1 without 0.05 cliff");

    constexpr std::array<double, 5U> snowBalancesMetersPerYear{0.005, 0.02, 0.05, 0.20, 1.0};
    std::array<double, 5U> snowDepths{};
    bool snowMonotonic = true;
    for (std::size_t index = 0U; index < snowBalancesMetersPerYear.size(); ++index) {
        snowDepths[index] = measureDepthMeters(0.60F, snowBalancesMetersPerYear[index]);
        if (index > 0U && !(snowDepths[index] > snowDepths[index - 1U])) {
            snowMonotonic = false;
        }
    }
    requireSimulationCondition(
        failures, snowDepths[0U] > 0.0 && snowMonotonic,
        "Hallet glacial denudation is strictly monotonic across snowfall balance 0.005..1.0 m/yr");

    // Two-layer soil-mantled granite throttling: thin pedogenic soil cover (20 m) must NOT cause basement overshoot.
    constexpr double soilCoverMeters = 20.0;
    const auto measureSoilMantledGlacialDepthMeters = [&](double soilThicknessMeters) {
        auto columns = baseColumns;
        const double area = columns.grid->cellAreasSquareMeters[0U];
        columns.soilRegolithMassKilograms[0U] =
            soilThicknessMeters * area * planetColumns::soilRegolithDensityKilogramsPerCubicMeter;
        columnHydrosphere::HydrosphereErosionClimateContext climate{};
        climate.subBoilingMask.assign(cellCount, 1U);
        climate.grossPrecipitationMetersPerSecond.assign(cellCount, 0.0);
        climate.potentialEvaporationMetersPerSecond.assign(cellCount, 0.0);
        climate.equilibriumGlacierFraction.assign(cellCount, 0.0F);
        climate.snowfallMassBalanceMetersPerSecond.assign(cellCount, 0.0);
        climate.equilibriumGlacierFraction[0U] = 0.90F;
        climate.snowfallMassBalanceMetersPerSecond[0U] = 0.80 / chronology::secondsPerJulianYear;
        climate.valid = true;
        const time::PhysicalInterval longInterval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear)},
        };
        const auto stepResult = columnErosion::evolveColumnSurfaceErosion(columns, longInterval, climate, {});
        requireSimulationCondition(failures, stepResult.has_value(), "Soil-mantled glacial abrasion step succeeds");
        return columns.glacialErosionDepthMeters[0U];
    };
    const double bareGraniteGlacialDepth = measureSoilMantledGlacialDepthMeters(0.0);
    const double soilMantledGlacialDepth = measureSoilMantledGlacialDepthMeters(soilCoverMeters);
    requireSimulationCondition(
        failures,
        bareGraniteGlacialDepth > 25.0 && soilMantledGlacialDepth > bareGraniteGlacialDepth &&
            soilMantledGlacialDepth <= soilCoverMeters + bareGraniteGlacialDepth * 1.001,
        "Soil-mantled glacial abrasion throttles cleanly to crystalline basement without overshooting soil depth");
}

void checkLithologyContrastAndDiagenesis(int& failures) {
    auto built = rockCycle::buildBaseRockCyclePlanet(3U, 290.0, true);
    requireSimulationCondition(failures, built.has_value(), "Lithology contrast planet initializes");
    if (!built) {
        return;
    }
    const auto baseColumns = std::move(*built);
    const double cellArea = baseColumns.grid->cellAreasSquareMeters[0U];

    auto evaluateErodibilityForCover = [&](double coarseMeters, double fineMeters, double carbonateCarbonDioxideMass,
                                           double lithification, double runoff, double carbonDioxidePressure) {
        auto columns = baseColumns;
        columns.coarseSiliciclasticMassKilograms[0U] =
            coarseMeters * cellArea * planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter;
        columns.fineSiliciclasticMassKilograms[0U] =
            fineMeters * cellArea * planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter;
        columns.crustCarbonateCarbonDioxideMassKilograms[0U] = carbonateCarbonDioxideMass;
        columns.sedimentLithificationFraction[0U] = lithification;
        planetColumns::seedColumnStratigraphyFromBulkScalars(columns, 0U);
        return columnErosion::evaluateColumnLithologyErodibilityMultiplier(columns, 0U, cellArea, runoff,
                                                                           carbonDioxidePressure);
    };
    const double lithifiedSandstone = evaluateErodibilityForCover(500.0, 0.0, 0.0, 1.0, 0.0, 0.0);
    const double lithifiedShale = evaluateErodibilityForCover(0.0, 500.0, 0.0, 1.0, 0.0, 0.0);
    const double unlithifiedMud = evaluateErodibilityForCover(0.0, 500.0, 0.0, 0.0, 0.0, 0.0);
    const double dryLimestone = evaluateErodibilityForCover(0.0, 0.0, 5.0e14, 1.0, 0.0, 0.0);
    const double humidKarstLimestone =
        evaluateErodibilityForCover(0.0, 0.0, 5.0e14, 1.0, 0.8 / chronology::secondsPerJulianYear, 400.0);
    requireSimulationCondition(failures,
                               (lithifiedShale / lithifiedSandstone) > 5.0 &&
                                   (lithifiedShale / lithifiedSandstone) < 5.8 &&
                                   (unlithifiedMud / lithifiedSandstone) > 17.5 &&
                                   (unlithifiedMud / lithifiedSandstone) < 19.5 && humidKarstLimestone > dryLimestone,
                               "Stock-Montgomery lithology erodibility gives ~5.4x shale/sandstone, ~18.5x "
                               "mud/sandstone, and humid karst dissolution");

    // Actual fluvial step erosion contrast across identical highland geometry with sandstone, shale, and mud covers.
    auto measurePeakErodedMass = [&](double coarseMeters, double fineMeters, double lithification) {
        auto columns = baseColumns;
        rockCycle::configureColumnCrustAndThermalState(columns, 0U, 7'000.0, 32'000.0, 400.0, 290.0);
        planetColumns::computeColumnIsostasy(columns);
        columns.coarseSiliciclasticMassKilograms[0U] =
            coarseMeters * cellArea * planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter;
        columns.fineSiliciclasticMassKilograms[0U] =
            fineMeters * cellArea * planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter;
        columns.sedimentLithificationFraction[0U] = lithification;
        planetColumns::seedColumnStratigraphyFromBulkScalars(columns, 0U);
        const double beforeSilicate = columns.basaltMassKilograms[0U] + columns.felsicMassKilograms[0U];
        columnHydrosphere::HydrosphereErosionClimateContext climate{};
        climate.subBoilingMask.assign(columns.columnCount(), 1U);
        climate.grossPrecipitationMetersPerSecond.assign(columns.columnCount(), 1.5 / chronology::secondsPerJulianYear);
        climate.potentialEvaporationMetersPerSecond.assign(columns.columnCount(),
                                                           0.4 / chronology::secondsPerJulianYear);
        climate.valid = true;
        const time::PhysicalInterval shortInterval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(5.0e4 * chronology::secondsPerJulianYear)},
        };
        const auto stepResult = columnErosion::evolveColumnSurfaceErosion(columns, shortInterval, climate, {});
        requireSimulationCondition(failures, stepResult.has_value(), "Lithology fluvial incision step succeeds");
        return beforeSilicate - (columns.basaltMassKilograms[0U] + columns.felsicMassKilograms[0U]);
    };
    const double erodedSandstone = measurePeakErodedMass(2'000.0, 0.0, 1.0);
    const double erodedShale = measurePeakErodedMass(0.0, 2'000.0, 1.0);
    const double erodedMud = measurePeakErodedMass(0.0, 2'000.0, 0.0);
    requireSimulationCondition(
        failures,
        erodedSandstone > 0.0 && (erodedShale / erodedSandstone) > 4.0 && (erodedShale / erodedSandstone) < 6.0 &&
            (erodedMud / erodedSandstone) > 13.0 && (erodedMud / erodedSandstone) < 20.0,
        "Fluvial erosion incises lithified sandstone ~5x slower than shale and ~18x slower than mud");

    // Humid high-P_CO2 (4000 Pa) two-layer carbonate-over-basement incision must stay <= cover + bare basement depth.
    constexpr double thinCarbonateCoverMeters = 40.0;
    const auto measureHumidCarbonDioxideIncisionDepthMeters = [&](double carbonateCoverMeters) {
        auto columns = baseColumns;
        rockCycle::configureColumnCrustAndThermalState(columns, 0U, 7'000.0, 32'000.0, 400.0, 292.0);
        rockCycle::configureTemperateNitrogenCarbonDioxideAtmosphere(columns, 4'000.0, 100'000.0, 292.0);
        planetColumns::computeColumnIsostasy(columns);
        if (carbonateCoverMeters > 0.0) {
            columns.crustCarbonateCarbonDioxideMassKilograms[0U] =
                (carbonateCoverMeters * cellArea * planetColumns::carbonateRockDensityKilogramsPerCubicMeter) /
                planetColumns::stoichiometricCarbonateMassPerCarbonDioxideMass;
            columns.sedimentLithificationFraction[0U] = 1.0;
            planetColumns::seedColumnStratigraphyFromBulkScalars(columns, 0U);
        }
        const double basaltBefore = columns.basaltMassKilograms[0U];
        const double felsicBefore = columns.felsicMassKilograms[0U];
        const double silicateMassBefore = basaltBefore + felsicBefore;
        const double silicateVolumeBefore = basaltBefore / planetColumns::referenceBasaltDensityKilogramsPerCubicMeter +
                                            felsicBefore / planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
        const double silicateDensityBefore = silicateMassBefore / silicateVolumeBefore;
        columnHydrosphere::HydrosphereErosionClimateContext climate{};
        climate.subBoilingMask.assign(columns.columnCount(), 1U);
        climate.grossPrecipitationMetersPerSecond.assign(columns.columnCount(), 1.8 / chronology::secondsPerJulianYear);
        climate.potentialEvaporationMetersPerSecond.assign(columns.columnCount(),
                                                           0.3 / chronology::secondsPerJulianYear);
        climate.valid = true;
        const time::PhysicalInterval incisionInterval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(4.0e6 * chronology::secondsPerJulianYear)},
        };
        const auto stepResult = columnErosion::evolveColumnSurfaceErosion(columns, incisionInterval, climate, {});
        requireSimulationCondition(failures, stepResult.has_value(), "Humid carbonate incision step succeeds");
        const double erodedSilicate =
            silicateMassBefore - (columns.basaltMassKilograms[0U] + columns.felsicMassKilograms[0U]);
        return erodedSilicate / (silicateDensityBefore * cellArea);
    };
    const double bareBasementIncisionDepth = measureHumidCarbonDioxideIncisionDepthMeters(0.0);
    const double carbonateOverBasementDepth = measureHumidCarbonDioxideIncisionDepthMeters(thinCarbonateCoverMeters);
    requireSimulationCondition(
        failures,
        bareBasementIncisionDepth > 20.0 && carbonateOverBasementDepth > bareBasementIncisionDepth &&
            carbonateOverBasementDepth <= thinCarbonateCoverMeters + bareBasementIncisionDepth * 1.001,
        "Humid 4000 Pa P_CO2 two-layer carbonate-over-basement incision stays bounded by cover + bare basement depth");

    // Walderhaug semigroup diagenesis and amphibolite/magmatic metamorphic reset.
    auto singleStep = baseColumns;
    const double initialCoarseMass =
        1'200.0 * cellArea * planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter;
    singleStep.coarseSiliciclasticMassKilograms[0U] = initialCoarseMass;
    singleStep.coarseSiliciclasticMassKilograms[1U] =
        200.0 * cellArea * planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter;
    singleStep.surfaceTemperatureKelvin[0U] = 420.0;
    singleStep.crustTemperatureKelvin[0U] = 420.0;
    singleStep.surfaceTemperatureKelvin[1U] = 310.0;
    singleStep.crustTemperatureKelvin[1U] = 310.0;
    planetColumns::seedColumnStratigraphyFromBulkScalars(singleStep, 0U);
    planetColumns::seedColumnStratigraphyFromBulkScalars(singleStep, 1U);
    auto multiStep = singleStep;
    const double thirtyMillionYears = 30.0e6 * chronology::secondsPerJulianYear;
    columnErosion::evolveColumnSedimentDiagenesis(singleStep, thirtyMillionYears);
    for (int step = 0; step < 3; ++step) {
        columnErosion::evolveColumnSedimentDiagenesis(multiStep, thirtyMillionYears / 3.0);
    }
    const double semigroupError =
        std::abs(singleStep.sedimentLithificationFraction[0U] - multiStep.sedimentLithificationFraction[0U]);
    requireSimulationCondition(
        failures,
        singleStep.sedimentLithificationFraction[0U] > singleStep.sedimentLithificationFraction[1U] &&
            singleStep.sedimentLithificationFraction[1U] > 0.0 && semigroupError < 1.0e-13,
        "Walderhaug diagenesis accelerates with burial depth and temperature with exact semigroup invariance");

    singleStep.surfaceTemperatureKelvin[0U] = 950.0;
    singleStep.crustTemperatureKelvin[0U] = 950.0;
    singleStep.evaporiteThicknessMeters[0U] = 50.0;
    singleStep.maficVolcanicEdificeThicknessMeters[0U] = 2'000.0;
    planetColumns::seedColumnStratigraphyFromBulkScalars(singleStep, 0U);
    columnErosion::evolveColumnSedimentDiagenesis(singleStep, 30.0e6 * chronology::secondsPerJulianYear);
    requireSimulationCondition(
        failures,
        singleStep.coarseSiliciclasticMassKilograms[0U] < 1.0e-5 * initialCoarseMass &&
            singleStep.evaporiteThicknessMeters[0U] < 1.0e-3 &&
            singleStep.maficVolcanicEdificeThicknessMeters[0U] < 1.0e-2,
        "Metamorphic recrystallization above 773 K resets surficial sediments, evaporites, and edifices");

    // Cool continent with deep lower-crustal partial melt beneath a thick conductive lid preserves surficial strata.
    auto coolContinentDeepMelt = baseColumns;
    coolContinentDeepMelt.surfaceTemperatureKelvin[0U] = 285.0;
    coolContinentDeepMelt.lithosphereThicknessMeters[0U] = 80'000.0;
    coolContinentDeepMelt.crustTemperatureKelvin[0U] = 1180.0;
    coolContinentDeepMelt.surfaceLiquidFraction[0U] = 0.30;
    coolContinentDeepMelt.coarseSiliciclasticMassKilograms[0U] = initialCoarseMass;
    coolContinentDeepMelt.soilRegolithMassKilograms[0U] =
        2.0 * cellArea * planetColumns::soilRegolithDensityKilogramsPerCubicMeter;
    coolContinentDeepMelt.evaporiteThicknessMeters[0U] = 40.0;
    coolContinentDeepMelt.maficVolcanicEdificeThicknessMeters[0U] = 1'500.0;
    coolContinentDeepMelt.glacialErosionDepthMeters[0U] = 300.0;
    planetColumns::seedColumnStratigraphyFromBulkScalars(coolContinentDeepMelt, 0U);
    columnErosion::evolveColumnSedimentDiagenesis(coolContinentDeepMelt, 30.0e6 * chronology::secondsPerJulianYear);
    requireSimulationCondition(
        failures,
        coolContinentDeepMelt.coarseSiliciclasticMassKilograms[0U] == initialCoarseMass &&
            coolContinentDeepMelt.soilRegolithMassKilograms[0U] > 0.0 &&
            coolContinentDeepMelt.evaporiteThicknessMeters[0U] == 40.0 &&
            coolContinentDeepMelt.maficVolcanicEdificeThicknessMeters[0U] == 1'500.0 &&
            coolContinentDeepMelt.glacialErosionDepthMeters[0U] == 300.0,
        "Cool continent with deep lower-crustal melt under an 80 km conductive lid preserves surficial sediments, "
        "soils, evaporites, volcanic edifices, and glacial erosion");

    // Continuous Walderhaug lithification across the 773 K metamorphic recrystallization onset (772.5 K vs 773.5 K).
    auto belowOnset = baseColumns;
    belowOnset.coarseSiliciclasticMassKilograms[0U] = initialCoarseMass;
    belowOnset.sedimentLithificationFraction[0U] = 0.20;
    belowOnset.surfaceTemperatureKelvin[0U] = 772.5;
    belowOnset.crustTemperatureKelvin[0U] = 772.5;
    planetColumns::seedColumnStratigraphyFromBulkScalars(belowOnset, 0U);
    auto aboveOnset = belowOnset;
    aboveOnset.surfaceTemperatureKelvin[0U] = 773.5;
    aboveOnset.crustTemperatureKelvin[0U] = 773.5;
    const double twoHundredThousandYears = 2.0e5 * chronology::secondsPerJulianYear;
    columnErosion::evolveColumnSedimentDiagenesis(belowOnset, twoHundredThousandYears);
    columnErosion::evolveColumnSedimentDiagenesis(aboveOnset, twoHundredThousandYears);
    requireSimulationCondition(
        failures,
        belowOnset.sedimentLithificationFraction[0U] > 0.35 && aboveOnset.sedimentLithificationFraction[0U] > 0.35 &&
            std::abs(aboveOnset.sedimentLithificationFraction[0U] - belowOnset.sedimentLithificationFraction[0U]) <
                0.01,
        "Walderhaug diagenesis remains continuous across the 773 K metamorphic recrystallization onset");
}

void checkSpatialCarbonateEdificesAndEvaporites(int& failures) {
    // 1. Spatial carbonate shelf selectivity & closure across weathering and thermal/subduction decarbonation.
    auto built = rockCycle::buildBaseRockCyclePlanet(3U, 292.0, true);
    requireSimulationCondition(failures, built.has_value(), "Carbonate/edifice/evaporite planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    columns.elapsedSeconds = chronology::planetGenerationEnd.epochSeconds;
    const auto& grid = *columns.grid;
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    // Cell 0: warm clear shallow shelf (100 m, 292 K); Cell 1: deep cold ocean (3000 m, 273 K).
    columns.waterMassKilograms[0U] = 100.0 * grid.cellAreasSquareMeters[0U] * waterDensity;
    columns.surfaceTemperatureKelvin[0U] = 292.0;
    columns.waterMassKilograms[1U] = 3'000.0 * grid.cellAreasSquareMeters[1U] * waterDensity;
    columns.surfaceTemperatureKelvin[1U] = 273.0;
    columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms = 5.0e19;
    columnAtmosphere::synchronizeSpatialCrustCarbonatePartition(columns, 5.0e19, 0.0, 0.0);
    const double shelfSum = rockCycle::sumVectorCompensated(columns.crustCarbonateCarbonDioxideMassKilograms);
    const double shelfShare = columns.crustCarbonateCarbonDioxideMassKilograms[0U] / 5.0e19;
    requireSimulationCondition(
        failures,
        std::abs(shelfSum - 5.0e19) <= 1.0e-13 * 5.0e19 && shelfShare > 0.99 &&
            columns.crustCarbonateCarbonDioxideMassKilograms[1U] == 0.0,
        "Spatial carbonate deposition targets warm shallow marine shelves with exact machine closure");

    // 2. Constructive mafic & felsic volcanic edifices grow on extrusive differentiation (0.15 plume basalt matching
    //    stratigraphy extrusive partition, 0.15 subduction arc felsic, 0.0 deep-Moho plutonic anatexis) and erode
    //    proportionally on denudation.
    auto edificePlanet = rockCycle::buildBaseRockCyclePlanet(3U, 290.0, false);
    if (edificePlanet) {
        auto& edificeColumns = *edificePlanet;
        const double area = edificeColumns.grid->cellAreasSquareMeters[0U];
        columnTectonics::CellDifferentiationCommitInputs inputs{};
        inputs.basaltChangeKilograms = 1'000.0 * area * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
        inputs.decompressionMeltMassKilograms = inputs.basaltChangeKilograms;
        inputs.felsicChangeKilograms = 800.0 * area * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
        inputs.incomingArcFelsicMassKilograms = inputs.felsicChangeKilograms;
        inputs.mantleChangeKilograms = -(inputs.basaltChangeKilograms + inputs.felsicChangeKilograms);
        static_cast<void>(
            columnTectonics::detail::commitCellDifferentiationColumnState(edificeColumns, 0U, inputs, 0.0, nullptr));
        const double expectedMaficEdificeMeters = 1'000.0 * columnTectonics::decompressionMeltExtrusiveEdificeFraction;
        const double expectedFelsicEdificeMeters = 800.0 * columnTectonics::subductionArcExtrusiveEdificeFraction;
        requireSimulationNear(failures, "Mafic edifice grows by extrusive fraction * decompression basalt",
                              edificeColumns.maficVolcanicEdificeThicknessMeters[0U], expectedMaficEdificeMeters,
                              1.0e-9, "m");
        requireSimulationNear(failures, "Felsic edifice grows by extrusive fraction * incoming subduction arc felsic",
                              edificeColumns.felsicVolcanicEdificeThicknessMeters[0U], expectedFelsicEdificeMeters,
                              1.0e-9, "m");
        const double denudationMeters = 54.0;
        const double totalEdificeMeters = expectedMaficEdificeMeters + expectedFelsicEdificeMeters;
        const double retentionFraction = 1.0 - (denudationMeters / totalEdificeMeters);
        planetColumns::erodeColumnVolcanicEdifices(edificeColumns, 0U, denudationMeters);
        requireSimulationNear(failures, "Mafic edifice erodes proportionally on denudation",
                              edificeColumns.maficVolcanicEdificeThicknessMeters[0U],
                              expectedMaficEdificeMeters * retentionFraction, 1.0e-9, "m");
        requireSimulationNear(failures, "Felsic edifice erodes proportionally on denudation",
                              edificeColumns.felsicVolcanicEdificeThicknessMeters[0U],
                              expectedFelsicEdificeMeters * retentionFraction, 1.0e-9, "m");

        // Deep-Moho lower-crustal anatexis (incomingArcFelsicMassKilograms == 0) crystallizes as plutonic batholiths:
        // conserved felsicMassKilograms increases 100%, while felsicVolcanicEdificeThicknessMeters adds exact 0.0 m.
        const double areaCellOne = edificeColumns.grid->cellAreasSquareMeters[1U];
        const double felsicMassBeforeAnatexis = edificeColumns.felsicMassKilograms[1U];
        const double anatexisFelsicMass =
            1'000.0 * areaCellOne * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
        columnTectonics::CellDifferentiationCommitInputs anatexisInputs{};
        anatexisInputs.basaltChangeKilograms = -anatexisFelsicMass;
        anatexisInputs.felsicChangeKilograms = anatexisFelsicMass;
        static_cast<void>(columnTectonics::detail::commitCellDifferentiationColumnState(edificeColumns, 1U,
                                                                                        anatexisInputs, 0.0, nullptr));
        requireSimulationNear(failures, "Deep-Moho plutonic anatexis adds 0.0 m to felsic volcanic edifice",
                              edificeColumns.felsicVolcanicEdificeThicknessMeters[1U], 0.0, 1.0e-12, "m");
        requireSimulationNear(failures, "Deep-Moho plutonic anatexis conserves 100% of felsic mass",
                              edificeColumns.felsicMassKilograms[1U] - felsicMassBeforeAnatexis, anatexisFelsicMass,
                              1.0e-6 * anatexisFelsicMass, "kg");
    }

    // 3. Endorheic arid playa grows evaporite salt crust from conserved surface salt reservoir and dissolves
    //    exponentially back into that reservoir when flooded (closed salt conservation < 1e-12).
    auto playaPlanet = rockCycle::buildBaseRockCyclePlanet(3U, 298.0, false);
    if (playaPlanet) {
        auto& playaColumns = *playaPlanet;
        const std::uint32_t cellCount = playaColumns.columnCount();
        rockCycle::configureColumnCrustAndThermalState(playaColumns, 0U, 7'000.0, 14'000.0, 400.0, 298.0);
        playaColumns.atmosphere.dissolvedSurfaceSaltMassKilograms = 1.0e18;
        planetColumns::computeColumnIsostasy(playaColumns);
        const auto balanceBefore = planetColumns::computePlanetColumnBalance(playaColumns);
        columnHydrosphere::HydrosphereErosionClimateContext aridClimate{};
        aridClimate.subBoilingMask.assign(cellCount, 1U);
        aridClimate.grossPrecipitationMetersPerSecond.assign(cellCount, 0.25 / chronology::secondsPerJulianYear);
        aridClimate.potentialEvaporationMetersPerSecond.assign(cellCount, 1.50 / chronology::secondsPerJulianYear);
        aridClimate.valid = true;
        const time::PhysicalInterval tenMillionYears{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(10.0e6 * chronology::secondsPerJulianYear)},
        };
        const auto growResult =
            columnErosion::evolveColumnSurfaceErosion(playaColumns, tenMillionYears, aridClimate, {});
        const double grownEvaporite = playaColumns.evaporiteThicknessMeters[0U];
        const auto balanceAfterGrowth = planetColumns::computePlanetColumnBalance(playaColumns);
        const double saltDriftAfterGrowth = std::abs(balanceAfterGrowth.totalConservedEvaporiteSaltMassKilograms -
                                                     balanceBefore.totalConservedEvaporiteSaltMassKilograms) /
                                            std::max(balanceBefore.totalConservedEvaporiteSaltMassKilograms, 1.0);
        playaColumns.waterMassKilograms[0U] = 500.0 * playaColumns.grid->cellAreasSquareMeters[0U] * waterDensity;
        const auto dissolveResult =
            columnErosion::evolveColumnSurfaceErosion(playaColumns, tenMillionYears, aridClimate, {});
        const auto balanceAfterDissolution = planetColumns::computePlanetColumnBalance(playaColumns);
        const double saltDriftAfterDissolution =
            std::abs(balanceAfterDissolution.totalConservedEvaporiteSaltMassKilograms -
                     balanceBefore.totalConservedEvaporiteSaltMassKilograms) /
            std::max(balanceBefore.totalConservedEvaporiteSaltMassKilograms, 1.0);
        requireSimulationCondition(
            failures,
            growResult.has_value() && dissolveResult.has_value() && grownEvaporite > 0.5 &&
                playaColumns.evaporiteThicknessMeters[0U] < 0.01 * grownEvaporite && saltDriftAfterGrowth < 1.0e-12 &&
                saltDriftAfterDissolution < 1.0e-12,
            "Endorheic arid playa grows evaporite crust from conserved salt reservoir and dissolves back with < 1e-12 "
            "salt closure");
    }
}

void checkVolcanicEdificeHydrologicDecayAndDryPreservation(int& failures) {
    // 1. Local continuous subaerial hydrologic decay (Karátson et al. 1999):
    //    - Cell 0: subaerial humid cone (2.5e-8 m/s rainfall, dry land) decays exponentially on 25/50 Myr timescales
    //      with semigroup invariance and zero change to conserved basalt/felsic masses.
    //    - Cell 1: submerged seamount (3,000 m water depth, 2.5e-8 m/s rainfall) preserves exact 1,000.0 m edifice.
    //    - Cell 2: hyper-arid subaerial desert cone (0.0 m/s rainfall) preserves exact 1,000.0 m edifice.
    //    - Cell 3: shallow 2.5 m partially submerged cone tapers smoothly at exact half intensity (no binary jump).
    auto wetBuilt = rockCycle::buildBaseRockCyclePlanet(3U, 290.0, true);
    requireSimulationCondition(failures, wetBuilt.has_value(), "Wet volcanic decay test planet initializes");
    if (!wetBuilt) {
        return;
    }
    auto wetSingleStep = std::move(*wetBuilt);
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    for (std::uint32_t cellIndex = 0U; cellIndex < 4U; ++cellIndex) {
        wetSingleStep.felsicVolcanicEdificeThicknessMeters[cellIndex] = 1'000.0;
        wetSingleStep.maficVolcanicEdificeThicknessMeters[cellIndex] = 1'000.0;
    }
    wetSingleStep.waterMassKilograms[0U] = 0.0;
    wetSingleStep.waterMassKilograms[1U] = 3'000.0 * wetSingleStep.grid->cellAreasSquareMeters[1U] * waterDensity;
    wetSingleStep.waterMassKilograms[2U] = 0.0;
    wetSingleStep.waterMassKilograms[3U] = 2.5 * wetSingleStep.grid->cellAreasSquareMeters[3U] * waterDensity;

    columnHydrosphere::HydrosphereErosionClimateContext localClimate{};
    localClimate.grossPrecipitationMetersPerSecond.assign(wetSingleStep.columnCount(), 0.0);
    localClimate.grossPrecipitationMetersPerSecond[0U] = 2.5e-8;
    localClimate.grossPrecipitationMetersPerSecond[1U] = 2.5e-8;
    localClimate.grossPrecipitationMetersPerSecond[2U] = 0.0;
    localClimate.grossPrecipitationMetersPerSecond[3U] = 2.5e-8;
    localClimate.valid = true;

    const double basaltMassBefore = wetSingleStep.basaltMassKilograms[0U];
    const double felsicMassBefore = wetSingleStep.felsicMassKilograms[0U];
    auto wetMultiStep = wetSingleStep;
    const double twentyFiveMillionYears = 25.0e6 * chronology::secondsPerJulianYear;
    columnErosion::evolveColumnSedimentDiagenesis(wetSingleStep, twentyFiveMillionYears, false, nullptr, &localClimate);
    for (int step = 0; step < 5; ++step) {
        columnErosion::evolveColumnSedimentDiagenesis(wetMultiStep, twentyFiveMillionYears / 5.0, false, nullptr,
                                                      &localClimate);
    }
    const double expectedFelsicAfterTwentyFiveMillionYears = 1'000.0 * std::exp(-1.0);
    const double expectedMaficAfterTwentyFiveMillionYears = 1'000.0 * std::exp(-0.5);
    const double expectedHalfSubmergedFelsic = 1'000.0 * std::exp(-0.5);
    const double expectedHalfSubmergedMafic = 1'000.0 * std::exp(-0.25);
    requireSimulationNear(failures, "Wet Earth subaerial felsic volcanic edifice decays with 25 Myr timescale",
                          wetSingleStep.felsicVolcanicEdificeThicknessMeters[0U],
                          expectedFelsicAfterTwentyFiveMillionYears, 1.0e-9, "m");
    requireSimulationNear(failures, "Wet Earth subaerial mafic volcanic edifice decays with 50 Myr timescale",
                          wetSingleStep.maficVolcanicEdificeThicknessMeters[0U],
                          expectedMaficAfterTwentyFiveMillionYears, 1.0e-9, "m");
    requireSimulationNear(failures, "Partially submerged 2.5 m felsic edifice tapers smoothly at half intensity",
                          wetSingleStep.felsicVolcanicEdificeThicknessMeters[3U], expectedHalfSubmergedFelsic, 1.0e-9,
                          "m");
    requireSimulationNear(failures, "Partially submerged 2.5 m mafic edifice tapers smoothly at half intensity",
                          wetSingleStep.maficVolcanicEdificeThicknessMeters[3U], expectedHalfSubmergedMafic, 1.0e-9,
                          "m");
    requireSimulationCondition(
        failures,
        std::abs(wetSingleStep.felsicVolcanicEdificeThicknessMeters[0U] -
                 wetMultiStep.felsicVolcanicEdificeThicknessMeters[0U]) < 1.0e-11 &&
            std::abs(wetSingleStep.maficVolcanicEdificeThicknessMeters[0U] -
                     wetMultiStep.maficVolcanicEdificeThicknessMeters[0U]) < 1.0e-11 &&
            wetSingleStep.basaltMassKilograms[0U] == basaltMassBefore &&
            wetSingleStep.felsicMassKilograms[0U] == felsicMassBefore &&
            wetSingleStep.felsicVolcanicEdificeThicknessMeters[1U] == 1'000.0 &&
            wetSingleStep.maficVolcanicEdificeThicknessMeters[1U] == 1'000.0 &&
            wetSingleStep.felsicVolcanicEdificeThicknessMeters[2U] == 1'000.0 &&
            wetSingleStep.maficVolcanicEdificeThicknessMeters[2U] == 1'000.0,
        "Local hydrologic edifice decay is semigroup-invariant, leaves crustal masses untouched, and preserves "
        "submerged seamounts and hyper-arid desert cones at exact 1,000.0 m");

    // Tiny residual edifice dust (< 1e-3 m) snaps cleanly to 0.0 over deep time while seamount & desert stay intact.
    columnErosion::evolveColumnSedimentDiagenesis(wetSingleStep, 500.0e6 * chronology::secondsPerJulianYear, false,
                                                  nullptr, &localClimate);
    requireSimulationCondition(failures,
                               wetSingleStep.felsicVolcanicEdificeThicknessMeters[0U] == 0.0 &&
                                   wetSingleStep.maficVolcanicEdificeThicknessMeters[0U] < 1.0 &&
                                   wetSingleStep.felsicVolcanicEdificeThicknessMeters[1U] == 1'000.0 &&
                                   wetSingleStep.maficVolcanicEdificeThicknessMeters[1U] == 1'000.0 &&
                                   wetSingleStep.felsicVolcanicEdificeThicknessMeters[2U] == 1'000.0 &&
                                   wetSingleStep.maficVolcanicEdificeThicknessMeters[2U] == 1'000.0,
                               "Deep-time local hydrologic decay snaps sub-millimeter subaerial dust cleanly to zero "
                               "while keeping submerged seamounts and hyper-arid cones intact");

    // 2. Airless Moon (no atmosphere) preserves volcanic edifices with exact 0.0 decay.
    auto moonBuilt = rockCycle::buildBaseRockCyclePlanet(3U, 250.0, false);
    requireSimulationCondition(failures, moonBuilt.has_value(), "Airless Moon edifice preservation planet initializes");
    if (moonBuilt) {
        auto& moonColumns = *moonBuilt;
        moonColumns.felsicVolcanicEdificeThicknessMeters[0U] = 1'200.0;
        moonColumns.maficVolcanicEdificeThicknessMeters[0U] = 1'800.0;
        const time::PhysicalInterval hundredMillionYears{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds =
                time::ExactSeconds{static_cast<std::int64_t>(100.0e6 * chronology::secondsPerJulianYear)},
        };
        const columnHydrosphere::HydrosphereErosionClimateContext emptyClimate{};
        auto moonErosion =
            columnErosion::evolveColumnSurfaceErosion(moonColumns, hundredMillionYears, emptyClimate, {});
        requireSimulationCondition(failures,
                                   moonErosion.has_value() &&
                                       moonColumns.felsicVolcanicEdificeThicknessMeters[0U] == 1'200.0 &&
                                       moonColumns.maficVolcanicEdificeThicknessMeters[0U] == 1'800.0,
                                   "Airless Moon preserves volcanic edifices with exact 0.0 decay over 100 Myr");
    }

    // 3. Cold dry Mars (thin CO2 atmosphere, 210 K, zero liquid runoff) preserves volcanic edifices with exact 0.0
    // decay.
    auto marsBuilt = rockCycle::buildBaseRockCyclePlanet(3U, 210.0, true);
    requireSimulationCondition(failures, marsBuilt.has_value(),
                               "Cold dry Mars edifice preservation planet initializes");
    if (marsBuilt) {
        auto& marsColumns = *marsBuilt;
        rockCycle::configureTemperateNitrogenCarbonDioxideAtmosphere(marsColumns, 600.0, 20.0, 210.0);
        marsColumns.felsicVolcanicEdificeThicknessMeters[0U] = 1'200.0;
        marsColumns.maficVolcanicEdificeThicknessMeters[0U] = 1'800.0;
        const time::PhysicalInterval hundredMillionYears{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds =
                time::ExactSeconds{static_cast<std::int64_t>(100.0e6 * chronology::secondsPerJulianYear)},
        };
        columnHydrosphere::HydrosphereErosionClimateContext marsClimate{};
        auto marsHydrosphere = columnHydrosphere::evolveColumnHydrosphere(marsColumns, hundredMillionYears, {}, nullptr,
                                                                          true, &marsClimate);
        auto marsErosion = columnErosion::evolveColumnSurfaceErosion(marsColumns, hundredMillionYears, marsClimate, {});
        requireSimulationCondition(failures,
                                   marsHydrosphere.has_value() && marsErosion.has_value() &&
                                       marsColumns.felsicVolcanicEdificeThicknessMeters[0U] == 1'200.0 &&
                                       marsColumns.maficVolcanicEdificeThicknessMeters[0U] == 1'800.0,
                                   "Cold dry Mars preserves volcanic edifices with exact 0.0 decay over 100 Myr");
    }
}

} // namespace

int runRockCycleAndGlacialCoreTests() {
    int failures = 0;
    checkMarsLikeColdDryZeroControls(failures);
    checkTemperateGlacialFjordOverdeepening(failures);
    checkGlacialDenudationMonotonicity(failures);
    checkLithologyContrastAndDiagenesis(failures);
    checkSpatialCarbonateEdificesAndEvaporites(failures);
    checkVolcanicEdificeHydrologicDecayAndDryPreservation(failures);
    return failures;
}

} // namespace derivean::simulation::test
