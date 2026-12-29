// Cohesive operator-splitting, flexure-lifecycle, and stale-state regression suite (846 lines): verifies flexure
// preservation across isostasy/erosion/aeolian/resolved-impact steps, Deep-Time pre-surface flexural trench routing and
// Maxwell viscoelastic stepwise equivalence (+5 Myr vs 5 x +1 Myr), pre-atmosphere hydrostatic basin re-leveling so
// marine carbonates/reefs never deposit on newly uplifted land, post-Fill-Spill-Merge terrestrial cryosphere masks,
// post-bolide crustal thickness refresh, and snow-aware atmospheric bare Bond albedo parity.
#include "SimulationTestSupport.hpp"
#include "planet-columns/RockCycleTestHelpers.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-aeolian/fn/EvolveColumnAeolian.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/DistributeSpatialCrustCarbonate.hpp"
#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"
#include "column-erosion/fn/EvolveColumnSurfaceErosion.hpp"
#include "column-flexure/fn/EffectiveElasticThickness.hpp"
#include "column-flexure/fn/EvolveColumnFlexure.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/EvolveColumnHydrosphere.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "column-impacts/constant/ColumnImpactConstants.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-columns/schema/BedrockElevationRefreshHook.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "planet-evolution/fn/QuasiStaticBedrockElevation.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test {
namespace {

constexpr double waterDensityKilogramsPerCubicMeter = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

void assignZeroMeanSyntheticFlexure(planetColumns::PlanetColumns& columns, double trenchAmplitudeMeters) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    std::vector<double> rawOffset(cellCount, 0.0);
    double weightedSum = 0.0;
    double solidAngleSum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        double offset = 0.0;
        if (direction.coordinateX < -0.25 && std::abs(direction.coordinateY) < 0.35) {
            offset = -trenchAmplitudeMeters;
        } else if (direction.coordinateX < -0.05 && std::abs(direction.coordinateY) < 0.45) {
            offset = 0.12 * trenchAmplitudeMeters;
        }
        rawOffset[cellIndex] = offset;
        const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
        weightedSum += solidAngle * offset;
        solidAngleSum += solidAngle;
    }
    const double meanOffset = solidAngleSum > 0.0 ? (weightedSum / solidAngleSum) : 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double zeroMeanDeflection = rawOffset[cellIndex] - meanOffset;
        columns.flexuralDeflectionMeters[cellIndex] = zeroMeanDeflection;
        columns.elevationMeters[cellIndex] += zeroMeanDeflection;
    }
}

void checkIsostasyPreservationAndCrustalThicknessRefresh(int& failures) {
    auto built = rockCycle::buildBaseRockCyclePlanet(2U, 288.0, true);
    requireSimulationCondition(failures, built.has_value(), "Isostasy preservation test planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    assignZeroMeanSyntheticFlexure(columns, 2'400.0);
    const std::vector<double> expectedFlexure = columns.flexuralDeflectionMeters;
    const std::vector<double> elevationBeforeThicknessOnly = columns.elevationMeters;

    // 1. refreshColumnCrustalThicknesses updates basalt/felsic thicknesses without touching elevation or flexure.
    const double addedBasaltThicknessMeters = 1'500.0;
    const double expectedBasaltThickness = columns.basaltThicknessMeters[0U] + addedBasaltThicknessMeters;
    columns.basaltMassKilograms[0U] += addedBasaltThicknessMeters * grid.cellAreasSquareMeters[0U] *
                                       planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    planetColumns::seedColumnStratigraphyFromBulkScalars(columns, 0U);
    planetColumns::refreshColumnCrustalThicknesses(columns);
    const bool thicknessRefreshPreservedElevationAndFlexure =
        std::abs(columns.basaltThicknessMeters[0U] - expectedBasaltThickness) < 1.0e-9 &&
        rockCycle::bitwiseDoubleVectorsEqual(columns.flexuralDeflectionMeters, expectedFlexure) &&
        rockCycle::bitwiseDoubleVectorsEqual(columns.elevationMeters, elevationBeforeThicknessOnly);

    // 2. refreshColumnIsostasyPreservingFlexure recomputes equilibrium elevation while keeping flexure bit-for-bit.
    planetColumns::refreshColumnIsostasyPreservingFlexure(columns);
    double minimumFlexurePreserved = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        minimumFlexurePreserved = std::min(minimumFlexurePreserved, columns.flexuralDeflectionMeters[cellIndex]);
    }
    const bool flexurePreservedBitwise =
        rockCycle::bitwiseDoubleVectorsEqual(columns.flexuralDeflectionMeters, expectedFlexure) &&
        minimumFlexurePreserved < -1'500.0;

    // 3. refreshQuasiStaticBedrockElevation with retention = 0 fallback still preserves active flexure.
    planetEvolution::QuasiStaticBedrockSnapshot emptySnapshot{};
    planetEvolution::detail::refreshQuasiStaticBedrockElevation(columns, emptySnapshot, 0.0, nullptr);
    const bool quasiStaticFallbackPreservesFlexure =
        rockCycle::bitwiseDoubleVectorsEqual(columns.flexuralDeflectionMeters, expectedFlexure);

    // 4. Explicit computeColumnIsostasy resets flexuralDeflectionMeters cleanly to 0.0.
    planetColumns::computeColumnIsostasy(columns);
    bool explicitResetClearedFlexure = true;
    for (const double deflection : columns.flexuralDeflectionMeters) {
        explicitResetClearedFlexure &= (deflection == 0.0);
    }

    requireSimulationCondition(failures,
                               thicknessRefreshPreservedElevationAndFlexure && flexurePreservedBitwise &&
                                   quasiStaticFallbackPreservesFlexure && explicitResetClearedFlexure,
                               "Column isostasy separates flexure-preserving refresh and crustal-thickness refresh "
                               "from explicit zero-flexure reset");
}

void checkMidErosionAndMidAeolianFlexurePreservation(int& failures) {
    auto built = rockCycle::buildBaseRockCyclePlanet(2U, 290.0, true);
    requireSimulationCondition(failures, built.has_value(), "Erosion/aeolian flexure test planet initializes");
    if (!built) {
        return;
    }
    auto baseColumns = std::move(*built);
    const auto& grid = *baseColumns.grid;
    const std::uint32_t cellCount = baseColumns.columnCount();
    baseColumns.parameters.enableBiosphere = true;

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const bool isOcean = direction.coordinateX < -0.10;
        const bool isHighPeak = direction.coordinateX > 0.55;
        const double felsicMeters = isOcean ? 0.0 : (isHighPeak ? 42'000.0 : 20'000.0);
        const double surfaceTemperatureKelvin = isHighPeak ? 255.0 : 290.0;
        rockCycle::configureColumnCrustAndThermalState(baseColumns, cellIndex, 7'000.0, felsicMeters, 390.0,
                                                       surfaceTemperatureKelvin);
        baseColumns.waterMassKilograms[cellIndex] =
            isOcean ? (3'000.0 * area * waterDensityKilogramsPerCubicMeter) : 0.0;
        baseColumns.brittleDamage[cellIndex] = 0.6;
        if (!isOcean) {
            baseColumns.soilRegolithMassKilograms[cellIndex] =
                std::min(baseColumns.felsicMassKilograms[cellIndex] * 0.1,
                         3.0 * area * planetColumns::soilRegolithDensityKilogramsPerCubicMeter);
            baseColumns.vegetationCarbonMassKilograms[cellIndex] = 2.0 * area;
        }
    }
    baseColumns.atmosphere.oxygenPartialPressurePascals = 21'000.0;
    planetColumns::computeColumnIsostasy(baseColumns);
    assignZeroMeanSyntheticFlexure(baseColumns, 2'500.0);
    const std::vector<double> initialFlexure = baseColumns.flexuralDeflectionMeters;

    columnHydrosphere::HydrosphereErosionClimateContext climateContext{};
    climateContext.valid = true;
    climateContext.subBoilingMask.assign(cellCount, 1U);
    climateContext.grossPrecipitationMetersPerSecond.assign(cellCount, 1.5 / chronology::secondsPerJulianYear);
    climateContext.potentialEvaporationMetersPerSecond.assign(cellCount, 0.2 / chronology::secondsPerJulianYear);
    climateContext.equilibriumSnowIceFraction.assign(cellCount, 0.0F);
    climateContext.equilibriumGlacierFraction.assign(cellCount, 0.0F);
    climateContext.snowfallMassBalanceMetersPerSecond.assign(cellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (!(baseColumns.waterMassKilograms[cellIndex] > 0.0) &&
            baseColumns.surfaceTemperatureKelvin[cellIndex] < 265.0) {
            climateContext.equilibriumSnowIceFraction[cellIndex] = 0.9F;
            climateContext.equilibriumGlacierFraction[cellIndex] = 0.8F;
            climateContext.snowfallMassBalanceMetersPerSecond[cellIndex] = 0.8 / chronology::secondsPerJulianYear;
        }
    }

    const time::PhysicalInterval deepTimeInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(2.0e6 * chronology::secondsPerJulianYear)},
    };
    core::WorkQueue workQueue(4U);

    // 1. Deep Time default hook (nullptr -> refreshColumnIsostasyPreservingFlexure).
    auto deepTimeColumns = baseColumns;
    auto deepErosion =
        columnErosion::evolveColumnSurfaceErosion(deepTimeColumns, deepTimeInterval, climateContext, {}, &workQueue);
    const bool deepErosionPreservedFlexure =
        deepErosion.has_value() && deepErosion->transportedCrustMassKilograms > 0.0 &&
        rockCycle::bitwiseDoubleVectorsEqual(deepTimeColumns.flexuralDeflectionMeters, initialFlexure);

    // 2. Day Time quasi-static bedrock hook (activeQuasiStaticBedrock != nullptr).
    struct HookContext {
        const planetEvolution::QuasiStaticBedrockSnapshot* snapshot = nullptr;
        double retentionFactor = 0.9999;
    };

    auto dayTimeColumns = baseColumns;
    const auto snapshot = planetEvolution::detail::captureQuasiStaticBedrockSnapshot(dayTimeColumns, &workQueue);
    const HookContext hookContext{.snapshot = &snapshot, .retentionFactor = 0.9999};
    const planetColumns::BedrockElevationRefreshHook refreshHook{
        .refreshFunction =
            [](planetColumns::PlanetColumns& targetColumns, core::WorkQueue* queue, const void* rawContext) {
                const auto* typedContext = static_cast<const HookContext*>(rawContext);
                planetEvolution::detail::refreshQuasiStaticBedrockElevation(targetColumns, *typedContext->snapshot,
                                                                            typedContext->retentionFactor, queue);
            },
        .context = &hookContext,
    };
    auto dayErosion = columnErosion::evolveColumnSurfaceErosion(dayTimeColumns, deepTimeInterval, climateContext, {},
                                                                &workQueue, nullptr, &refreshHook);
    const bool dayErosionPreservedFlexure =
        dayErosion.has_value() && dayErosion->transportedCrustMassKilograms > 0.0 &&
        rockCycle::bitwiseDoubleVectorsEqual(dayTimeColumns.flexuralDeflectionMeters, initialFlexure);

    // 3. Aeolian transport with both default hook and Day Time quasi-static hook preserves flexure.
    auto aeolianDeepColumns = baseColumns;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        aeolianDeepColumns.vegetationCarbonMassKilograms[cellIndex] = 0.0;
    }
    auto aeolianDayColumns = aeolianDeepColumns;
    const auto aeolianSnapshot =
        planetEvolution::detail::captureQuasiStaticBedrockSnapshot(aeolianDayColumns, &workQueue);
    const HookContext aeolianHookContext{.snapshot = &aeolianSnapshot, .retentionFactor = 0.9999};
    const planetColumns::BedrockElevationRefreshHook aeolianRefreshHook{
        .refreshFunction = refreshHook.refreshFunction,
        .context = &aeolianHookContext,
    };
    const time::PhysicalInterval aeolianInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(20.0e6 * chronology::secondsPerJulianYear)},
    };
    auto aeolianDeep = columnAeolian::evolveColumnAeolian(aeolianDeepColumns, aeolianInterval, {}, &workQueue);
    auto aeolianDay = columnAeolian::evolveColumnAeolian(aeolianDayColumns, aeolianInterval, {}, &workQueue, nullptr,
                                                         nullptr, &aeolianRefreshHook);
    const bool aeolianPreservedFlexure =
        aeolianDeep.has_value() && aeolianDay.has_value() && aeolianDeep->transportedCrustMassKilograms > 0.0 &&
        aeolianDay->transportedCrustMassKilograms > 0.0 &&
        rockCycle::bitwiseDoubleVectorsEqual(aeolianDeepColumns.flexuralDeflectionMeters, initialFlexure) &&
        rockCycle::bitwiseDoubleVectorsEqual(aeolianDayColumns.flexuralDeflectionMeters, initialFlexure);

    requireSimulationCondition(
        failures, deepErosionPreservedFlexure && dayErosionPreservedFlexure && aeolianPreservedFlexure,
        "Surface erosion (fluvial/glacial/bioturbation/coastal) and aeolian transport never wipe "
        "flexuralDeflectionMeters mid-step in either Deep Time or Day Time");
}

void checkPostFillSpillMergeTerrestrialCryosphereContext(int& failures) {
    auto built = rockCycle::buildBaseRockCyclePlanet(3U, 260.0, true);
    requireSimulationCondition(failures, built.has_value(), "Post-FSM cryosphere test planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();

    std::uint32_t newlyFloodedBasinCell = cellCount;
    std::uint32_t newlyEmergedHighlandCell = cellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const bool isLowBasin = direction.coordinateX < -0.20;
        const bool isHighPeak = direction.coordinateX > 0.50;
        const double felsicMeters = isLowBasin ? 0.0 : (isHighPeak ? 36'000.0 : 18'000.0);
        const double surfaceTemperatureKelvin = isLowBasin ? 262.0 : (isHighPeak ? 250.0 : 282.0);
        rockCycle::configureColumnCrustAndThermalState(columns, cellIndex, 7'000.0, felsicMeters, 370.0,
                                                       surfaceTemperatureKelvin);
        // Intentionally mismatch pre-routing water: leave low basin dry so Fill-Spill-Merge floods it, and place
        // perched water on the cold high peak so Fill-Spill-Merge drains it completely to subaerial land!
        if (isHighPeak) {
            columns.waterMassKilograms[cellIndex] = 200.0 * area * waterDensityKilogramsPerCubicMeter;
            if (newlyEmergedHighlandCell == cellCount) {
                newlyEmergedHighlandCell = cellIndex;
            }
        } else if (isLowBasin) {
            columns.waterMassKilograms[cellIndex] = 0.0;
            if (newlyFloodedBasinCell == cellCount && direction.coordinateX < -0.75) {
                newlyFloodedBasinCell = cellIndex;
            }
        } else {
            columns.waterMassKilograms[cellIndex] = 2'500.0 * area * waterDensityKilogramsPerCubicMeter;
        }
    }
    planetColumns::computeColumnIsostasy(columns);
    rockCycle::configureTemperateNitrogenCarbonDioxideAtmosphere(columns, 100.0, 100'000.0, 275.0);

    core::WorkQueue workQueue(4U);
    columnHydrosphere::HydrosphereErosionClimateContext climateContext{};
    const time::PhysicalInterval hydrosphereInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e5 * chronology::secondsPerJulianYear)},
    };
    const auto hydrosphereResult =
        columnHydrosphere::evolveColumnHydrosphere(columns, hydrosphereInterval, {}, &workQueue, true, &climateContext);
    requireSimulationCondition(failures,
                               hydrosphereResult.has_value() && climateContext.valid &&
                                   newlyFloodedBasinCell < cellCount && newlyEmergedHighlandCell < cellCount,
                               "Post-FSM cryosphere hydrosphere step succeeds and populates climateContext");
    if (!hydrosphereResult || !climateContext.valid || newlyFloodedBasinCell >= cellCount ||
        newlyEmergedHighlandCell >= cellCount) {
        return;
    }

    bool allWetCellsHaveZeroTerrestrialSnow = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (columns.waterMassKilograms[cellIndex] > 0.0) {
            if (climateContext.equilibriumSnowIceFraction[cellIndex] != 0.0F ||
                climateContext.equilibriumGlacierFraction[cellIndex] != 0.0F ||
                climateContext.snowfallMassBalanceMetersPerSecond[cellIndex] != 0.0) {
                allWetCellsHaveZeroTerrestrialSnow = false;
            }
        }
    }
    const bool newlyFloodedIsWetAndSnowFree =
        columns.waterMassKilograms[newlyFloodedBasinCell] > 0.0 &&
        climateContext.equilibriumSnowIceFraction[newlyFloodedBasinCell] == 0.0F &&
        climateContext.equilibriumGlacierFraction[newlyFloodedBasinCell] == 0.0F &&
        climateContext.snowfallMassBalanceMetersPerSecond[newlyFloodedBasinCell] == 0.0;
    const bool newlyEmergedIsDryAndSnowy = columns.waterMassKilograms[newlyEmergedHighlandCell] == 0.0 &&
                                           climateContext.equilibriumSnowIceFraction[newlyEmergedHighlandCell] > 0.0F;

    requireSimulationCondition(
        failures, allWetCellsHaveZeroTerrestrialSnow && newlyFloodedIsWetAndSnowFree && newlyEmergedIsDryAndSnowy,
        "Hydrosphere terrestrial snow/glacier climate context matches post-routeBasinFillSpillMerge land/water state");
}

void checkPreAtmosphereRelevelingAndSnowAwareBareAlbedo(int& failures) {
    auto built = rockCycle::buildBaseRockCyclePlanet(3U, 260.0, true);
    requireSimulationCondition(failures, built.has_value(), "Re-leveling & snow-albedo test planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();

    std::uint32_t upliftedIcyCell = cellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const bool isOcean = direction.coordinateX < 0.0;
        const bool isColdContinent = !isOcean;
        const double felsicMeters = isOcean ? 0.0 : 28'000.0;
        const double surfaceTemperatureKelvin = isColdContinent ? 248.0 : 282.0;
        rockCycle::configureColumnCrustAndThermalState(columns, cellIndex, 7'000.0, felsicMeters, 370.0,
                                                       surfaceTemperatureKelvin);
        columns.waterMassKilograms[cellIndex] = isOcean ? (2'500.0 * area * waterDensityKilogramsPerCubicMeter) : 0.0;
        if (isColdContinent && upliftedIcyCell == cellCount && direction.coordinateX > 0.65) {
            upliftedIcyCell = cellIndex;
            // Place stale pre-uplift water + sea ice on the newly uplifted cold continent cell.
            columns.waterMassKilograms[cellIndex] = 20.0 * area * waterDensityKilogramsPerCubicMeter;
            columns.surfaceIceMassKilograms[cellIndex] =
                2.0 * area * columnHydrosphere::seaIceDensityKilogramsPerCubicMeter;
            columns.surfaceIceFraction[cellIndex] = 0.8;
        }
    }
    planetColumns::computeColumnIsostasy(columns);
    assignZeroMeanSyntheticFlexure(columns, 1'800.0);
    rockCycle::configureTemperateNitrogenCarbonDioxideAtmosphere(columns, 100.0, 100'000.0, 270.0);

    core::WorkQueue workQueue(4U);
    const auto balanceBefore = planetColumns::validateAndComputePlanetColumnBalance(columns, &workQueue);
    const std::vector<double> flexureBefore = columns.flexuralDeflectionMeters;
    const auto releveled = columnHydrosphere::relevelHydrostaticSurfaceBasins(columns, {}, &workQueue);
    const auto balanceAfter = planetColumns::validateAndComputePlanetColumnBalance(columns, &workQueue);
    requireSimulationCondition(failures,
                               balanceBefore.has_value() && releveled.has_value() && balanceAfter.has_value() &&
                                   upliftedIcyCell < cellCount,
                               "Pre-atmosphere hydrostatic basin re-leveling validates cleanly");
    if (!balanceBefore || !releveled || !balanceAfter || upliftedIcyCell >= cellCount) {
        return;
    }

    const double waterMassDrift = std::abs(balanceAfter->waterMassKilograms - balanceBefore->waterMassKilograms) /
                                  std::max(balanceBefore->waterMassKilograms, 1.0);
    const double energyDrift =
        std::abs(balanceAfter->totalInternalEnergyJoules - balanceBefore->totalInternalEnergyJoules) /
        std::max(balanceBefore->totalInternalEnergyJoules, 1.0);
    const bool strandedIceCleared = columns.waterMassKilograms[upliftedIcyCell] == 0.0 &&
                                    columns.surfaceIceMassKilograms[upliftedIcyCell] == 0.0 &&
                                    columns.surfaceIceFraction[upliftedIcyCell] == 0.0;
    const bool flexurePreserved = rockCycle::bitwiseDoubleVectorsEqual(columns.flexuralDeflectionMeters, flexureBefore);

    // Verify snow-aware summarizeGlobalSurfaceColumns bare Bond albedo agrees with column-climate/column-thermal.
    const auto surfaceSummary = columnAtmosphere::summarizeGlobalSurfaceColumns(columns, &workQueue);
    const auto latitudeFactors = columnThermal::detail::acquireNormalizedLatitudeInsolationFactors(grid);
    std::vector<double> snowCover;
    const double expectedSnowBareAlbedo =
        std::clamp(columnClimate::evaluateTerrestrialSnowCoverAndMeanBareAlbedo(
                       columns, *latitudeFactors, true, surfaceSummary.totalSpatialSurfaceWaterMassKilograms, snowCover,
                       &workQueue, nullptr, surfaceSummary.meanSurfaceTemperatureKelvin),
                   0.0, 0.9);
    // Compute snow-free reference by temporarily evaluating with uniformInsolationControl = true (disables land snow).
    auto noSnowColumns = columns;
    noSnowColumns.parameters.uniformInsolationControl = true;
    const auto noSnowSummary = columnAtmosphere::summarizeGlobalSurfaceColumns(noSnowColumns, &workQueue);

    requireSimulationCondition(
        failures,
        waterMassDrift < 1.0e-14 && energyDrift < 1.0e-15 && strandedIceCleared && flexurePreserved &&
            std::abs(surfaceSummary.meanBareBondAlbedo - expectedSnowBareAlbedo) < 1.0e-12 &&
            surfaceSummary.meanBareBondAlbedo > noSnowSummary.meanBareBondAlbedo + 0.05,
        "Hydrostatic basin re-leveling conserves water & latent energy while preserving flexure, and "
        "summarizeGlobalSurfaceColumns computes snow-aware bare Bond albedo matching column-thermal");
}

void checkDeepTimePreSurfaceFlexureAndStepwiseMaxwellEquivalence(int& failures) {
    core::WorkQueue workQueue(4U);

    // 1. Deep Time Maxwell viscoelastic relaxation stepwise equivalence: 1 x +5 Myr vs 5 x +1 Myr on a cold cratonic
    //    orogenic load (verifies Maxwell relaxation is NEVER double-applied across Strang-split flexure passes).
    auto built = rockCycle::buildBaseRockCyclePlanet(3U, 270.0, false);
    requireSimulationCondition(failures, built.has_value(), "Maxwell equivalence test planet initializes");
    if (!built) {
        return;
    }
    auto maxwellPlanet = std::move(*built);
    const auto& grid = *maxwellPlanet.grid;
    const std::uint32_t cellCount = maxwellPlanet.columnCount();
    std::uint32_t ridgeCell = cellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const bool isRidge = direction.coordinateX > 0.85;
        const double felsicMeters = isRidge ? 30'000.0 : 20'000.0;
        rockCycle::configureColumnCrustAndThermalState(maxwellPlanet, cellIndex, 7'000.0, felsicMeters, 340.0, 270.0);
        maxwellPlanet.lithosphereThicknessMeters[cellIndex] = 120'000.0;
        maxwellPlanet.cratonicKeelThicknessMeters[cellIndex] = 40'000.0;
        // Start with uniform background relaxed mass so the +10 km ridge is an unrelaxed flexural load.
        maxwellPlanet.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] =
            7'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter +
            20'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
        if (isRidge && ridgeCell == cellCount && area > 0.0) {
            ridgeCell = cellIndex;
        }
    }
    planetColumns::computeColumnIsostasy(maxwellPlanet, &workQueue);

    const double initialRelaxedMassPerArea = maxwellPlanet.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[ridgeCell];
    const double initialCurrentMassPerArea =
        (maxwellPlanet.basaltMassKilograms[ridgeCell] + maxwellPlanet.felsicMassKilograms[ridgeCell] +
         maxwellPlanet.surfaceIronMassKilograms[ridgeCell]) /
        grid.cellAreasSquareMeters[ridgeCell];
    const double initialElasticThickness =
        columnFlexure::computeEffectiveElasticThicknessMeters(maxwellPlanet, ridgeCell, -1.0, 0.0);
    const double initialRelaxationTimescale = columnFlexure::computeFlexuralRelaxationTimescaleSeconds(
        initialElasticThickness, maxwellPlanet.surfaceLiquidFraction[ridgeCell]);

    const std::int64_t oneMillionYearsSeconds = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
    const planetEvolution::PlanetStepInputs inputs{.workQueue = &workQueue, .enableSurfaceErosion = false};

    const std::int64_t modernEpochSeconds = static_cast<std::int64_t>(chronology::planetGenerationEnd.epochSeconds);
    auto singleFiveMillionYearStep =
        planetEvolution::advancePlanetColumns(maxwellPlanet,
                                              time::PhysicalInterval{
                                                  .beginSeconds = time::ExactSeconds{modernEpochSeconds},
                                                  .durationSeconds = time::ExactSeconds{5 * oneMillionYearsSeconds},
                                              },
                                              inputs);
    planetColumns::PlanetColumns splitState = maxwellPlanet;
    bool allSplitStepsSucceeded = true;
    for (int stepIndex = 0; stepIndex < 5; ++stepIndex) {
        auto stepResult = planetEvolution::advancePlanetColumns(
            splitState,
            time::PhysicalInterval{
                .beginSeconds = time::ExactSeconds{modernEpochSeconds + stepIndex * oneMillionYearsSeconds},
                .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds},
            },
            inputs);
        if (!stepResult) {
            allSplitStepsSucceeded = false;
            break;
        }
        splitState = std::move(stepResult->columns);
    }

    requireSimulationCondition(failures,
                               singleFiveMillionYearStep.has_value() && allSplitStepsSucceeded && ridgeCell < cellCount,
                               "Deep Time +5 Myr and 5 x +1 Myr Maxwell relaxation runs succeed");
    if (singleFiveMillionYearStep && allSplitStepsSucceeded && ridgeCell < cellCount) {
        const double singleRelaxedDelta =
            singleFiveMillionYearStep->columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[ridgeCell] -
            initialRelaxedMassPerArea;
        const double splitRelaxedDelta =
            splitState.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[ridgeCell] - initialRelaxedMassPerArea;
        const double expectedFraction =
            -std::expm1(-(5.0 * static_cast<double>(oneMillionYearsSeconds)) / initialRelaxationTimescale);
        const double observedSingleFraction =
            singleRelaxedDelta / std::max(initialCurrentMassPerArea - initialRelaxedMassPerArea, 1.0);
        const double stepwiseRelativeDifference =
            std::abs(singleRelaxedDelta - splitRelaxedDelta) / std::max(std::abs(splitRelaxedDelta), 1.0);
        const double analyticalRelativeDifference =
            std::abs(observedSingleFraction - expectedFraction) / std::max(expectedFraction, 1.0e-6);
        const double deflectionDifferenceMeters =
            std::abs(singleFiveMillionYearStep->columns.flexuralDeflectionMeters[ridgeCell] -
                     splitState.flexuralDeflectionMeters[ridgeCell]);
        if (currentTest.verbose) {
            std::printf("  [SIM-SPLIT Maxwell +5 vs 5x+1] singleFrac=%.5f splitDelta=%.3e singleDelta=%.3e "
                        "analyticFrac=%.5f stepRelDiff=%.3e analyticRelDiff=%.3e dFlex=%.3f m\n",
                        observedSingleFraction, splitRelaxedDelta, singleRelaxedDelta, expectedFraction,
                        stepwiseRelativeDifference, analyticalRelativeDifference, deflectionDifferenceMeters);
        }
        requireSimulationCondition(
            failures,
            singleRelaxedDelta > 0.0 && stepwiseRelativeDifference < 0.05 && analyticalRelativeDifference < 0.15 &&
                deflectionDifferenceMeters < 20.0 &&
                std::abs(singleFiveMillionYearStep->columns.flexuralDeflectionMeters[ridgeCell]) > 10.0,
            "Strang-split Deep Time flexure matches +5 Myr vs 5 x +1 Myr Maxwell relaxation without double-counting");
    }

    // 2. Deep Time pre-surface flexure bends a heavy unrelaxed seamount/iron load basin BEFORE surface evolution so
    //    hydrosphere pools water directly in the flexed depression and erosion evolves over flexed topography.
    auto moatBuilt = rockCycle::buildBaseRockCyclePlanet(4U, 290.0, true);
    requireSimulationCondition(failures, moatBuilt.has_value(), "Deep Time flexural basin test planet initializes");
    if (moatBuilt) {
        auto moatPlanet = std::move(*moatBuilt);
        const auto& moatGrid = *moatPlanet.grid;
        const std::uint32_t moatCellCount = moatPlanet.columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < moatCellCount; ++cellIndex) {
            const auto& direction = moatGrid.cellDirections[cellIndex];
            const double area = moatGrid.cellAreasSquareMeters[cellIndex];
            const bool isLoadPeak = direction.coordinateX > 0.94;
            const bool isContinent = direction.coordinateX < -0.55;
            const double felsicMeters = isContinent ? 24'000.0 : (isLoadPeak ? 26'000.0 : 0.0);
            const double basaltMeters = isLoadPeak ? 20'000.0 : 7'000.0;
            rockCycle::configureColumnCrustAndThermalState(moatPlanet, cellIndex, basaltMeters, felsicMeters, 350.0,
                                                           290.0);
            moatPlanet.lithosphereThicknessMeters[cellIndex] = 85'000.0;
            moatPlanet.cratonicKeelThicknessMeters[cellIndex] = isContinent ? 30'000.0 : 0.0;
            moatPlanet.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cellIndex] =
                7'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter +
                (isContinent ? 24'000.0 : 0.0) * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
            moatPlanet.waterMassKilograms[cellIndex] = 35.0 * area * waterDensityKilogramsPerCubicMeter;
        }
        planetColumns::computeColumnIsostasy(moatPlanet, &workQueue);
        rockCycle::configureTemperateNitrogenCarbonDioxideAtmosphere(moatPlanet, 200.0, 100'000.0, 290.0);
        const auto moatInitialBalance = planetColumns::computePlanetColumnBalance(moatPlanet, &workQueue);
        moatPlanet.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
            columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
                moatPlanet.atmosphere, 290.0, moatInitialBalance.meanMantleTemperatureKelvin,
                moatInitialBalance.waterMassKilograms, moatInitialBalance.surfaceIceMassKilograms);

        auto moatStep = planetEvolution::advancePlanetColumns(
            moatPlanet,
            time::PhysicalInterval{
                .beginSeconds = time::ExactSeconds{0},
                .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds},
            },
            planetEvolution::PlanetStepInputs{.workQueue = &workQueue, .enableSurfaceErosion = true});
        requireSimulationCondition(failures, moatStep.has_value(),
                                   "Deep Time foreland moat step with erosion and hydrosphere succeeds");
        if (moatStep) {
            double minimumMoatDeflection = 0.0;
            double maximumMoatWaterDepth = 0.0;
            double maximumFarOceanWaterDepth = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < moatCellCount; ++cellIndex) {
                const auto& direction = moatGrid.cellDirections[cellIndex];
                const double depthMeters =
                    moatStep->columns.waterMassKilograms[cellIndex] /
                    (moatGrid.cellAreasSquareMeters[cellIndex] * waterDensityKilogramsPerCubicMeter);
                if (direction.coordinateX > 0.78 && direction.coordinateX <= 0.94) {
                    minimumMoatDeflection =
                        std::min(minimumMoatDeflection, moatStep->columns.flexuralDeflectionMeters[cellIndex]);
                    maximumMoatWaterDepth = std::max(maximumMoatWaterDepth, depthMeters);
                } else if (direction.coordinateX > -0.20 && direction.coordinateX < 0.20) {
                    maximumFarOceanWaterDepth = std::max(maximumFarOceanWaterDepth, depthMeters);
                }
            }
            if (currentTest.verbose) {
                std::printf("  [SIM-SPLIT Deep-Time Moat] minMoatFlex=%.1f m moatDepth=%.1f m farOceanDepth=%.1f m "
                            "eroded=%.3e kg\n",
                            minimumMoatDeflection, maximumMoatWaterDepth, maximumFarOceanWaterDepth,
                            moatStep->erosion.transportedCrustMassKilograms);
            }
            requireSimulationCondition(
                failures,
                minimumMoatDeflection < -150.0 && maximumMoatWaterDepth > maximumFarOceanWaterDepth + 150.0 &&
                    moatStep->erosion.transportedCrustMassKilograms > 0.0,
                "Deep Time pre-surface flexure forms a foreland moat before surface evolution so water pools in the "
                "flexed moat and erosion evolves over flexed topography");
        }
    }
}

void checkMarineCarbonateAndReefsAvoidNewlyUpliftedLand(int& failures) {
    auto built = rockCycle::buildBaseRockCyclePlanet(3U, 296.0, true);
    requireSimulationCondition(failures, built.has_value(), "Uplifted-land carbonate test planet initializes");
    if (!built) {
        return;
    }
    auto columns = std::move(*built);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    columns.parameters.enableBiosphere = true;
    columns.parameters.enableBolideBombardment = false;

    const double surfaceArea = grid.totalSurfaceAreaSquareMeters;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    columns.atmosphere = {};
    columns.atmosphere.atmosphericCarbonDioxideMassKilograms = (5'000.0 * surfaceArea) / gravity;
    columns.atmosphere.atmosphericOxygenMassKilograms = (21'223.0 * surfaceArea) / gravity;
    columns.atmosphere.atmosphericNitrogenMassKilograms = (78'000.0 * surfaceArea) / gravity;
    columns.atmosphere.buriedOrganicCarbonMassKilograms = 1.5e19;
    columns.atmosphere.surfacePressurePascals = 104'223.0;

    std::uint32_t upliftedShelfCell = cellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const bool isLand = direction.coordinateX > 0.15;
        const bool isShallowShelf = !isLand && direction.coordinateX > -0.25;
        if (isLand) {
            rockCycle::configureColumnCrustAndThermalState(columns, cellIndex, 7'000.0, 24'000.0, 380.0, 295.0);
            columns.waterMassKilograms[cellIndex] = 0.0;
        } else {
            const double depthMeters = isShallowShelf ? 25.0 : 2'200.0;
            rockCycle::configureColumnCrustAndThermalState(columns, cellIndex, 7'000.0, isShallowShelf ? 8'000.0 : 0.0,
                                                           380.0, 299.0);
            columns.waterMassKilograms[cellIndex] = depthMeters * area * waterDensityKilogramsPerCubicMeter;
            if (isShallowShelf && upliftedShelfCell == cellCount && std::abs(direction.coordinateY) < 0.25) {
                upliftedShelfCell = cellIndex;
            }
        }
    }
    requireSimulationCondition(failures, upliftedShelfCell < cellCount, "Located shallow shelf cell for uplift test");
    if (upliftedShelfCell >= cellCount) {
        return;
    }

    // Uplift the shallow shelf cell by +26 km felsic crust (mountain peak > +3 km above sea level), while leaving
    // stale pre-uplift waterMassKilograms > 0 to reproduce the post-tectonics pre-hydrosphere state.
    rockCycle::configureColumnCrustAndThermalState(columns, upliftedShelfCell, 7'000.0, 34'000.0, 380.0, 299.0);
    columns.crustCarbonateCarbonDioxideMassKilograms[upliftedShelfCell] = 0.0;
    columns.biogenicCarbonateCarbonDioxideMassKilograms[upliftedShelfCell] = 0.0;
    planetColumns::seedColumnStratigraphyFromBulkScalars(columns, upliftedShelfCell);
    planetColumns::computeColumnIsostasy(columns);

    const auto surfaceSummary = columnAtmosphere::summarizeGlobalSurfaceColumns(columns, nullptr);
    columnAtmosphere::refreshDerivedAtmosphereState(
        columns.atmosphere, gravity, surfaceArea, surfaceSummary.meanSurfaceTemperatureKelvin,
        surfaceSummary.meanBareBondAlbedo, surfaceSummary.totalSpatialSurfaceWaterMassKilograms);
    const auto initialBalance = planetColumns::computePlanetColumnBalance(columns);
    columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
        columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(
            columns.atmosphere, surfaceSummary.meanSurfaceTemperatureKelvin, initialBalance.meanMantleTemperatureKelvin,
            initialBalance.waterMassKilograms, initialBalance.surfaceIceMassKilograms);

    const time::PhysicalInterval stepInterval{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(4'500.0e6 * chronology::secondsPerJulianYear)},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
    };
    core::WorkQueue workQueue(4U);
    auto singleStep = planetEvolution::advancePlanetColumns(
        columns, stepInterval, planetEvolution::PlanetStepInputs{.workQueue = nullptr, .enableSurfaceErosion = true});
    auto multiStep = planetEvolution::advancePlanetColumns(
        columns, stepInterval,
        planetEvolution::PlanetStepInputs{.workQueue = &workQueue, .enableSurfaceErosion = true});
    requireSimulationCondition(failures, singleStep.has_value() && multiStep.has_value(),
                               "Coupled uplifted-shelf planet step succeeds on 1T and 4T");
    if (!singleStep || !multiStep) {
        return;
    }

    const auto& stepped = singleStep->columns;
    const double totalDepositedCarbonate =
        rockCycle::sumVectorCompensated(stepped.crustCarbonateCarbonDioxideMassKilograms);
    const double totalDepositedBiogenic =
        rockCycle::sumVectorCompensated(stepped.biogenicCarbonateCarbonDioxideMassKilograms);
    const bool upliftedCellClean = stepped.waterMassKilograms[upliftedShelfCell] == 0.0 &&
                                   stepped.crustCarbonateCarbonDioxideMassKilograms[upliftedShelfCell] == 0.0 &&
                                   stepped.biogenicCarbonateCarbonDioxideMassKilograms[upliftedShelfCell] == 0.0;
    const bool parityMatches = rockCycle::bitwiseRockCycleArraysEqual(singleStep->columns, multiStep->columns) &&
                               rockCycle::bitwiseDoubleVectorsEqual(singleStep->columns.flexuralDeflectionMeters,
                                                                    multiStep->columns.flexuralDeflectionMeters);

    if (currentTest.verbose) {
        std::printf("  [SIM-SPLIT Uplifted Reef] water=%.3e carb=%.3e bio=%.3e totalCarb=%.3e totalBio=%.3e "
                    "weathered=%.3e pCO2=%.1f meanTs=%.1f parity=%s\n",
                    stepped.waterMassKilograms[upliftedShelfCell],
                    stepped.crustCarbonateCarbonDioxideMassKilograms[upliftedShelfCell],
                    stepped.biogenicCarbonateCarbonDioxideMassKilograms[upliftedShelfCell], totalDepositedCarbonate,
                    totalDepositedBiogenic, singleStep->atmosphere.weatheredCarbonDioxideMassKilograms,
                    stepped.atmosphere.carbonDioxidePartialPressurePascals,
                    singleStep->balance.meanSurfaceTemperatureKelvin, parityMatches ? "PASS" : "FAIL");
    }
    requireSimulationCondition(
        failures,
        upliftedCellClean && totalDepositedCarbonate > 1.0e14 && totalDepositedBiogenic > 1.0e13 && parityMatches,
        "Pre-atmosphere basin re-leveling drains newly uplifted dry land so marine carbonates and biogenic reefs "
        "deposit strictly on wet marine shelves with 1T == 4T bitwise parity");
}

void checkDayTimeResolvedImpactCraterPreservesPlanetaryTrenches(int& failures) {
    // Scan early Hadean deterministic bolide stream on L5 for a basin-forming impactor (M >= 3e16 kg resolves on L5).
    planetColumns::PlanetParameters subdivisionFiveParameters{};
    subdivisionFiveParameters.seed = 42ULL;
    subdivisionFiveParameters.subdivisionLevel = 5U;
    subdivisionFiveParameters.enableAtmosphere = false;
    subdivisionFiveParameters.enableBolideBombardment = true;
    auto subdivisionFiveInitialized = planetEvolution::initializePlanetColumns(subdivisionFiveParameters);
    requireSimulationCondition(failures, subdivisionFiveInitialized.has_value(),
                               "Day-Time resolved-basin L5 planet initializes");
    if (!subdivisionFiveInitialized) {
        return;
    }
    auto columns = std::move(*subdivisionFiveInitialized);
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();

    // Prepare a cold solid planet and locate a deterministic resolved-basin impactor in the early Hadean stream.
    const double characteristicCellSpacingMeters =
        columns.parameters.referenceRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(cellCount));
    const double escapeVelocityMetersPerSecond = std::sqrt(
        2.0 * columns.parameters.surfaceGravityMetersPerSecondSquared * columns.parameters.referenceRadiusMeters);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        rockCycle::configureColumnCrustAndThermalState(columns, cellIndex, 10'000.0, 20'000.0, 360.0, 270.0);
        columns.lithosphereThicknessMeters[cellIndex] = 90'000.0;
    }
    planetColumns::computeColumnIsostasy(columns);
    const auto sampleTarget =
        columnImpacts::sampleColumnImpactTargetProperties(columns, 0U, escapeVelocityMetersPerSecond);

    std::int64_t giantImpactSecond = -1;
    core::Vector3Double giantImpactDirection{1.0, 0.0, 0.0};
    const std::int64_t scanWindowSeconds = static_cast<std::int64_t>(10.0e6 * chronology::secondsPerJulianYear);
    for (std::uint64_t seedCandidate = 1ULL; seedCandidate <= 128ULL && giantImpactSecond < 0; ++seedCandidate) {
        columns.parameters.seed = seedCandidate;
        const auto events = columnImpacts::generateColumnBolideEventsInInterval(
            columns, time::PhysicalInterval{
                         .beginSeconds = time::ExactSeconds{0},
                         .durationSeconds = time::ExactSeconds{scanWindowSeconds},
                     });
        for (const auto& event : events) {
            if (event.projectileMassKilograms < 1.0e17 || event.impactWholeSeconds < 450) {
                continue;
            }
            const auto response = crustalImpacts::computeBolideImpactResponse(event, sampleTarget);
            if (response.rawFinalRimDiameterMeters >=
                columnImpacts::resolvedBasinGridSpacingMultiple * characteristicCellSpacingMeters) {
                giantImpactSecond = event.impactWholeSeconds;
                giantImpactDirection = event.impactDirectionUnit;
                break;
            }
        }
    }
    requireSimulationCondition(failures, giantImpactSecond >= 450,
                               "Located deterministic giant resolved-basin bolide for Day-Time flexure preservation");
    if (giantImpactSecond < 450) {
        return;
    }

    // Locate antipodal cell far from the impact site for the planetary subduction trench.
    const std::uint32_t impactHostCell = world::voronoiSphere::locateVoronoiCell(grid, giantImpactDirection);
    std::uint32_t antipodalTrenchCell = 0U;
    double minimumDotProduct = 1.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double directionDotProduct =
            grid.cellDirections[cellIndex].coordinateX * giantImpactDirection.coordinateX +
            grid.cellDirections[cellIndex].coordinateY * giantImpactDirection.coordinateY +
            grid.cellDirections[cellIndex].coordinateZ * giantImpactDirection.coordinateZ;
        if (directionDotProduct < minimumDotProduct) {
            minimumDotProduct = directionDotProduct;
            antipodalTrenchCell = cellIndex;
        }
    }

    // Assign a zero-mean flexed planetary trench centered on the antipodal hemisphere.
    std::vector<double> rawOffset(cellCount, 0.0);
    double weightedOffsetSum = 0.0;
    double solidAngleSum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double directionDotProduct =
            grid.cellDirections[cellIndex].coordinateX * giantImpactDirection.coordinateX +
            grid.cellDirections[cellIndex].coordinateY * giantImpactDirection.coordinateY +
            grid.cellDirections[cellIndex].coordinateZ * giantImpactDirection.coordinateZ;
        if (directionDotProduct < -0.75) {
            rawOffset[cellIndex] = -2'200.0;
        } else if (directionDotProduct < -0.50) {
            rawOffset[cellIndex] = 250.0;
        }
        weightedOffsetSum += grid.cellSolidAnglesSteradians[cellIndex] * rawOffset[cellIndex];
        solidAngleSum += grid.cellSolidAnglesSteradians[cellIndex];
    }
    const double meanOffset = solidAngleSum > 0.0 ? (weightedOffsetSum / solidAngleSum) : 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double zeroMeanDeflection = rawOffset[cellIndex] - meanOffset;
        columns.flexuralDeflectionMeters[cellIndex] = zeroMeanDeflection;
        columns.elevationMeters[cellIndex] += zeroMeanDeflection;
    }
    const double trenchDeflectionBefore = columns.flexuralDeflectionMeters[antipodalTrenchCell];
    const double impactElevationBefore = columns.elevationMeters[impactHostCell];

    core::WorkQueue workQueue(4U);
    auto dayStep = planetEvolution::advancePlanetColumns(
        columns,
        time::PhysicalInterval{
            .beginSeconds = time::ExactSeconds{giantImpactSecond - 450},
            .durationSeconds = time::ExactSeconds{900},
        },
        planetEvolution::PlanetStepInputs{.workQueue = &workQueue, .enableSurfaceErosion = false});
    requireSimulationCondition(failures, dayStep.has_value(),
                               "Day-Time +900 s step containing a giant resolved impact crater succeeds");
    if (!dayStep) {
        return;
    }

    const double trenchDeflectionAfter = dayStep->columns.flexuralDeflectionMeters[antipodalTrenchCell];
    const double impactElevationAfter = dayStep->columns.elevationMeters[impactHostCell];
    if (currentTest.verbose) {
        std::printf("  [SIM-SPLIT Day-Time Basin] resolvedBasins=%llu maxCraterD=%.0f m trench=%.1f->%.1f m "
                    "impactElev=%.1f->%.1f m\n",
                    static_cast<unsigned long long>(dayStep->impacts.resolvedBasinCount),
                    dayStep->impacts.maximumCraterDiameterMeters, trenchDeflectionBefore, trenchDeflectionAfter,
                    impactElevationBefore, impactElevationAfter);
    }
    requireSimulationCondition(
        failures,
        dayStep->impacts.resolvedBasinCount >= 1U && trenchDeflectionBefore < -1'500.0 &&
            std::abs(trenchDeflectionAfter - trenchDeflectionBefore) < 1.0 &&
            impactElevationAfter < impactElevationBefore - 50.0,
        "Single resolved impact crater during a +900 s Day-Time step excavates the impact basin without collapsing "
        "far-field planetary flexural trenches to zero");
}

} // namespace

int runOperatorSplittingAndFlexureLifecycleCoreTests() {
    int failures = 0;
    checkIsostasyPreservationAndCrustalThicknessRefresh(failures);
    checkMidErosionAndMidAeolianFlexurePreservation(failures);
    checkPostFillSpillMergeTerrestrialCryosphereContext(failures);
    checkPreAtmosphereRelevelingAndSnowAwareBareAlbedo(failures);
    return failures;
}

int runOperatorSplittingAndFlexureLifecycleIntegrationTests() {
    int failures = 0;
    checkDeepTimePreSurfaceFlexureAndStepwiseMaxwellEquivalence(failures);
    checkMarineCarbonateAndReefsAvoidNewlyUpliftedLand(failures);
    checkDayTimeResolvedImpactCraterPreservesPlanetaryTrenches(failures);
    return failures;
}

} // namespace derivean::simulation::test
