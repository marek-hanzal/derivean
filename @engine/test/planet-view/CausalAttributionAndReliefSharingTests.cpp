// Cohesive causal point attribution, zero-copy relief sharing, sandstone bridge eviction, and climate/lithology
// diagnostic layer test suite (339 lines).
#include "planet-view/CausalAttributionAndReliefSharingTests.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-rock-formations/fn/InternalSandstoneRockCityColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <stop_token>
#include <type_traits>

namespace derivean::engine::test {
namespace {

[[nodiscard]] bool allCausalFieldsFinite(const planetView::SurfaceCausalAttribution& attribution) noexcept {
    const double fields[] = {
        attribution.macroElevationMeters,
        attribution.flexuralDeflectionMeters,
        attribution.multiscaleReliefDeltaMeters,
        attribution.tectonicReliefDeltaMeters,
        attribution.fluvialReliefDeltaMeters,
        attribution.glacialVolcanicReliefDeltaMeters,
        attribution.coastalAeolianReliefDeltaMeters,
        attribution.crustAgeSeconds,
        attribution.lithosphereThicknessMeters,
        attribution.cratonicKeelThicknessMeters,
        attribution.brittleDamage,
        attribution.strainRatePerSecond,
        attribution.signedConvergencePerSecond,
        attribution.plateSpeedMetersPerSecond,
        attribution.slabPullLoadKilogramsPerSquareMeter,
        attribution.coarseSiliciclasticThicknessMeters,
        attribution.fineSiliciclasticThicknessMeters,
        attribution.carbonateThicknessMeters,
        attribution.evaporiteThicknessMeters,
        attribution.sedimentLithificationFraction,
        attribution.maficVolcanicEdificeThicknessMeters,
        attribution.felsicVolcanicEdificeThicknessMeters,
        attribution.glacialErosionDepthMeters,
        attribution.impactFluencePerSquareKilometer,
        attribution.impactBurialDepthMeters,
        attribution.waterDepthMeters,
        attribution.surfaceIceFraction,
        attribution.grossPrecipitationMetersPerSecond,
        attribution.potentialEvaporationMetersPerSecond,
        attribution.budykoAridityIndex,
        attribution.runoffDischargeCubicMetersPerSecond,
        attribution.equilibriumSnowIceFraction,
        attribution.equilibriumGlacierFraction,
        attribution.significantWaveHeightMeters,
        attribution.windSpeedTenMetersPerSecond,
        attribution.windEastMetersPerSecond,
        attribution.windNorthMetersPerSecond,
        attribution.oceanVelocityEastMetersPerSecond,
        attribution.oceanVelocityNorthMetersPerSecond,
        attribution.ekmanUpwellingVelocityMetersPerSecond,
        attribution.oceanHeatConvergenceWattsPerSquareMeter,
        attribution.sandAccumulationPotential,
        attribution.deflationLagPotential,
        attribution.canyonWallExposure,
        attribution.seaCliffExposureWeight,
        attribution.duneSandWeight,
        attribution.glacialCirqueWallWeight,
        attribution.glacialMoraineWeight,
        attribution.volcanicConeWeight,
        attribution.volcanicCalderaWeight,
        attribution.exposedBedrockBoost,
        attribution.matteAlbedoRed,
        attribution.matteAlbedoGreen,
        attribution.matteAlbedoBlue,
        attribution.surfaceRoughness,
        attribution.surfaceWetness,
        attribution.snowIceCover,
        attribution.exposedBedrockStrata,
        attribution.sandstoneRockCityWeight,
        attribution.karstTowerWeight,
        attribution.seaCliffArchWeight,
    };
    return std::ranges::all_of(fields, [](double value) noexcept {
        return std::isfinite(value);
    });
}

[[nodiscard]] bool checkSandstoneBridgeFarthestEviction() {
    using namespace surfaceRockFormations;
    PreparedRockFormationColumn column{};
    column.basalFloorElevationMeters = 100.0;
    column.sandstoneBridgeCount = 2U;
    column.sandstoneBridges[0U].horizontalLowerBoundMeters = 10.0;
    column.sandstoneBridges[0U].halfLengthMeters = 9.0;
    column.sandstoneBridges[1U].horizontalLowerBoundMeters = 1.0;
    column.sandstoneBridges[1U].halfLengthMeters = 5.0;

    const detail::SandstoneLatticeCellCandidate firstCell{
        .occupied = true,
        .centerChartMeters = {0.0, 0.0},
        .rawPillarHeightMeters = 14.0,
        .roofElevationMeters = 114.0,
    };
    const detail::SandstoneLatticeCellCandidate secondCell{
        .occupied = true,
        .centerChartMeters = {12.0, 0.0},
        .rawPillarHeightMeters = 14.0,
        .roofElevationMeters = 114.0,
    };
    // pairHash = 0 yields hashBitsToUnitDouble(0) == 0.0 < 0.28; warpedChartMeters = (6, 4.65) places
    // horizontalLowerBoundMeters at 4.65 - (1.75 + 0.40) = 2.50 m, strictly between slot[1] (1.0) and slot[0] (10.0).
    detail::tryInsertSandstoneBridge(column, glm::dvec2{6.0, 4.65}, firstCell, secondCell, 0.85, 0U);

    const bool preservedCloserSlotOne =
        std::abs(column.sandstoneBridges[1U].horizontalLowerBoundMeters - 1.0) < 1.0e-9 &&
        std::abs(column.sandstoneBridges[1U].halfLengthMeters - 5.0) < 1.0e-9;
    const bool evictedFarthestSlotZero =
        std::abs(column.sandstoneBridges[0U].horizontalLowerBoundMeters - 2.50) < 1.0e-6 &&
        std::abs(column.sandstoneBridges[0U].halfLengthMeters - 6.0) < 1.0e-9;
    if (!preservedCloserSlotOne || !evictedFarthestSlotZero) {
        std::fprintf(stderr,
                     "[FAIL] CausalAttributionAndReliefSharingTests: bridge eviction mismatch slot0=%.3f slot1=%.3f\n",
                     column.sandstoneBridges[0U].horizontalLowerBoundMeters,
                     column.sandstoneBridges[1U].horizontalLowerBoundMeters);
        return false;
    }
    return true;
}

[[nodiscard]] bool checkDiagnosticLayers(const simulation::planetColumns::PlanetColumns& columns,
                                         const surfaceExplorer::SurfaceProcessReliefFields& processFields,
                                         std::uint32_t landCell, std::uint32_t oceanCell) {
    const std::uint32_t cellCount = columns.columnCount();
    const auto precipitationLayer = surfaceExplorer::buildPrecipitationDiagnosticLayer(&processFields, cellCount);
    const auto aridityLayer = surfaceExplorer::buildAridityDiagnosticLayer(&processFields, cellCount);
    const auto sedimentLayer = surfaceExplorer::buildSedimentCoverDiagnosticLayer(&columns, cellCount);
    const auto volcanicLayer = surfaceExplorer::buildVolcanicEdificesDiagnosticLayer(&columns, cellCount);
    const auto glacialLayer = surfaceExplorer::buildGlacialErosionDiagnosticLayer(&columns, cellCount);

    const auto layerValid = [cellCount](const surfaceExplorer::DiagnosticSurfaceLayerData& layer) noexcept {
        if (layer.colorsAndScalars.size() != cellCount || !std::isfinite(layer.minimumValue) ||
            !std::isfinite(layer.maximumValue) || layer.maximumValue < layer.minimumValue) {
            return false;
        }
        return std::ranges::all_of(layer.colorsAndScalars, [](const glm::vec4& entry) noexcept {
            return std::isfinite(entry.r) && std::isfinite(entry.g) && std::isfinite(entry.b) && std::isfinite(entry.w);
        });
    };
    const bool allValid = layerValid(precipitationLayer) && layerValid(aridityLayer) && layerValid(sedimentLayer) &&
                          layerValid(volcanicLayer) && layerValid(glacialLayer);
    const bool orderedSediment =
        sedimentLayer.colorsAndScalars[landCell].w > 200.0f && sedimentLayer.colorsAndScalars[oceanCell].w == 0.0f;
    const bool orderedVolcanic = std::abs(volcanicLayer.colorsAndScalars[landCell].w - 1'850.0f) < 1.0f &&
                                 volcanicLayer.colorsAndScalars[oceanCell].w == 0.0f;
    const bool orderedGlacial = std::abs(glacialLayer.colorsAndScalars[landCell].w - 420.0f) < 1.0f &&
                                glacialLayer.colorsAndScalars[oceanCell].w == 0.0f;
    if (!allValid || !orderedSediment || !orderedVolcanic || !orderedGlacial ||
        !(precipitationLayer.maximumValue > 0.0) || !(aridityLayer.maximumValue >= aridityLayer.minimumValue)) {
        std::fprintf(stderr,
                     "[FAIL] CausalAttributionAndReliefSharingTests: diagnostic layer check failed "
                     "(sediment=%.1f/%.1f volcanic=%.1f/%.1f glacial=%.1f/%.1f precipitationMaximum=%.1f)\n",
                     sedimentLayer.colorsAndScalars[landCell].w, sedimentLayer.colorsAndScalars[oceanCell].w,
                     volcanicLayer.colorsAndScalars[landCell].w, volcanicLayer.colorsAndScalars[oceanCell].w,
                     glacialLayer.colorsAndScalars[landCell].w, glacialLayer.colorsAndScalars[oceanCell].w,
                     precipitationLayer.maximumValue);
        return false;
    }
    return true;
}

} // namespace

bool checkCausalAttributionAndReliefSharing() {
    if (!checkSandstoneBridgeFarthestEviction()) {
        return false;
    }

    core::WorkQueue workQueue(2U);
    planetRun::Configuration configuration{};
    configuration.seed = 91U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 0U;
    const auto baseSnapshotResult =
        planetRun::PlanetModel::initialize(configuration, 11U, std::stop_token{}, workQueue);
    if (!baseSnapshotResult || !*baseSnapshotResult || !(*baseSnapshotResult)->columns()) {
        std::fprintf(stderr, "[FAIL] CausalAttributionAndReliefSharingTests: PlanetModel::initialize failed\n");
        return false;
    }

    const planetRun::Snapshot& baseSnapshot = **baseSnapshotResult;
    auto columns = std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.columns());
    columns->revision += 1U;
    columns->parameters.enableAtmosphere = true;
    columns->atmosphere.surfacePressurePascals = 101'325.0;
    columns->atmosphere.scaleHeightMeters = 8'400.0;
    columns->atmosphere.atmosphericNitrogenMassKilograms = 4.0e18;
    columns->atmosphere.atmosphericCarbonDioxideMassKilograms = 2.0e15;
    columns->atmosphere.atmosphericWaterVaporMassKilograms = 1.2e16;

    const auto& grid = *columns->grid;
    const std::uint32_t cellCount = columns->columnCount();
    std::uint32_t landCell = 0U;
    std::uint32_t oceanCell = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        const bool isLand = grid.cellDirections[cellIndex].coordinateX >= 0.0;
        columns->surfaceLiquidFraction[cellIndex] = 0.0;
        columns->crustTemperatureKelvin[cellIndex] = 285.0;
        columns->surfaceTemperatureKelvin[cellIndex] = isLand ? 286.0 : 268.0;
        columns->elevationMeters[cellIndex] = isLand ? 850.0 : -2'200.0;
        columns->flexuralDeflectionMeters[cellIndex] = isLand ? 140.0 : -180.0;
        columns->crustAgeSeconds[cellIndex] = 250.0e6 * simulation::chronology::secondsPerJulianYear;
        columns->lithosphereThicknessMeters[cellIndex] = isLand ? 110'000.0 : 65'000.0;
        columns->cratonicKeelThicknessMeters[cellIndex] = isLand ? 90'000.0 : 0.0;
        columns->brittleDamage[cellIndex] = isLand ? 0.35 : 0.05;
        columns->strainRatePerSecond[cellIndex] = isLand ? 1.5e-15 : 2.0e-16;
        columns->plateVelocityEastMetersPerSecond[cellIndex] = 3.0e-9;
        columns->plateVelocityNorthMetersPerSecond[cellIndex] = 4.0e-9;
        columns->slabPullLoadKilogramsPerSquareMeter[cellIndex] = isLand ? 0.0 : 1.2e7;
        columns->waterMassKilograms[cellIndex] =
            isLand ? 0.0 : (2'200.0 * area * simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter);
        columns->surfaceIceFraction[cellIndex] = isLand ? 0.0 : 0.60;
        columns->surfaceIceMassKilograms[cellIndex] =
            isLand ? 0.0 : (1.5 * area * simulation::columnHydrosphere::seaIceDensityKilogramsPerCubicMeter);
        columns->coarseSiliciclasticMassKilograms[cellIndex] =
            isLand ? (180.0 * area * simulation::planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter) : 0.0;
        columns->fineSiliciclasticMassKilograms[cellIndex] =
            isLand ? (90.0 * area * simulation::planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter) : 0.0;
        columns->crustCarbonateCarbonDioxideMassKilograms[cellIndex] =
            isLand ? ((50.0 * area * simulation::planetColumns::carbonateRockDensityKilogramsPerCubicMeter) /
                      simulation::planetColumns::stoichiometricCarbonateMassPerCarbonDioxideMass)
                   : 0.0;
        columns->evaporiteThicknessMeters[cellIndex] = isLand ? 3.5 : 0.0;
        columns->sedimentLithificationFraction[cellIndex] = isLand ? 0.85 : 0.0;
        columns->maficVolcanicEdificeThicknessMeters[cellIndex] = isLand ? 1'200.0 : 0.0;
        columns->felsicVolcanicEdificeThicknessMeters[cellIndex] = isLand ? 650.0 : 0.0;
        columns->glacialErosionDepthMeters[cellIndex] = isLand ? 420.0 : 0.0;
        columns->impactCraters.cellImpactFluencePerSquareKilometer[cellIndex] = 1.25f;
        columns->impactCraters.cellImpactBurialDepthMeters[cellIndex] = 12.0f;
        if (isLand && grid.cellDirections[cellIndex].coordinateX > grid.cellDirections[landCell].coordinateX) {
            landCell = cellIndex;
        }
        if (!isLand && grid.cellDirections[cellIndex].coordinateX < grid.cellDirections[oceanCell].coordinateX) {
            oceanCell = cellIndex;
        }
    }

    auto sampleCopy = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
    sampleCopy->columns = columns;
    planetRun::Snapshot snapshot = baseSnapshot;
    snapshot.sample = sampleCopy;

    // 1. Verify zero-copy shared ownership between AuthoritativeCrustalReliefData, PlanetarySurfaceRelief, and catalog.
    const auto extracted = surfaceExplorer::acquireAuthoritativeCrustalReliefData(snapshot);
    const auto preparedRelief = surfaceExplorer::prepareSurfaceRelief(snapshot);
    if (!extracted || !preparedRelief || !preparedRelief->planetaryCells) {
        std::fprintf(stderr, "[FAIL] CausalAttributionAndReliefSharingTests: relief preparation failed\n");
        return false;
    }
    const auto& sharedPlanetary = *preparedRelief->planetaryCells;
    const bool zeroCopyShared =
        preparedRelief->planetaryCells.get() == &extracted->relief &&
        sharedPlanetary.cellElevationsMeters.data() == extracted->relief.cellElevationsMeters.data() &&
        sharedPlanetary.hydrosphere.cellWaterDepthMeters.data() ==
            extracted->relief.hydrosphere.cellWaterDepthMeters.data() &&
        sharedPlanetary.processFields.deformation.signedConvergencePerSecond.data() ==
            extracted->relief.processFields.deformation.signedConvergencePerSecond.data() &&
        sharedPlanetary.impactCatalog.get() == &columns->impactCraters;
    if (!zeroCopyShared) {
        std::fprintf(stderr, "[FAIL] CausalAttributionAndReliefSharingTests: zero-copy pointer sharing check failed\n");
        return false;
    }

    // 2. Verify first-class causal point attribution on land, ocean, core, and vacuum.
    const double referenceRadius = columns->parameters.referenceRadiusMeters;
    const core::Vector3Double landSurfacePoint =
        core::scaleVector(grid.cellDirections[landCell], referenceRadius + columns->elevationMeters[landCell] - 5.0);
    const core::Vector3Double oceanSurfacePoint =
        core::scaleVector(grid.cellDirections[oceanCell], referenceRadius + columns->elevationMeters[oceanCell] - 5.0);
    const auto landReading = planetView::inspectPosition(snapshot, landSurfacePoint);
    const auto oceanReading = planetView::inspectPosition(snapshot, oceanSurfacePoint);
    const auto coreReading = planetView::inspectPosition(snapshot, core::Vector3Double{0.0, 0.0, 0.0});
    const auto vacuumReading = planetView::inspectPosition(
        snapshot, core::scaleVector(grid.cellDirections[landCell], referenceRadius + 2.0e6));

    if (!landReading.occupied || !landReading.surfaceAttribution || !oceanReading.occupied ||
        !oceanReading.surfaceAttribution || coreReading.surfaceAttribution.has_value() || vacuumReading.occupied ||
        vacuumReading.surfaceAttribution.has_value()) {
        std::fprintf(stderr, "[FAIL] CausalAttributionAndReliefSharingTests: attribution presence contract failed\n");
        return false;
    }
    const auto& land = *landReading.surfaceAttribution;
    const auto& ocean = *oceanReading.surfaceAttribution;
    const double summedStageDelta = land.tectonicReliefDeltaMeters + land.fluvialReliefDeltaMeters +
                                    land.glacialVolcanicReliefDeltaMeters + land.coastalAeolianReliefDeltaMeters;
    const bool landValuesMatch = allCausalFieldsFinite(land) && allCausalFieldsFinite(ocean) &&
                                 std::abs(land.macroElevationMeters - 850.0) < 1.0e-3 &&
                                 std::abs(land.flexuralDeflectionMeters - 140.0) < 1.0e-3 &&
                                 std::abs(land.multiscaleReliefDeltaMeters - summedStageDelta) < 1.0e-6 &&
                                 std::abs(land.coarseSiliciclasticThicknessMeters - 180.0) < 1.0e-2 &&
                                 std::abs(land.fineSiliciclasticThicknessMeters - 90.0) < 1.0e-2 &&
                                 std::abs(land.carbonateThicknessMeters - 50.0) < 1.0e-2 &&
                                 std::abs(land.evaporiteThicknessMeters - 3.5) < 1.0e-3 &&
                                 std::abs(land.sedimentLithificationFraction - 0.85) < 1.0e-3 &&
                                 std::abs(land.maficVolcanicEdificeThicknessMeters - 1'200.0) < 1.0e-2 &&
                                 std::abs(land.felsicVolcanicEdificeThicknessMeters - 650.0) < 1.0e-2 &&
                                 std::abs(land.glacialErosionDepthMeters - 420.0) < 1.0e-2 &&
                                 std::abs(land.plateSpeedMetersPerSecond - 5.0e-9) < 1.0e-12 &&
                                 std::abs(land.impactFluencePerSquareKilometer - 1.25) < 1.0e-3 &&
                                 std::abs(land.impactBurialDepthMeters - 12.0) < 1.0e-3 &&
                                 land.waterDepthMeters == 0.0 && ocean.waterDepthMeters > 2'100.0 &&
                                 std::abs(ocean.surfaceIceFraction - 0.60) < 1.0e-3 && land.matteAlbedoRed >= 0.0 &&
                                 land.matteAlbedoRed <= 1.0 && land.surfaceRoughness >= 0.0 &&
                                 land.surfaceRoughness <= 1.0;
    if (!landValuesMatch) {
        std::fprintf(stderr,
                     "[FAIL] CausalAttributionAndReliefSharingTests: land/ocean causal value mismatch "
                     "(macro=%.2f flex=%.2f coarse=%.2f waterOcean=%.1f iceOcean=%.2f)\n",
                     land.macroElevationMeters, land.flexuralDeflectionMeters, land.coarseSiliciclasticThicknessMeters,
                     ocean.waterDepthMeters, ocean.surfaceIceFraction);
        return false;
    }

    return checkDiagnosticLayers(*columns, extracted->relief.processFields, landCell, oceanCell);
}

} // namespace derivean::engine::test
