// Cohesive causal point attribution, zero-copy relief sharing, fast live-playback relief cache isolation, sandstone
// bridge eviction, and climate/lithology/biosphere diagnostic layer test suite (900 lines).
#include "planet-view/CausalAttributionAndReliefSharingTests.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "planet-run/schema/RunStatus.hpp"
#include "planet-view/fn/BuildSurfaceCausalAttribution.hpp"
#include "planet-view/fn/InternalSurfaceAttributionInterpolation.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/BuildDiagnosticSurfaceMapLayers.hpp"
#include "surface-relief/fn/ClimateLithologyDiagnosticPalettes.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "surface-rock-formations/fn/InternalRockFormationGeologicalStructure.hpp"
#include "surface-rock-formations/fn/InternalSandstoneRockCityColumns.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <numbers>
#include <stop_token>
#include <type_traits>
#include <vector>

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
        attribution.biogenicCarbonateThicknessMeters,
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
        attribution.oxygenPartialPressurePascals,
        attribution.ozoneColumnDobsonUnits,
        attribution.buriedOrganicCarbonMassKilograms,
        attribution.crustalOxidizedOxygenMassKilograms,
        attribution.soilThicknessMeters,
        attribution.vegetationBiomassKilogramsPerSquareMeter,
        attribution.leafAreaIndex,
        attribution.canopyCoverFraction,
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
    const auto soilLayer = surfaceExplorer::buildSoilThicknessDiagnosticLayer(&columns, cellCount);
    const auto biomassLayer = surfaceExplorer::buildVegetationBiomassDiagnosticLayer(&columns, cellCount);
    const auto biogenicCarbonateLayer = surfaceExplorer::buildBiogenicCarbonateDiagnosticLayer(&columns, cellCount);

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
                          layerValid(volcanicLayer) && layerValid(glacialLayer) && layerValid(soilLayer) &&
                          layerValid(biomassLayer) && layerValid(biogenicCarbonateLayer);
    const bool orderedSediment =
        sedimentLayer.colorsAndScalars[landCell].w > 200.0f && sedimentLayer.colorsAndScalars[oceanCell].w < 30.0f;
    const bool orderedVolcanic = std::abs(volcanicLayer.colorsAndScalars[landCell].w - 1'850.0f) < 1.0f &&
                                 volcanicLayer.colorsAndScalars[oceanCell].w == 0.0f;
    const bool orderedGlacial = std::abs(glacialLayer.colorsAndScalars[landCell].w - 420.0f) < 1.0f &&
                                glacialLayer.colorsAndScalars[oceanCell].w == 0.0f;
    const bool orderedSoil = std::abs(soilLayer.colorsAndScalars[landCell].w - 0.85f) < 1.0e-2f &&
                             soilLayer.colorsAndScalars[oceanCell].w == 0.0f;
    const bool orderedBiomass = std::abs(biomassLayer.colorsAndScalars[landCell].w - 8.5f) < 1.0e-2f &&
                                biomassLayer.colorsAndScalars[oceanCell].w == 0.0f;
    const bool orderedBiogenicCarbonate =
        std::abs(biogenicCarbonateLayer.colorsAndScalars[landCell].w - 20.0f) < 1.0e-1f &&
        std::abs(biogenicCarbonateLayer.colorsAndScalars[oceanCell].w - 12.0f) < 1.0e-1f;
    const auto zeroBiogenicLayer = surfaceExplorer::buildBiogenicCarbonateDiagnosticLayer(nullptr, 3U);
    const glm::vec3 zeroBiogenicStop = surfaceExplorer::detail::biogenicCarbonatePaletteStops.front();
    const bool zeroBiogenicNeutralDark =
        zeroBiogenicLayer.colorsAndScalars.size() == 3U && zeroBiogenicLayer.maximumValue == 0.0 &&
        glm::length(glm::vec3{zeroBiogenicLayer.colorsAndScalars[0U]} - zeroBiogenicStop) < 1.0e-5f;
    if (!allValid || !orderedSediment || !orderedVolcanic || !orderedGlacial || !orderedSoil || !orderedBiomass ||
        !orderedBiogenicCarbonate || !zeroBiogenicNeutralDark || !(precipitationLayer.maximumValue > 0.0) ||
        !(aridityLayer.maximumValue >= aridityLayer.minimumValue)) {
        std::fprintf(stderr,
                     "[FAIL] CausalAttributionAndReliefSharingTests: diagnostic layer check failed "
                     "(sediment=%.1f/%.1f volcanic=%.1f/%.1f glacial=%.1f/%.1f precipitationMaximum=%.1f)\n",
                     sedimentLayer.colorsAndScalars[landCell].w, sedimentLayer.colorsAndScalars[oceanCell].w,
                     volcanicLayer.colorsAndScalars[landCell].w, volcanicLayer.colorsAndScalars[oceanCell].w,
                     glacialLayer.colorsAndScalars[landCell].w, glacialLayer.colorsAndScalars[oceanCell].w,
                     precipitationLayer.maximumValue);
        return false;
    }

    // Verify uniform-zero vacuum aridity returns neutral zero stop (stops.front()) rather than mid-ramp ochre,
    // and logarithmic aridity legend swatches match the exact logarithmic cell color mapping at linear midpoint.
    surfaceExplorer::SurfaceProcessReliefFields vacuumProcessFields{};
    vacuumProcessFields.drainage.budykoAridityIndex.assign(3U, 0.0f);
    const auto vacuumAridityLayer = surfaceExplorer::buildAridityDiagnosticLayer(&vacuumProcessFields, 3U);
    const glm::vec3 zeroAridityStop = surfaceExplorer::detail::aridityPaletteStops.front();
    const bool vacuumUsesZeroStop =
        vacuumAridityLayer.colorsAndScalars.size() == 3U &&
        glm::length(glm::vec3{vacuumAridityLayer.colorsAndScalars[0U]} - zeroAridityStop) < 1.0e-5f &&
        glm::length(glm::vec3{vacuumAridityLayer.colorsAndScalars[1U]} - zeroAridityStop) < 1.0e-5f;

    surfaceExplorer::SurfaceProcessReliefFields gradedProcessFields{};
    gradedProcessFields.drainage.budykoAridityIndex = {0.0f, 4.0f, 6.0f, 10.0f};
    const auto gradedAridityLayer = surfaceExplorer::buildAridityDiagnosticLayer(&gradedProcessFields, 4U);
    // With 16 legend swatches (indices 0..15), indices 6 and 9 sit at exact linear fractions 6/15 = 0.4 -> 4.0
    // and 9/15 = 0.6 -> 6.0 over [0, 10], matching the logarithmic cell color mapping for cells 1 and 2.
    const glm::vec3 lowerMiddleCellColor{gradedAridityLayer.colorsAndScalars[1U]};
    const glm::vec3 upperMiddleCellColor{gradedAridityLayer.colorsAndScalars[2U]};
    const glm::vec3 lowerMiddleSwatchColor = gradedAridityLayer.legendSwatchColors[6U];
    const glm::vec3 upperMiddleSwatchColor = gradedAridityLayer.legendSwatchColors[9U];
    const bool midpointLegendMatchesCell = glm::length(lowerMiddleSwatchColor - lowerMiddleCellColor) < 1.0e-5f &&
                                           glm::length(upperMiddleSwatchColor - upperMiddleCellColor) < 1.0e-5f;
    if (!vacuumUsesZeroStop || !midpointLegendMatchesCell) {
        std::fprintf(stderr,
                     "[FAIL] CausalAttributionAndReliefSharingTests: aridity zero/legend swatch contract failed "
                     "(vacuumZero=%d lowerDifference=%.5f upperDifference=%.5f)\n",
                     vacuumUsesZeroStop ? 1 : 0,
                     static_cast<double>(glm::length(lowerMiddleSwatchColor - lowerMiddleCellColor)),
                     static_cast<double>(glm::length(upperMiddleSwatchColor - upperMiddleCellColor)));
        return false;
    }
    return true;
}

[[nodiscard]] bool checkPolarVelocityTransportAndEvaporiteGating() {
    // 1. Symmetric polar triangle around +Y pole carrying uniform 3D cross-polar velocity (1, 0, 0) m/s.
    // Naive scalar East/North averaging cancels to (0, 0); Levi-Civita parallel transport preserves exact speed.
    constexpr double colatitudeRadians = 2.0 * (std::numbers::pi / 180.0);
    const double sineColatitude = std::sin(colatitudeRadians);
    const double cosineColatitude = std::cos(colatitudeRadians);
    std::vector<core::Vector3Double> polarDirections(3U);
    std::vector<double> velocityEast(3U, 0.0);
    std::vector<double> velocityNorth(3U, 0.0);
    const core::Vector3Double crossPolarFlow{1.0, 0.0, 0.0};
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const double azimuth = static_cast<double>(corner) * (2.0 * std::numbers::pi / 3.0);
        const core::Vector3Double normal{sineColatitude * std::cos(azimuth), cosineColatitude,
                                         sineColatitude * std::sin(azimuth)};
        polarDirections[corner] = normal;
        core::Vector3Double eastTangent{};
        core::Vector3Double northTangent{};
        core::computeLocalEastNorthTangents(normal, eastTangent, northTangent);
        const core::Vector3Double tangentFlow = core::subtractVectors(
            crossPolarFlow, core::scaleVector(normal, core::computeDotProduct(crossPolarFlow, normal)));
        velocityEast[corner] = core::computeDotProduct(tangentFlow, eastTangent);
        velocityNorth[corner] = core::computeDotProduct(tangentFlow, northTangent);
    }
    const std::array<std::uint32_t, 3U> vertices{0U, 1U, 2U};
    const std::array<double, 3U> equalWeights{1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0};
    const double naiveEast = (velocityEast[0U] + velocityEast[1U] + velocityEast[2U]) / 3.0;
    const double naiveNorth = (velocityNorth[0U] + velocityNorth[1U] + velocityNorth[2U]) / 3.0;
    const auto transported = planetView::detail::interpolateSphericalTangentVector(
        velocityEast, velocityNorth, polarDirections, vertices, equalWeights, glm::dvec3{0.0, 1.0, 0.0});
    const double transportedSpeed = std::hypot(transported.east, transported.north);
    if (!(std::hypot(naiveEast, naiveNorth) < 1.0e-3) || std::abs(transportedSpeed - 1.0) > 5.0e-3) {
        std::fprintf(stderr,
                     "[FAIL] CausalAttributionAndReliefSharingTests: polar velocity transport failed "
                     "(naive=%.4f transported=%.4f)\n",
                     std::hypot(naiveEast, naiveNorth), transportedSpeed);
        return false;
    }

    // 2. Rock-formation geological structure must gate evaporitePolygonsWeight strictly on evaporiteThicknessMeters.
    surfaceExplorer::SurfaceProcessPointSample unevolvedPlayaProcess{};
    unevolvedPlayaProcess.closedBasinEvaporiteIndex = 0.95f;
    unevolvedPlayaProcess.evaporiteThicknessMeters = 0.0f;
    surfaceRockFormations::RockFormationTileMesh unevolvedMesh{};
    surfaceRockFormations::detail::populateRockFormationTileGeologicalStructure(unevolvedPlayaProcess, {1.0, 0.0},
                                                                                unevolvedMesh);
    auto evolvedPlayaProcess = unevolvedPlayaProcess;
    evolvedPlayaProcess.evaporiteThicknessMeters = 4.0f;
    surfaceRockFormations::RockFormationTileMesh evolvedMesh{};
    surfaceRockFormations::detail::populateRockFormationTileGeologicalStructure(evolvedPlayaProcess, {1.0, 0.0},
                                                                                evolvedMesh);
    if (unevolvedMesh.evaporitePolygonsWeight != 0.0f || evolvedMesh.evaporitePolygonsWeight != 1.0f) {
        std::fprintf(stderr,
                     "[FAIL] CausalAttributionAndReliefSharingTests: evaporitePolygonsWeight gating failed "
                     "(unevolved=%.3f evolved=%.3f)\n",
                     static_cast<double>(unevolvedMesh.evaporitePolygonsWeight),
                     static_cast<double>(evolvedMesh.evaporitePolygonsWeight));
        return false;
    }
    return true;
}

[[nodiscard]] bool checkFastOrbitalLivePlaybackReliefAndCacheSafety() {
    core::WorkQueue workQueue(4U);
    for (const std::uint32_t subdivisionLevel : {4U, 5U}) {
        planetRun::Configuration configuration{};
        configuration.seed = 42U;
        configuration.surfaceRefinements = subdivisionLevel;
        configuration.stepCount = 4568U;
        configuration.targetStep = 0U;
        const auto baseResult =
            planetRun::PlanetModel::initialize(configuration, 500U + subdivisionLevel, std::stop_token{}, workQueue);
        if (!baseResult || !*baseResult || !(*baseResult)->columns()) {
            std::fprintf(stderr, "[FAIL] CausalAttributionAndReliefSharingTests: L%u initialize failed\n",
                         subdivisionLevel);
            return false;
        }

        const planetRun::Snapshot& baseSnapshot = **baseResult;
        auto columns = std::make_shared<simulation::planetColumns::PlanetColumns>(*baseSnapshot.columns());
        columns->revision += 10U;
        columns->parameters.enableAtmosphere = true;
        columns->atmosphere.surfacePressurePascals = 101'325.0;
        columns->atmosphere.scaleHeightMeters = 8'400.0;
        columns->atmosphere.atmosphericNitrogenMassKilograms = 4.0e18;
        columns->atmosphere.atmosphericOxygenMassKilograms = 1.15e18;
        columns->atmosphere.atmosphericCarbonDioxideMassKilograms = 2.0e15;
        columns->atmosphere.atmosphericWaterVaporMassKilograms = 1.2e16;
        columns->atmosphere.oxygenPartialPressurePascals = 21'223.0;

        const auto& grid = *columns->grid;
        const std::uint32_t cellCount = columns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = grid.cellDirections[cellIndex];
            const double area = grid.cellAreasSquareMeters[cellIndex];
            const bool oceanCell = direction.coordinateX < 0.25;
            const double latitudeSine = direction.coordinateY;
            const double surfaceTemperature = 292.0 - 44.0 * latitudeSine * latitudeSine;
            columns->elevationMeters[cellIndex] = oceanCell ? -1'800.0 : 650.0;
            columns->surfaceTemperatureKelvin[cellIndex] = surfaceTemperature;
            columns->crustTemperatureKelvin[cellIndex] = surfaceTemperature;
            columns->surfaceLiquidFraction[cellIndex] = 0.0;
            columns->waterMassKilograms[cellIndex] =
                oceanCell ? (1'800.0 * area * simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter)
                          : 0.0;
            const bool seaIceCell = oceanCell && surfaceTemperature < 270.0;
            columns->surfaceIceFraction[cellIndex] = seaIceCell ? 0.75 : 0.0;
            columns->surfaceIceMassKilograms[cellIndex] =
                seaIceCell ? (2.0 * area * simulation::columnHydrosphere::seaIceDensityKilogramsPerCubicMeter) : 0.0;
            columns->soilRegolithMassKilograms[cellIndex] =
                oceanCell ? 0.0 : (0.65 * area * simulation::planetColumns::soilRegolithDensityKilogramsPerCubicMeter);
            columns->vegetationCarbonMassKilograms[cellIndex] =
                (!oceanCell && surfaceTemperature > 274.0) ? (6.5 * area) : 0.0;
            columns->impactCraters.cellImpactFluencePerSquareKilometer[cellIndex] = 0.5f;
        }

        auto sampleCopy = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*baseSnapshot.sample);
        sampleCopy->columns = columns;
        planetRun::Snapshot snapshot = baseSnapshot;
        snapshot.sample = sampleCopy;

        // Warm up caches/allocators once on a throwaway build, then time uncached fast vs full relief builds.
        static_cast<void>(surfaceExplorer::buildAuthoritativeCrustalReliefData(snapshot, &workQueue, false, false));

        const auto fastStart = std::chrono::steady_clock::now();
        std::shared_ptr<const surfaceExplorer::AuthoritativeCrustalReliefData> fastRelief =
            surfaceExplorer::acquireAuthoritativeCrustalReliefData(snapshot, &workQueue, false, false);
        const double fastMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - fastStart).count();

        if (!fastRelief || fastRelief->relief.processFields.valid || fastRelief->hasImpactSpatialIndex ||
            fastRelief->relief.impactSpatialIndex != nullptr || !fastRelief->relief.hasAuthoritativeSurfaceWater ||
            !fastRelief->relief.hasAuthoritativeSeaIce || fastRelief->relief.cellElevationsMeters.size() != cellCount ||
            fastRelief->relief.cellMatteAlbedoRgb.size() != cellCount ||
            fastRelief->relief.hydrosphere.cellWaterDepthMeters.size() != cellCount ||
            fastRelief->relief.hydrosphere.cellSeaIceThicknessMeters.size() != cellCount) {
            std::fprintf(stderr,
                         "[FAIL] CausalAttributionAndReliefSharingTests: L%u fast live relief contract failed\n",
                         subdivisionLevel);
            return false;
        }
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const glm::vec3 albedo = fastRelief->relief.cellMatteAlbedoRgb[cellIndex];
            if (!std::isfinite(fastRelief->relief.cellElevationsMeters[cellIndex]) ||
                !std::isfinite(fastRelief->relief.hydrosphere.cellWaterDepthMeters[cellIndex]) ||
                !std::isfinite(fastRelief->relief.hydrosphere.cellSeaIceThicknessMeters[cellIndex]) ||
                !std::isfinite(albedo.r) || !std::isfinite(albedo.g) || !std::isfinite(albedo.b) || albedo.r < 0.0f ||
                albedo.r > 1.0f || albedo.g < 0.0f || albedo.g > 1.0f || albedo.b < 0.0f || albedo.b > 1.0f) {
                std::fprintf(stderr,
                             "[FAIL] CausalAttributionAndReliefSharingTests: L%u non-finite fast relief cell %u\n",
                             subdivisionLevel, cellIndex);
                return false;
            }
        }

        // Verify strict cache safety: the pinned fast live entry MUST NEVER satisfy a full-relief request.
        const auto fullStart = std::chrono::steady_clock::now();
        std::shared_ptr<const surfaceExplorer::AuthoritativeCrustalReliefData> fullRelief =
            surfaceExplorer::acquireAuthoritativeCrustalReliefData(snapshot, &workQueue, true, true);
        const double fullMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - fullStart).count();

        if (!fullRelief || fullRelief.get() == fastRelief.get() || !fullRelief->relief.processFields.valid ||
            !fullRelief->hasImpactSpatialIndex || fullRelief->relief.impactSpatialIndex == nullptr) {
            std::fprintf(stderr,
                         "[FAIL] CausalAttributionAndReliefSharingTests: L%u fast relief poisoned full relief cache\n",
                         subdivisionLevel);
            return false;
        }

        // A subsequent fast request on the same snapshot safely reuses the stronger full entry zero-copy.
        const auto reusedAfterFull =
            surfaceExplorer::acquireAuthoritativeCrustalReliefData(snapshot, &workQueue, false, false);
        if (reusedAfterFull.get() != fullRelief.get()) {
            std::fprintf(stderr,
                         "[FAIL] CausalAttributionAndReliefSharingTests: L%u full relief was not reused zero-copy\n",
                         subdivisionLevel);
            return false;
        }

        const double speedupRatio = fullMilliseconds / std::max(fastMilliseconds, 1.0e-3);
        std::printf("[fast-relief-bench] L%u (%u cells) full=%.2f ms fast=%.2f ms speedup=%.1fx\n", subdivisionLevel,
                    cellCount, fullMilliseconds, fastMilliseconds, speedupRatio);
        if (!(speedupRatio > 10.0)) {
            std::fprintf(stderr,
                         "[FAIL] CausalAttributionAndReliefSharingTests: L%u fast speedup %.1fx <= 10x "
                         "(full=%.2f ms fast=%.2f ms)\n",
                         subdivisionLevel, speedupRatio, fullMilliseconds, fastMilliseconds);
            return false;
        }

        std::weak_ptr<const surfaceExplorer::AuthoritativeCrustalReliefData> weakFast = fastRelief;
        std::weak_ptr<const surfaceExplorer::AuthoritativeCrustalReliefData> weakFull = fullRelief;
        fastRelief.reset();
        fullRelief.reset();
        if (!weakFast.expired() || weakFull.expired() == (reusedAfterFull != nullptr)) {
            std::fprintf(stderr, "[FAIL] CausalAttributionAndReliefSharingTests: L%u weak ownership mismatch\n",
                         subdivisionLevel);
            return false;
        }

        if (subdivisionLevel == 4U) {
            // Verify zero-PDE fast live snowpack is moisture-gated: dry cold interiors stay bare rock/regolith while
            // moist cold cells and glaciated cells show snowpack, and zero-vapor worlds never paint false snow.
            const auto computeLuminance = [](const glm::vec3& albedoRgb) noexcept {
                return 0.2126 * albedoRgb.r + 0.7152 * albedoRgb.g + 0.0722 * albedoRgb.b;
            };
            auto moistureColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*columns);
            moistureColumns->revision += 10U;
            moistureColumns->atmosphere.waterVaporPartialPressurePascals = 230.0;
            moistureColumns->moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.assign(cellCount, 0.0F);
            std::uint32_t coldDryCell = cellCount;
            std::uint32_t coldMoistCell = cellCount;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const bool isLand = moistureColumns->waterMassKilograms[cellIndex] == 0.0;
                if (isLand && moistureColumns->surfaceTemperatureKelvin[cellIndex] < 258.0) {
                    moistureColumns->soilRegolithMassKilograms[cellIndex] = 0.0;
                    moistureColumns->vegetationCarbonMassKilograms[cellIndex] = 0.0;
                    if (coldDryCell == cellCount) {
                        coldDryCell = cellIndex;
                        moistureColumns->moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter[cellIndex] = 0.0F;
                    } else if (coldMoistCell == cellCount) {
                        coldMoistCell = cellIndex;
                        moistureColumns->moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter[cellIndex] = 25.0F;
                    } else {
                        moistureColumns->moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter[cellIndex] = 10.0F;
                    }
                } else {
                    moistureColumns->moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter[cellIndex] = 20.0F;
                }
            }
            auto moistureSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*sampleCopy);
            moistureSample->columns = moistureColumns;
            planetRun::Snapshot moistureSnapshot = snapshot;
            moistureSnapshot.sample = moistureSample;
            const auto warmStartRelief =
                surfaceExplorer::buildAuthoritativeCrustalReliefData(moistureSnapshot, &workQueue, false, false);
            if (coldDryCell >= cellCount || coldMoistCell >= cellCount) {
                std::fprintf(stderr, "[FAIL] CausalAttributionAndReliefSharingTests: missing cold land probe cells\n");
                return false;
            }
            const double dryInteriorLuminance =
                computeLuminance(warmStartRelief.relief.cellMatteAlbedoRgb[coldDryCell]);
            const double moistCoastLuminance =
                computeLuminance(warmStartRelief.relief.cellMatteAlbedoRgb[coldMoistCell]);
            if (!(dryInteriorLuminance < 0.35 && moistCoastLuminance > 0.65 &&
                  dryInteriorLuminance + 0.30 < moistCoastLuminance)) {
                std::fprintf(stderr,
                             "[FAIL] CausalAttributionAndReliefSharingTests: fast live snowpack ignored moisture "
                             "warm-start (dry=%.3f moist=%.3f)\n",
                             dryInteriorLuminance, moistCoastLuminance);
                return false;
            }

            // Step-0 fallback (zero warm-start, zero atmospheric water vapor): dry cold cell stays bare rock even when
            // frozen ocean water exists, while glaciated cold cell still retains snowpack.
            auto dryStepZeroColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*moistureColumns);
            dryStepZeroColumns->revision += 1U;
            dryStepZeroColumns->atmosphere.atmosphericWaterVaporMassKilograms = 0.0;
            dryStepZeroColumns->atmosphere.waterVaporPartialPressurePascals = 0.0;
            dryStepZeroColumns->moisturePrecipitableWaterWarmStartKilogramsPerSquareMeter.assign(cellCount, 0.0F);
            dryStepZeroColumns->glacialErosionDepthMeters.assign(cellCount, 0.0);
            dryStepZeroColumns->glacialErosionDepthMeters[coldMoistCell] = 120.0;
            auto dryStepZeroSample = std::make_shared<std::remove_cvref_t<decltype(*baseSnapshot.sample)>>(*sampleCopy);
            dryStepZeroSample->columns = dryStepZeroColumns;
            planetRun::Snapshot dryStepZeroSnapshot = snapshot;
            dryStepZeroSnapshot.sample = dryStepZeroSample;
            const auto stepZeroRelief =
                surfaceExplorer::buildAuthoritativeCrustalReliefData(dryStepZeroSnapshot, &workQueue, false, false);
            const double dryZeroVaporLuminance =
                computeLuminance(stepZeroRelief.relief.cellMatteAlbedoRgb[coldDryCell]);
            const double glaciatedLuminance = computeLuminance(stepZeroRelief.relief.cellMatteAlbedoRgb[coldMoistCell]);
            if (!(dryZeroVaporLuminance < 0.35 && glaciatedLuminance > 0.65)) {
                std::fprintf(stderr,
                             "[FAIL] CausalAttributionAndReliefSharingTests: step-0 snowpack vapor/glacial gate "
                             "failed (dry=%.3f glaciated=%.3f)\n",
                             dryZeroVaporLuminance, glaciatedLuminance);
                return false;
            }

            // Verify selectAtCenter consistency in both fast (macro) and full-relief modes plus active-phase helper.
            const auto baseSelection = planetView::selectAtPosition(
                snapshot,
                core::scaleVector(grid.cellDirections[coldDryCell], snapshot.reference.meanSurfaceRadiusMeters), false);
            const auto fastCenter =
                baseSelection ? planetView::selectAtCenter(snapshot, *baseSelection, false)
                              : std::expected<planetView::Selection, std::string>{std::unexpected("missing selection")};
            const auto fullCenter =
                baseSelection ? planetView::selectAtCenter(snapshot, *baseSelection, true)
                              : std::expected<planetView::Selection, std::string>{std::unexpected("missing selection")};
            if (!fastCenter || !fullCenter || !fastCenter->followsSurfaceDepth || !fullCenter->followsSurfaceDepth ||
                core::computeVectorLength(fastCenter->positionMeters) > 1.0e-9 ||
                core::computeVectorLength(fullCenter->positionMeters) > 1.0e-9 || !(fastCenter->depthMeters > 1.0e6) ||
                !(fullCenter->depthMeters > 1.0e6) || !planetRun::isActivePlanetRunPhase(planetRun::Phase::running) ||
                !planetRun::isActivePlanetRunPhase(planetRun::Phase::pauseRequested) ||
                planetRun::isActivePlanetRunPhase(planetRun::Phase::paused)) {
                std::fprintf(
                    stderr, "[FAIL] CausalAttributionAndReliefSharingTests: selectAtCenter or phase contract failed\n");
                return false;
            }
        }
    }
    return true;
}

} // namespace

bool checkCausalAttributionAndReliefSharing() {
    if (!checkSandstoneBridgeFarthestEviction() || !checkPolarVelocityTransportAndEvaporiteGating() ||
        !checkFastOrbitalLivePlaybackReliefAndCacheSafety()) {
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
    columns->atmosphere.atmosphericOxygenMassKilograms = 1.15e18;
    columns->atmosphere.atmosphericCarbonDioxideMassKilograms = 2.0e15;
    columns->atmosphere.atmosphericWaterVaporMassKilograms = 1.2e16;
    columns->atmosphere.oxygenPartialPressurePascals = 21'223.0;
    columns->atmosphere.ozoneColumnDobsonUnits = 300.0;
    columns->atmosphere.buriedOrganicCarbonMassKilograms = 1.2e19;
    columns->atmosphere.crustalOxidizedOxygenMassKilograms = 3.0e19;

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
            ((isLand ? 50.0 : 25.0) * area * simulation::planetColumns::carbonateRockDensityKilogramsPerCubicMeter) /
            simulation::planetColumns::stoichiometricCarbonateMassPerCarbonDioxideMass;
        columns->biogenicCarbonateCarbonDioxideMassKilograms[cellIndex] =
            ((isLand ? 20.0 : 12.0) * area * simulation::planetColumns::carbonateRockDensityKilogramsPerCubicMeter) /
            simulation::planetColumns::stoichiometricCarbonateMassPerCarbonDioxideMass;
        columns->evaporiteThicknessMeters[cellIndex] = isLand ? 3.5 : 0.0;
        columns->sedimentLithificationFraction[cellIndex] = isLand ? 0.85 : 0.0;
        columns->maficVolcanicEdificeThicknessMeters[cellIndex] = isLand ? 1'200.0 : 0.0;
        columns->felsicVolcanicEdificeThicknessMeters[cellIndex] = isLand ? 650.0 : 0.0;
        columns->glacialErosionDepthMeters[cellIndex] = isLand ? 420.0 : 0.0;
        columns->soilRegolithMassKilograms[cellIndex] =
            isLand ? (0.85 * area * simulation::planetColumns::soilRegolithDensityKilogramsPerCubicMeter) : 0.0;
        columns->vegetationCarbonMassKilograms[cellIndex] = isLand ? (8.5 * area) : 0.0;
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

    // 1. Verify zero-copy shared ownership between AuthoritativeCrustalReliefData, PlanetarySurfaceRelief, and catalog,
    //    cache key sensitivity to elapsedSeconds / meanSurfaceRadiusMeters, and immediate weak release on drop.
    std::weak_ptr<const surfaceExplorer::AuthoritativeCrustalReliefData> weakExtracted;
    {
        const auto extracted = surfaceExplorer::acquireAuthoritativeCrustalReliefData(snapshot);
        weakExtracted = extracted;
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
            std::fprintf(stderr,
                         "[FAIL] CausalAttributionAndReliefSharingTests: zero-copy pointer sharing check failed\n");
            return false;
        }

        planetRun::Snapshot radiusShiftedSnapshot = snapshot;
        radiusShiftedSnapshot.reference.meanSurfaceRadiusMeters = columns->parameters.referenceRadiusMeters + 500.0;
        const auto radiusShiftedExtracted =
            surfaceExplorer::acquireAuthoritativeCrustalReliefData(radiusShiftedSnapshot);
        auto timeShiftedSample = std::make_shared<std::remove_cvref_t<decltype(*snapshot.sample)>>(*snapshot.sample);
        timeShiftedSample->time.elapsedSeconds = simulation::time::ExactSeconds{1'000'000LL};
        planetRun::Snapshot timeShiftedSnapshot = snapshot;
        timeShiftedSnapshot.sample = timeShiftedSample;
        const auto timeShiftedExtracted = surfaceExplorer::acquireAuthoritativeCrustalReliefData(timeShiftedSnapshot);
        if (!radiusShiftedExtracted || radiusShiftedExtracted.get() == extracted.get() || !timeShiftedExtracted ||
            timeShiftedExtracted.get() == extracted.get()) {
            std::fprintf(stderr,
                         "[FAIL] CausalAttributionAndReliefSharingTests: relief cache ignored radius or time key\n");
            return false;
        }

        // Verify crater-free relief built without spatial index is reused zero-copy when spatial index is requested.
        std::weak_ptr<const surfaceExplorer::AuthoritativeCrustalReliefData> weakCraterFree;
        {
            auto craterFreeColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*columns);
            craterFreeColumns->revision += 1U;
            craterFreeColumns->impactCraters.macroCraters.clear();
            std::fill(craterFreeColumns->impactCraters.cellImpactFluencePerSquareKilometer.begin(),
                      craterFreeColumns->impactCraters.cellImpactFluencePerSquareKilometer.end(), 0.0F);
            auto craterFreeSample = std::make_shared<std::remove_cvref_t<decltype(*snapshot.sample)>>(*snapshot.sample);
            craterFreeSample->columns = craterFreeColumns;
            planetRun::Snapshot craterFreeSnapshot = snapshot;
            craterFreeSnapshot.sample = craterFreeSample;
            const auto unindexed =
                surfaceExplorer::acquireAuthoritativeCrustalReliefData(craterFreeSnapshot, nullptr, false);
            weakCraterFree = unindexed;
            const auto indexed =
                surfaceExplorer::acquireAuthoritativeCrustalReliefData(craterFreeSnapshot, nullptr, true);
            if (!unindexed || indexed.get() != unindexed.get()) {
                std::fprintf(stderr,
                             "[FAIL] CausalAttributionAndReliefSharingTests: crater-free relief was not reused\n");
                return false;
            }
        }
        if (!weakCraterFree.expired()) {
            std::fprintf(stderr,
                         "[FAIL] CausalAttributionAndReliefSharingTests: crater-free weak entry stayed alive\n");
            return false;
        }

        // Verify band-only mesoscale fluence does NOT allow an unindexed relief build to satisfy an indexed request.
        {
            auto bandOnlyColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(*columns);
            bandOnlyColumns->revision += 2U;
            bandOnlyColumns->impactCraters.macroCraters.clear();
            std::fill(bandOnlyColumns->impactCraters.cellImpactFluencePerSquareKilometer.begin(),
                      bandOnlyColumns->impactCraters.cellImpactFluencePerSquareKilometer.end(), 0.0F);
            std::fill(bandOnlyColumns->impactCraters.cellMesoscaleBandReferenceFluencePerSquareKilometer.begin(),
                      bandOnlyColumns->impactCraters.cellMesoscaleBandReferenceFluencePerSquareKilometer.end(), 0.0F);
            bandOnlyColumns->impactCraters.cellMesoscaleBandFluencePerSquareKilometer.assign(
                bandOnlyColumns->columnCount(), std::array<float, 5U>{0.0F, 0.0F, 0.0F, 0.0F, 0.0F});
            bandOnlyColumns->impactCraters.cellMesoscaleBandFluencePerSquareKilometer[landCell][2U] = 0.05F;
            auto bandOnlySample = std::make_shared<std::remove_cvref_t<decltype(*snapshot.sample)>>(*snapshot.sample);
            bandOnlySample->columns = bandOnlyColumns;
            planetRun::Snapshot bandOnlySnapshot = snapshot;
            bandOnlySnapshot.sample = bandOnlySample;
            const auto unindexedBand =
                surfaceExplorer::acquireAuthoritativeCrustalReliefData(bandOnlySnapshot, nullptr, false);
            const auto indexedBand =
                surfaceExplorer::acquireAuthoritativeCrustalReliefData(bandOnlySnapshot, nullptr, true);
            if (!unindexedBand || !indexedBand || indexedBand.get() == unindexedBand.get() ||
                !indexedBand->relief.impactSpatialIndex ||
                !indexedBand->relief.impactSpatialIndex->hasAnyActiveCraters) {
                std::fprintf(
                    stderr,
                    "[FAIL] CausalAttributionAndReliefSharingTests: band-only fluence poisoned indexed cache\n");
                return false;
            }
        }

        // 2. Verify first-class causal point attribution on land, ocean, dry coastal boundary, core, and vacuum.
        const double referenceRadius = columns->parameters.referenceRadiusMeters;
        const core::Vector3Double landSurfacePoint = core::scaleVector(
            grid.cellDirections[landCell], referenceRadius + columns->elevationMeters[landCell] - 5.0);
        const core::Vector3Double oceanSurfacePoint = core::scaleVector(
            grid.cellDirections[oceanCell], referenceRadius + columns->elevationMeters[oceanCell] - 5.0);
        const auto landReading = planetView::inspectPosition(snapshot, landSurfacePoint);
        const auto oceanReading = planetView::inspectPosition(snapshot, oceanSurfacePoint);
        const auto coreReading = planetView::inspectPosition(snapshot, core::Vector3Double{0.0, 0.0, 0.0});
        const auto vacuumReading = planetView::inspectPosition(
            snapshot, core::scaleVector(grid.cellDirections[landCell], referenceRadius + 2.0e6));

        if (!landReading.occupied || !landReading.surfaceAttribution || !oceanReading.occupied ||
            !oceanReading.surfaceAttribution || coreReading.surfaceAttribution.has_value() || vacuumReading.occupied ||
            vacuumReading.surfaceAttribution.has_value()) {
            std::fprintf(stderr,
                         "[FAIL] CausalAttributionAndReliefSharingTests: attribution presence contract failed\n");
            return false;
        }
        const auto& land = *landReading.surfaceAttribution;
        const auto& ocean = *oceanReading.surfaceAttribution;
        const double summedStageDelta = land.tectonicReliefDeltaMeters + land.fluvialReliefDeltaMeters +
                                        land.glacialVolcanicReliefDeltaMeters + land.coastalAeolianReliefDeltaMeters;
        const bool landValuesMatch =
            allCausalFieldsFinite(land) && allCausalFieldsFinite(ocean) &&
            std::abs(land.macroElevationMeters - 850.0) < 1.0e-3 &&
            std::abs(land.flexuralDeflectionMeters - 140.0) < 1.0e-3 &&
            std::abs(land.multiscaleReliefDeltaMeters - summedStageDelta) < 1.0e-6 &&
            std::abs(land.coarseSiliciclasticThicknessMeters - 180.0) < 1.0e-2 &&
            std::abs(land.fineSiliciclasticThicknessMeters - 90.0) < 1.0e-2 &&
            std::abs(land.carbonateThicknessMeters - 50.0) < 1.0e-2 &&
            std::abs(land.biogenicCarbonateThicknessMeters - 20.0) < 1.0e-2 &&
            std::abs(ocean.biogenicCarbonateThicknessMeters - 12.0) < 1.0e-2 &&
            std::abs(land.evaporiteThicknessMeters - 3.5) < 1.0e-3 &&
            std::abs(land.sedimentLithificationFraction - 0.85) < 1.0e-3 &&
            std::abs(land.maficVolcanicEdificeThicknessMeters - 1'200.0) < 1.0e-2 &&
            std::abs(land.felsicVolcanicEdificeThicknessMeters - 650.0) < 1.0e-2 &&
            std::abs(land.glacialErosionDepthMeters - 420.0) < 1.0e-2 &&
            std::abs(land.plateSpeedMetersPerSecond - 5.0e-9) < 1.0e-12 &&
            std::abs(land.impactFluencePerSquareKilometer - 1.25) < 1.0e-3 &&
            std::abs(land.impactBurialDepthMeters - 12.0) < 1.0e-3 &&
            std::abs(land.oxygenPartialPressurePascals - 21'223.0) < 1.0e-3 &&
            std::abs(land.ozoneColumnDobsonUnits - 300.0) < 1.0e-3 &&
            std::abs(land.buriedOrganicCarbonMassKilograms - 1.2e19) < 1.0e12 &&
            std::abs(land.crustalOxidizedOxygenMassKilograms - 3.0e19) < 1.0e12 &&
            std::abs(land.soilThicknessMeters - 0.85) < 1.0e-2 &&
            std::abs(land.vegetationBiomassKilogramsPerSquareMeter - 8.5) < 1.0e-2 && land.leafAreaIndex > 6.0 &&
            land.canopyCoverFraction > 0.90 && ocean.soilThicknessMeters == 0.0 &&
            ocean.vegetationBiomassKilogramsPerSquareMeter == 0.0 && ocean.leafAreaIndex == 0.0 &&
            ocean.canopyCoverFraction == 0.0 && land.waterDepthMeters == 0.0 && ocean.waterDepthMeters > 2'100.0 &&
            std::abs(ocean.surfaceIceFraction - 0.60) < 1.0e-3 && land.matteAlbedoRed >= 0.0 &&
            land.matteAlbedoRed <= 1.0 && land.surfaceRoughness >= 0.0 && land.surfaceRoughness <= 1.0;
        if (!landValuesMatch) {
            std::fprintf(stderr,
                         "[FAIL] CausalAttributionAndReliefSharingTests: land/ocean causal value mismatch "
                         "(macro=%.2f flex=%.2f coarse=%.2f waterOcean=%.1f iceOcean=%.2f)\n",
                         land.macroElevationMeters, land.flexuralDeflectionMeters,
                         land.coarseSiliciclasticThicknessMeters, ocean.waterDepthMeters, ocean.surfaceIceFraction);
            return false;
        }

        // 3. Verify dry coastal point on a mixed land/ocean triangle reports strictly zero wave/ocean circulation
        // fields
        //    and submerged coastal point on the same triangle is not diluted by the dry land vertex.
        bool verifiedDryCoastalGating = false;
        const auto& waveHeights = extracted->relief.hydrosphere.cellOceanSignificantWaveHeightMeters;
        for (const auto& triangle : grid.triangles) {
            std::uint32_t dryCornerCell = 0U;
            std::uint32_t dryCount = 0U;
            std::array<std::uint32_t, 2U> oceanCorners{};
            std::size_t oceanCount = 0U;
            for (const std::uint32_t cornerCell : triangle.vertexIndices) {
                if (columns->waterMassKilograms[cornerCell] == 0.0) {
                    dryCornerCell = cornerCell;
                    ++dryCount;
                } else if (oceanCount < oceanCorners.size()) {
                    oceanCorners[oceanCount++] = cornerCell;
                }
            }
            if (dryCount != 1U || oceanCount != 2U) {
                continue;
            }
            const double firstWaveMeters =
                oceanCorners[0U] < waveHeights.size() ? static_cast<double>(waveHeights[oceanCorners[0U]]) : 0.0;
            const double secondWaveMeters =
                oceanCorners[1U] < waveHeights.size() ? static_cast<double>(waveHeights[oceanCorners[1U]]) : 0.0;
            if (!(firstWaveMeters > 0.01 && secondWaveMeters > 0.01)) {
                continue;
            }
            const core::Vector3Double dryCoastalDirection = core::normalizeVector(
                core::addVectors(core::scaleVector(grid.cellDirections[dryCornerCell], 0.85),
                                 core::addVectors(core::scaleVector(grid.cellDirections[oceanCorners[0U]], 0.075),
                                                  core::scaleVector(grid.cellDirections[oceanCorners[1U]], 0.075))));
            const auto dryCoastal = planetView::buildSurfaceCausalAttribution(snapshot, dryCoastalDirection);
            if (!dryCoastal || dryCoastal->waterDepthMeters != 0.0 || dryCoastal->significantWaveHeightMeters != 0.0 ||
                dryCoastal->oceanVelocityEastMetersPerSecond != 0.0 ||
                dryCoastal->oceanVelocityNorthMetersPerSecond != 0.0 ||
                dryCoastal->ekmanUpwellingVelocityMetersPerSecond != 0.0 ||
                dryCoastal->oceanHeatConvergenceWattsPerSquareMeter != 0.0) {
                std::fprintf(stderr,
                             "[FAIL] CausalAttributionAndReliefSharingTests: dry coastal ocean leakage "
                             "(depth=%.2f wave=%.3f east=%.4f north=%.4f ekman=%.3e heat=%.2f)\n",
                             dryCoastal ? dryCoastal->waterDepthMeters : -1.0,
                             dryCoastal ? dryCoastal->significantWaveHeightMeters : -1.0,
                             dryCoastal ? dryCoastal->oceanVelocityEastMetersPerSecond : -1.0,
                             dryCoastal ? dryCoastal->oceanVelocityNorthMetersPerSecond : -1.0,
                             dryCoastal ? dryCoastal->ekmanUpwellingVelocityMetersPerSecond : -1.0,
                             dryCoastal ? dryCoastal->oceanHeatConvergenceWattsPerSquareMeter : -1.0);
                return false;
            }
            const core::Vector3Double wetCoastalDirection = core::normalizeVector(
                core::addVectors(core::scaleVector(grid.cellDirections[dryCornerCell], 0.40),
                                 core::addVectors(core::scaleVector(grid.cellDirections[oceanCorners[0U]], 0.30),
                                                  core::scaleVector(grid.cellDirections[oceanCorners[1U]], 0.30))));
            const auto wetCoastal = planetView::buildSurfaceCausalAttribution(snapshot, wetCoastalDirection);
            const double minimumOceanWave = std::min(firstWaveMeters, secondWaveMeters);
            if (!wetCoastal || !(wetCoastal->waterDepthMeters > 0.0) ||
                !(wetCoastal->significantWaveHeightMeters >= minimumOceanWave * 0.99) ||
                wetCoastal->soilThicknessMeters != 0.0 || wetCoastal->vegetationBiomassKilogramsPerSquareMeter != 0.0 ||
                wetCoastal->leafAreaIndex != 0.0 || wetCoastal->canopyCoverFraction != 0.0) {
                std::fprintf(stderr,
                             "[FAIL] CausalAttributionAndReliefSharingTests: submerged coastal attribution failed "
                             "(depth=%.2f wave=%.3f minCornerWave=%.3f soil=%.3f biomass=%.3f)\n",
                             wetCoastal ? wetCoastal->waterDepthMeters : -1.0,
                             wetCoastal ? wetCoastal->significantWaveHeightMeters : -1.0, minimumOceanWave,
                             wetCoastal ? wetCoastal->soilThicknessMeters : -1.0,
                             wetCoastal ? wetCoastal->vegetationBiomassKilogramsPerSquareMeter : -1.0);
                return false;
            }
            verifiedDryCoastalGating = true;
            break;
        }
        if (!verifiedDryCoastalGating) {
            std::fprintf(stderr, "[FAIL] CausalAttributionAndReliefSharingTests: no mixed coastal triangle found\n");
            return false;
        }

        if (!checkDiagnosticLayers(*columns, extracted->relief.processFields, landCell, oceanCell)) {
            return false;
        }
    }

    if (!weakExtracted.expired()) {
        std::fprintf(stderr,
                     "[FAIL] CausalAttributionAndReliefSharingTests: relief cache strongly pinned stale relief\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test
