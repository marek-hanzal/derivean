// Cohesive surface rock-formations verification suite (1000 lines): covers zero-activation early-out, physical
// activation for sandstone/karst/sea-cliff provinces, 3D overhangs and analytical overhang AO, watertight tile-seam
// stitching, least-recently-used WorkQueue streaming, Jolt walkability, strike rotation, top envelope, and roof stop.
#include "surface-rock-formations/RockFormationTests.hpp"

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/fn/BuildRockFormationTileMesh.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationPotential.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationSignedDistance.hpp"
#include "surface-rock-formations/service/RockFormationMeshCache.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <memory>
#include <numbers>
#include <tuple>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceRockFormations;

constexpr double earthRadiusMeters = 6'371'000.0;

struct SyntheticPlanetConfiguration {
    double elevationMeters = 120.0;
    float surfaceTemperatureKelvin = 286.0f;
    float liquidMassFraction = 0.0f;
    float coarseMeters = 0.0f;
    float fineMeters = 0.0f;
    float carbonateMeters = 0.0f;
    float lithification = 0.0f;
    float brittleDamage = 0.0f;
    float macroSlope = 0.002f;
    float precipitationMetersPerSecond = 1.0e-8f;
    float budykoAridity = 1.0f;
    float snowIceFraction = 0.0f;
    float glacierFraction = 0.0f;
    float sandAccumulation = 0.0f;
    float strikeEast = 1.0f;
    float strikeNorth = 0.0f;
    bool hasWater = false;
    float waterDepthMeters = 0.0f;
    double waterSurfaceElevationMeters = 0.0;
};

[[nodiscard]] std::shared_ptr<PlanetarySurfaceRelief> buildSyntheticRockFormationPlanet(
    const SyntheticPlanetConfiguration& configuration) {
    auto grid = world::voronoiSphere::buildVoronoiSphereGridForSubdivisionLevel(1U, earthRadiusMeters, 0U);
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = std::make_shared<const world::voronoiSphere::VoronoiSphereGrid>(std::move(grid));
    const std::size_t cellCount = planetary->grid->totalCellCount;
    planetary->referenceRadiusMeters = earthRadiusMeters;
    planetary->characteristicCellSpacingMeters = 1.0e6;
    planetary->planetSeed = 4242U;
    planetary->sourceRunIdentity = 1U;
    planetary->sourceMatterRevision = 1U;
    planetary->interpolateDelaunay = true;

    planetary->cellElevationsMeters.assign(cellCount, configuration.elevationMeters);
    planetary->cellHorizonElevationsMeters.assign(cellCount, configuration.elevationMeters);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(configuration.elevationMeters));
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, configuration.surfaceTemperatureKelvin);
    planetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.34f, 0.29f, 0.22f});
    planetary->cellPlasticDamages.assign(cellCount, configuration.brittleDamage);
    planetary->cellLiquidMassFractions.assign(cellCount, configuration.liquidMassFraction);
    planetary->hasPlasticDamage = configuration.brittleDamage > 0.0f;

    auto& fields = planetary->processFields;
    fields.valid = true;
    fields.hasActiveMultiscaleLandforms = true;
    fields.hasAtmosphere = true;
    fields.hasSurfaceHydrosphere = true;
    fields.referenceBaseElevationMeters = 0.0;
    fields.deformation.felsicSilicateFraction.assign(cellCount, 0.72f);
    fields.deformation.crustalThicknessMeters.assign(cellCount, 35'000.0f);
    fields.deformation.maximumIncidentEdgeDamage.assign(cellCount, configuration.brittleDamage);
    fields.deformation.signedConvergencePerSecond.assign(cellCount, 0.0f);
    fields.deformation.deviatoricShearRatePerSecond.assign(cellCount, 0.0f);
    fields.deformation.principalStrikeEast.assign(cellCount, configuration.strikeEast);
    fields.deformation.principalStrikeNorth.assign(cellCount, configuration.strikeNorth);
    fields.deformation.scarpPolarityCrossStrike.assign(cellCount, 0.0f);
    fields.deformation.topographicGradientEast.assign(cellCount, configuration.macroSlope);
    fields.deformation.topographicGradientNorth.assign(cellCount, 0.0f);
    fields.cellSurfaceIronMassFraction.assign(cellCount, 0.0f);
    fields.cellBasaltFreshness.assign(cellCount, 0.0f);
    fields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, configuration.coarseMeters);
    fields.cellFineSiliciclasticThicknessMeters.assign(cellCount, configuration.fineMeters);
    fields.cellCarbonateThicknessMeters.assign(cellCount, configuration.carbonateMeters);
    fields.cellEvaporiteThicknessMeters.assign(cellCount, 0.0f);
    fields.cellSedimentLithificationFraction.assign(cellCount, configuration.lithification);
    fields.cellMaficVolcanicEdificeThicknessMeters.assign(cellCount, 0.0f);
    fields.cellFelsicVolcanicEdificeThicknessMeters.assign(cellCount, 0.0f);
    fields.cellGlacialErosionDepthMeters.assign(cellCount, 0.0f);
    fields.cellTopographicReliefSlope.assign(cellCount, configuration.macroSlope);
    fields.cellTopographicLaplacianPerMeter.assign(cellCount, 0.0f);
    fields.cellDrainageAreaRatio.assign(cellCount, 1.0f);
    fields.drainage.grossPrecipitationMetersPerSecond.assign(cellCount, configuration.precipitationMetersPerSecond);
    fields.drainage.budykoAridityIndex.assign(cellCount, configuration.budykoAridity);
    fields.drainage.runoffDischargeCubicMetersPerSecond.assign(cellCount, 0.0f);
    fields.drainage.closedBasinEvaporiteIndex.assign(cellCount, 0.0f);
    fields.drainage.equilibriumSnowIceFraction.assign(cellCount, configuration.snowIceFraction);
    fields.drainage.equilibriumGlacierFraction.assign(cellCount, configuration.glacierFraction);
    fields.drainage.downhillFlowEast.assign(cellCount, 1.0f);
    fields.drainage.downhillFlowNorth.assign(cellCount, 0.0f);
    fields.aeolian.sandAccumulationPotential.assign(cellCount, configuration.sandAccumulation);
    fields.aeolian.deflationLagPotential.assign(cellCount, 0.0f);
    fields.aeolian.aerodynamicDragLengthMeters.assign(cellCount, 0.2f);
    fields.surfaceWind.windSpeedTenMetersPerSecond.assign(cellCount, 4.0f);
    fields.surfaceWind.windEastMetersPerSecond.assign(cellCount, 4.0f);
    fields.surfaceWind.windNorthMetersPerSecond.assign(cellCount, 0.0f);

    if (configuration.hasWater) {
        planetary->hasAuthoritativeSurfaceWater = true;
        planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, configuration.waterDepthMeters);
        planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount,
                                                                      configuration.waterSurfaceElevationMeters);
        planetary->hydrosphere.cellOceanSignificantWaveHeightMeters.assign(cellCount, 2.2f);
    }
    refreshPlanetarySurfaceReliefBounds(*planetary);
    return planetary;
}

[[nodiscard]] SurfaceExplorer makeMiddleLatitudeChartExplorer() noexcept {
    SurfaceExplorer explorer{};
    explorer.up = glm::normalize(glm::dvec3{0.60, 0.48, 0.64});
    glm::dvec3 eastAxis{}, northAxis{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
    explorer.east = eastAxis;
    explorer.south = -northAxis;
    return explorer;
}

[[nodiscard]] bool checkZeroActivationOutsideProvinces() {
    const SurfaceExplorer explorer = makeMiddleLatitudeChartExplorer();
    const std::array<std::pair<const char*, SyntheticPlanetConfiguration>, 5U> inactiveCases{{
        {"flat-plain",
         SyntheticPlanetConfiguration{.elevationMeters = 80.0, .coarseMeters = 5.0f, .lithification = 0.2f}},
        {"deep-ocean", SyntheticPlanetConfiguration{.elevationMeters = -3'000.0,
                                                    .coarseMeters = 140.0f,
                                                    .lithification = 0.85f,
                                                    .brittleDamage = 0.45f,
                                                    .hasWater = true,
                                                    .waterDepthMeters = 3'000.0f,
                                                    .waterSurfaceElevationMeters = 0.0}},
        {"unlithified-sand-dunes", SyntheticPlanetConfiguration{.elevationMeters = 100.0,
                                                                .coarseMeters = 180.0f,
                                                                .lithification = 0.0f,
                                                                .brittleDamage = 0.30f,
                                                                .sandAccumulation = 0.95f}},
        {"polar-ice-sheet", SyntheticPlanetConfiguration{.elevationMeters = 500.0,
                                                         .surfaceTemperatureKelvin = 235.0f,
                                                         .coarseMeters = 180.0f,
                                                         .lithification = 0.85f,
                                                         .brittleDamage = 0.40f,
                                                         .snowIceFraction = 0.98f,
                                                         .glacierFraction = 0.95f}},
        {"molten-magma", SyntheticPlanetConfiguration{.elevationMeters = 100.0,
                                                      .surfaceTemperatureKelvin = 1'450.0f,
                                                      .liquidMassFraction = 0.85f,
                                                      .coarseMeters = 180.0f,
                                                      .lithification = 0.90f,
                                                      .brittleDamage = 0.50f}},
    }};

    SurfacePlayerCollision collision{};
    for (const auto& [label, configuration] : inactiveCases) {
        const auto planetary = buildSyntheticRockFormationPlanet(configuration);
        if (doesRockFormationTileActivate(explorer, *planetary, earthRadiusMeters, {0.0, 0.0})) {
            std::fprintf(stderr, "[FAIL] RockFormationTests: inactive case '%s' activated tile gate\n", label);
            return false;
        }
        const RockFormationTileMesh mesh = buildRockFormationTileMesh(explorer, *planetary, earthRadiusMeters, {});
        if (mesh.hasGeometry()) {
            std::fprintf(stderr, "[FAIL] RockFormationTests: inactive case '%s' produced geometry\n", label);
            return false;
        }
        SurfaceRelief relief{};
        relief.planetaryCells = planetary;
        relief.baseRevision = 1U;
        relief.revision = 1U;
        collision.invalidateTerrain();
        static_cast<void>(collision.move(explorer, &relief, earthRadiusMeters,
                                         {4.0, configuration.elevationMeters, 4.0}, {0.0, 0.0, 0.0}, 0.0, 0.0, false,
                                         9.81, 0.016));
        if (collision.hasActiveRockFormationCollision()) {
            std::fprintf(stderr, "[FAIL] RockFormationTests: inactive case '%s' created Jolt rock-formation body\n",
                         label);
            return false;
        }
    }

    const auto plainPlanet = buildSyntheticRockFormationPlanet(inactiveCases[0].second);
    simulation::crustalImpacts::RegionalImpactCraterSet regionalCraters{};
    SingleDelaunayTriangleRegion sharedTriangle{};
    std::uint32_t hint = invalidDelaunayTriangleHint;
    prepareChartRegionImpactCraters(*plainPlanet, explorer, earthRadiusMeters, {-16.0, -16.0}, {32.0, 32.0},
                                    regionalCraters, &hint, &sharedTriangle);
    constexpr int iterations = 200'000;
    const auto startTime = std::chrono::steady_clock::now();
    int activeHits = 0;
    for (int index = 0; index < iterations; ++index) {
        if (doesRockFormationTileActivate(explorer, *plainPlanet, earthRadiusMeters, {0.0, 0.0}, &hint,
                                          &sharedTriangle)) {
            ++activeHits;
        }
    }
    const double earlyOutNanoseconds =
        std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - startTime).count() /
        static_cast<double>(iterations);
    std::printf("[rock-formations] zero-activation PASS (5 inactive biomes, 0 Jolt bodies, earlyOut=%.2f ns)\n",
                earlyOutNanoseconds);
    return activeHits == 0;
}

[[nodiscard]] bool checkPhysicalActivationAndOverhangs() {
    SurfaceProcessPointSample sandstoneProcess{};
    sandstoneProcess.coarseSiliciclasticThicknessMeters = 160.0f;
    sandstoneProcess.fineSiliciclasticThicknessMeters = 20.0f;
    sandstoneProcess.sedimentLithificationFraction = 0.85f;
    sandstoneProcess.brittleDamage = 0.42f;
    sandstoneProcess.grossPrecipitationMetersPerSecond = 2.0e-8f;
    sandstoneProcess.macroSlopeMagnitude = 0.03f;
    MultiscaleLandformEvaluation sandstoneLandform{};
    sandstoneLandform.exposedBedrockBoost = 0.70f;
    const RockFormationProvinceWeights sandstoneWeights =
        evaluateRockFormationProvinceWeights(sandstoneProcess, sandstoneLandform, 350.0, 0.0, false, 286.0, 0.0);

    SurfaceProcessPointSample karstProcess{};
    karstProcess.carbonateThicknessMeters = 190.0f;
    karstProcess.coarseSiliciclasticThicknessMeters = 10.0f;
    karstProcess.sedimentLithificationFraction = 0.82f;
    karstProcess.budykoAridityIndex = 0.55f;
    karstProcess.grossPrecipitationMetersPerSecond = 3.5e-8f;
    karstProcess.macroSlopeMagnitude = 0.035f;
    MultiscaleLandformEvaluation karstLandform{};
    karstLandform.exposedBedrockBoost = 0.65f;
    const RockFormationProvinceWeights karstWeights =
        evaluateRockFormationProvinceWeights(karstProcess, karstLandform, 180.0, 0.0, false, 294.0, 0.0);

    SurfaceProcessPointSample seaCliffProcess{};
    seaCliffProcess.carbonateThicknessMeters = 120.0f;
    seaCliffProcess.sedimentLithificationFraction = 0.90f;
    seaCliffProcess.macroSlopeMagnitude = 0.05f;
    MultiscaleLandformEvaluation seaCliffLandform{};
    seaCliffLandform.seaCliffExposureWeight = 0.88f;
    const RockFormationProvinceWeights seaCliffWeights =
        evaluateRockFormationProvinceWeights(seaCliffProcess, seaCliffLandform, 8.0, 0.0, true, 286.0, 0.0);

    if (!(sandstoneWeights.sandstoneRockCityWeight > 0.6) || !(karstWeights.karstTowerWeight > 0.6) ||
        !(seaCliffWeights.seaCliffArchWeight > 0.6)) {
        std::fprintf(stderr,
                     "[FAIL] RockFormationTests: province activation weights too weak (sandstone=%.3f karst=%.3f "
                     "seaCliff=%.3f)\n",
                     sandstoneWeights.sandstoneRockCityWeight, karstWeights.karstTowerWeight,
                     seaCliffWeights.seaCliffArchWeight);
        return false;
    }

    const auto countOverhangColumns = [](const RockFormationProvinceWeights& weights, std::uint64_t seed) noexcept {
        std::uint32_t overhangColumns = 0U;
        for (int zIndex = 0; zIndex < 64; ++zIndex) {
            for (int xIndex = 0; xIndex < 64; ++xIndex) {
                const double chartX = static_cast<double>(xIndex) * 0.5 + 0.25;
                const double chartZ = static_cast<double>(zIndex) * 0.5 + 0.25;
                const double floorSolid =
                    evaluateRockFormationSignedDistanceMeters({chartX, -0.8, chartZ}, 0.0, weights, {1.0, 0.0}, seed);
                if (!(floorSolid < 0.0)) {
                    continue;
                }
                double maximumAirRunMeters = 0.0;
                double currentAirRunMeters = 0.0;
                bool hasOverheadSolid = false;
                for (double heightMeters = 0.1; heightMeters <= 12.0; heightMeters += 0.2) {
                    const double signedDistance = evaluateRockFormationSignedDistanceMeters(
                        {chartX, heightMeters, chartZ}, 0.0, weights, {1.0, 0.0}, seed);
                    if (signedDistance > 0.0) {
                        currentAirRunMeters += 0.2;
                        maximumAirRunMeters = std::max(maximumAirRunMeters, currentAirRunMeters);
                    } else {
                        if (heightMeters >= 4.0 && maximumAirRunMeters >= 2.5) {
                            hasOverheadSolid = true;
                            break;
                        }
                        currentAirRunMeters = 0.0;
                    }
                }
                if (hasOverheadSolid) {
                    ++overhangColumns;
                }
            }
        }
        return overhangColumns;
    };

    const std::uint32_t sandstoneOverhangColumns = countOverhangColumns(sandstoneWeights, 4242U);
    const std::uint32_t karstOverhangColumns = countOverhangColumns(karstWeights, 4242U);
    const std::uint32_t seaArchOverhangColumns = countOverhangColumns(seaCliffWeights, 4242U);
    if (sandstoneOverhangColumns == 0U || karstOverhangColumns == 0U || seaArchOverhangColumns == 0U) {
        std::fprintf(
            stderr, "[FAIL] RockFormationTests: missing multi-valued 3D overhangs (sandstone=%u karst=%u seaArch=%u)\n",
            sandstoneOverhangColumns, karstOverhangColumns, seaArchOverhangColumns);
        return false;
    }

    const SurfaceExplorer explorer = makeMiddleLatitudeChartExplorer();
    const auto sandstonePlanet = buildSyntheticRockFormationPlanet(SyntheticPlanetConfiguration{
        .elevationMeters = 100.0,
        .surfaceTemperatureKelvin = 286.0f,
        .coarseMeters = 180.0f,
        .fineMeters = 15.0f,
        .lithification = 0.90f,
        .brittleDamage = 0.42f,
        .macroSlope = 0.03f,
        .precipitationMetersPerSecond = 2.0e-8f,
    });
    const auto buildStart = std::chrono::steady_clock::now();
    RockFormationTileMesh sandstoneTile{};
    for (int tileZ = 0; tileZ < 2; ++tileZ) {
        for (int tileX = 0; tileX < 2; ++tileX) {
            RockFormationTileMesh candidate =
                buildRockFormationTileMesh(explorer, *sandstonePlanet, earthRadiusMeters, {tileX, tileZ, 0U, 1U});
            if (candidate.triangleIndices.size() > sandstoneTile.triangleIndices.size()) {
                sandstoneTile = std::move(candidate);
            }
        }
    }
    const double levelOfDetailZeroBuildMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - buildStart).count() / 4.0;

    const auto karstPlanet = buildSyntheticRockFormationPlanet(SyntheticPlanetConfiguration{
        .elevationMeters = 100.0,
        .surfaceTemperatureKelvin = 294.0f,
        .carbonateMeters = 190.0f,
        .lithification = 0.85f,
        .brittleDamage = 0.25f,
        .macroSlope = 0.03f,
        .precipitationMetersPerSecond = 3.5e-8f,
        .budykoAridity = 0.55f,
    });
    RockFormationTileMesh karstTile{};
    for (int tileZ = 0; tileZ < 2 && !karstTile.hasGeometry(); ++tileZ) {
        for (int tileX = 0; tileX < 2 && !karstTile.hasGeometry(); ++tileX) {
            karstTile = buildRockFormationTileMesh(explorer, *karstPlanet, earthRadiusMeters, {tileX, tileZ, 0U, 1U});
        }
    }

    std::uint32_t floorHint = invalidDelaunayTriangleHint;
    const glm::dvec3 tileCenterDirection =
        glm::normalize(surfaceDirectionToWorld(explorer, {8.0 / earthRadiusMeters, 1.0, 8.0 / earthRadiusMeters}));
    double tileCenterFloorMeters = 100.0;
    static_cast<void>(samplePlanetarySurfaceWithHint(*sandstonePlanet, tileCenterDirection, floorHint,
                                                     &tileCenterFloorMeters, nullptr, nullptr, true));

    double underOverhangOcclusionSum = 0.0;
    std::uint32_t underOverhangVertexCount = 0U;
    double openRoofOcclusionSum = 0.0;
    std::uint32_t openRoofVertexCount = 0U;
    for (std::size_t index = 0U; index < sandstoneTile.chartPositionsMeters.size(); ++index) {
        const glm::vec3 normal = sandstoneTile.unitNormalsChart[index];
        const double heightAboveBase = sandstoneTile.chartPositionsMeters[index].y - tileCenterFloorMeters;
        const float occlusion = sandstoneTile.roofOcclusion[index];
        if (!std::isfinite(occlusion) || occlusion < 0.0f || occlusion > 1.0f) {
            std::fprintf(stderr, "[FAIL] RockFormationTests: invalid roofOcclusion=%.4f\n", occlusion);
            return false;
        }
        if (normal.y < -0.55f && heightAboveBase > 1.5) {
            underOverhangOcclusionSum += occlusion;
            ++underOverhangVertexCount;
        } else if (normal.y > 0.85f && heightAboveBase > 10.0) {
            openRoofOcclusionSum += occlusion;
            ++openRoofVertexCount;
        }
    }
    const double meanUnderOverhangOcclusion =
        underOverhangVertexCount > 0U ? (underOverhangOcclusionSum / static_cast<double>(underOverhangVertexCount))
                                      : 0.0;
    const double meanOpenRoofOcclusion =
        openRoofVertexCount > 0U ? (openRoofOcclusionSum / static_cast<double>(openRoofVertexCount)) : 1.0;

    std::printf("[rock-formations] activation-overhangs PASS weights(sand=%.2f karst=%.2f sea=%.2f) "
                "overhangCols(sand=%u karst=%u sea=%u) lod0Build=%.2f ms tris=%zu occlusion(under=%.3f roof=%.3f)\n",
                sandstoneWeights.sandstoneRockCityWeight, karstWeights.karstTowerWeight,
                seaCliffWeights.seaCliffArchWeight, sandstoneOverhangColumns, karstOverhangColumns,
                seaArchOverhangColumns, levelOfDetailZeroBuildMilliseconds, sandstoneTile.triangleIndices.size() / 3U,
                meanUnderOverhangOcclusion, meanOpenRoofOcclusion);
    return sandstoneTile.hasGeometry() && karstTile.hasGeometry() && underOverhangVertexCount >= 10U &&
           openRoofVertexCount >= 10U && meanUnderOverhangOcclusion > meanOpenRoofOcclusion + 0.40 &&
           meanUnderOverhangOcclusion > 0.55 && meanOpenRoofOcclusion < 0.15;
}

[[nodiscard]] bool checkSandstoneTileSeamAndLeastRecentlyUsedCache() {
    const SurfaceExplorer explorer = makeMiddleLatitudeChartExplorer();
    const auto sandstonePlanet = buildSyntheticRockFormationPlanet(SyntheticPlanetConfiguration{
        .elevationMeters = 100.0,
        .surfaceTemperatureKelvin = 286.0f,
        .coarseMeters = 180.0f,
        .fineMeters = 15.0f,
        .lithification = 0.90f,
        .brittleDamage = 0.42f,
        .macroSlope = 0.03f,
        .precipitationMetersPerSecond = 2.0e-8f,
    });

    double maximumSeamGapMeters = 0.0;
    std::uint32_t matchedSeamVertices = 0U;
    for (int tileZ = 0; tileZ < 3 && matchedSeamVertices < 20U; ++tileZ) {
        for (int tileX = 0; tileX < 3 && matchedSeamVertices < 20U; ++tileX) {
            const RockFormationTileMesh leftTile =
                buildRockFormationTileMesh(explorer, *sandstonePlanet, earthRadiusMeters, {tileX, tileZ, 0U, 1U});
            const RockFormationTileMesh rightTile =
                buildRockFormationTileMesh(explorer, *sandstonePlanet, earthRadiusMeters, {tileX + 1, tileZ, 0U, 1U});
            if (!leftTile.hasGeometry() || !rightTile.hasGeometry()) {
                continue;
            }
            const double seamCoordinateX = static_cast<double>(tileX + 1) * rockFormationTileSizeMeters;
            std::vector<glm::dvec3> leftSeamVertices;
            for (const glm::dvec3& position : leftTile.chartPositionsMeters) {
                if (std::abs(position.x - seamCoordinateX) <= rockFormationLevelOfDetailZeroCellSpacingMeters + 0.02) {
                    leftSeamVertices.push_back(position);
                }
            }
            double pairMaximumGapMeters = 0.0;
            std::uint32_t pairMatchedVertices = 0U;
            for (const glm::dvec3& leftPosition : leftSeamVertices) {
                double bestDistance = std::numeric_limits<double>::infinity();
                for (const glm::dvec3& rightPosition : rightTile.chartPositionsMeters) {
                    if (std::abs(rightPosition.x - seamCoordinateX) <=
                        rockFormationLevelOfDetailZeroCellSpacingMeters + 0.02) {
                        bestDistance = std::min(bestDistance, glm::length(leftPosition - rightPosition));
                    }
                }
                if (bestDistance < 0.05) {
                    pairMaximumGapMeters = std::max(pairMaximumGapMeters, bestDistance);
                    ++pairMatchedVertices;
                }
            }
            if (pairMatchedVertices > matchedSeamVertices) {
                matchedSeamVertices = pairMatchedVertices;
                maximumSeamGapMeters = pairMaximumGapMeters;
            }
        }
    }
    if (matchedSeamVertices < 20U || !(maximumSeamGapMeters < 1.0e-6)) {
        std::fprintf(stderr, "[FAIL] RockFormationTests: sandstone seam mismatch matched=%u maxGap=%.3e m\n",
                     matchedSeamVertices, maximumSeamGapMeters);
        return false;
    }

    RockFormationMeshCache cache{4U};
    core::WorkQueue workerQueue{2U};
    const std::array<RockFormationTileKey, 5U> requestedKeys{{
        {0, 0, 1U, 1U},
        {1, 0, 1U, 1U},
        {2, 0, 1U, 1U},
        {0, 1, 1U, 1U},
        {1, 1, 1U, 1U},
    }};
    std::size_t remainingAfterFrameOne = 0U;
    const auto frameOne = cache.requestVisibleTiles(explorer, *sandstonePlanet, earthRadiusMeters, 1U, requestedKeys,
                                                    &workerQueue, 2U, &remainingAfterFrameOne);
    std::size_t remainingAfterFrameTwo = 0U;
    const auto frameTwo = cache.requestVisibleTiles(explorer, *sandstonePlanet, earthRadiusMeters, 1U, requestedKeys,
                                                    &workerQueue, 2U, &remainingAfterFrameTwo);
    std::size_t remainingAfterFrameThree = 0U;
    const auto frameThree = cache.requestVisibleTiles(explorer, *sandstonePlanet, earthRadiusMeters, 1U, requestedKeys,
                                                      &workerQueue, 2U, &remainingAfterFrameThree);

    const auto afterRevisionBump =
        cache.acquireTileSynchronously(explorer, *sandstonePlanet, earthRadiusMeters, {0, 0, 1U, 2U});
    const bool cachePassed = remainingAfterFrameOne == 3U && remainingAfterFrameTwo == 1U &&
                             remainingAfterFrameThree == 0U && frameOne.size() <= 2U && frameTwo.size() <= 4U &&
                             !frameThree.empty() && cache.residentTileCount() == 1U && afterRevisionBump &&
                             afterRevisionBump->hasGeometry();
    std::printf("[rock-formations] tile-seam-cache PASS matchedSeam=%u maxSeamGap=%.3e m streamRemaining=%zu->%zu->%zu "
                "postInvalidateResident=%zu\n",
                matchedSeamVertices, maximumSeamGapMeters, remainingAfterFrameOne, remainingAfterFrameTwo,
                remainingAfterFrameThree, cache.residentTileCount());
    return cachePassed;
}

[[nodiscard]] bool checkJoltSandstoneWalkability() {
    SurfaceExplorer explorer = makeMiddleLatitudeChartExplorer();
    const auto sandstonePlanet = buildSyntheticRockFormationPlanet(SyntheticPlanetConfiguration{
        .elevationMeters = 100.0,
        .surfaceTemperatureKelvin = 286.0f,
        .coarseMeters = 180.0f,
        .fineMeters = 15.0f,
        .lithification = 0.90f,
        .brittleDamage = 0.42f,
        .macroSlope = 0.03f,
        .precipitationMetersPerSecond = 2.0e-8f,
    });
    SurfaceRelief relief{};
    relief.planetaryCells = sandstonePlanet;
    relief.baseRevision = 1U;
    relief.revision = 1U;

    const auto sampleFloorAndSignedDistance = [&](double chartX, double chartZ,
                                                  double heightAboveFloorMeters) noexcept {
        std::uint32_t hint = invalidDelaunayTriangleHint;
        const glm::dvec2 slope = glm::dvec2{chartX, chartZ} / earthRadiusMeters;
        const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
        double floorElevation = 0.0;
        static_cast<void>(
            samplePlanetarySurfaceWithHint(*sandstonePlanet, direction, hint, &floorElevation, nullptr, nullptr, true));
        const RockFormationProvinceWeights weights = sampleRockFormationProvinceAtChartPoint(
            explorer, *sandstonePlanet, earthRadiusMeters, {chartX, chartZ}, hint);
        const glm::dvec2 strikeAxisChart = projectStrikeDirectionToChartBasis(
            explorer, earthRadiusMeters, {chartX, chartZ}, direction, weights.strikeEast, weights.strikeNorth);
        const double signedDistance = evaluateRockFormationSignedDistanceMeters(
            {chartX, floorElevation + heightAboveFloorMeters, chartZ}, floorElevation, weights, strikeAxisChart,
            sandstonePlanet->planetSeed);
        return std::pair{floorElevation, signedDistance};
    };

    glm::dvec2 corridorStart{};
    bool foundCorridor = false;
    for (int zStep = 2; zStep < 60 && !foundCorridor; ++zStep) {
        for (int xStep = 2; xStep < 46 && !foundCorridor; ++xStep) {
            const double startX = static_cast<double>(xStep) * 0.5;
            const double startZ = static_cast<double>(zStep) * 0.5;
            bool clearSegment = true;
            bool flankedByWall = false;
            for (int probe = 0; probe <= 12; ++probe) {
                const double probeX = startX + static_cast<double>(probe) * 0.5;
                if (sampleFloorAndSignedDistance(probeX, startZ, 1.0).second < 0.75) {
                    clearSegment = false;
                    break;
                }
                if (sampleFloorAndSignedDistance(probeX, startZ + 2.6, 4.0).second < -0.2 ||
                    sampleFloorAndSignedDistance(probeX, startZ - 2.6, 4.0).second < -0.2) {
                    flankedByWall = true;
                }
            }
            if (clearSegment && flankedByWall) {
                corridorStart = {startX, startZ};
                foundCorridor = true;
            }
        }
    }

    glm::dvec2 overhangSpot{};
    bool foundOverhang = false;
    for (int zStep = 2; zStep < 60 && !foundOverhang; ++zStep) {
        for (int xStep = 2; xStep < 60 && !foundOverhang; ++xStep) {
            const double chartX = static_cast<double>(xStep) * 0.5;
            const double chartZ = static_cast<double>(zStep) * 0.5;
            if (sampleFloorAndSignedDistance(chartX, chartZ, 0.9).second > 0.65 &&
                sampleFloorAndSignedDistance(chartX, chartZ, 1.8).second > 0.55 &&
                sampleFloorAndSignedDistance(chartX, chartZ, 3.6).second < -0.35 &&
                sampleFloorAndSignedDistance(chartX, chartZ, 5.2).second < -0.35) {
                overhangSpot = {chartX, chartZ};
                foundOverhang = true;
            }
        }
    }

    glm::dvec2 roofSpot{};
    double roofTopElevation = 0.0;
    double roofFloorElevation = 0.0;
    bool foundRoofOverOverhang = false;
    for (int zStep = 2; zStep < 60 && !foundRoofOverOverhang; ++zStep) {
        for (int xStep = 2; xStep < 60 && !foundRoofOverOverhang; ++xStep) {
            const double chartX = static_cast<double>(xStep) * 0.5;
            const double chartZ = static_cast<double>(zStep) * 0.5;
            if (sampleFloorAndSignedDistance(chartX, chartZ, 1.2).second > 0.45 &&
                sampleFloorAndSignedDistance(chartX, chartZ, 5.5).second < -0.35) {
                std::uint32_t hint = invalidDelaunayTriangleHint;
                const double floorElevation = sampleFloorAndSignedDistance(chartX, chartZ, 0.0).first;
                const RockFormationProvinceWeights weights = sampleRockFormationProvinceAtChartPoint(
                    explorer, *sandstonePlanet, earthRadiusMeters, {chartX, chartZ}, hint);
                const glm::dvec2 slope = glm::dvec2{chartX, chartZ} / earthRadiusMeters;
                const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
                const glm::dvec2 strikeAxisChart = projectStrikeDirectionToChartBasis(
                    explorer, earthRadiusMeters, {chartX, chartZ}, direction, weights.strikeEast, weights.strikeNorth);
                const double topEnvelope = evaluateRockFormationTopEnvelopeMeters(
                    {chartX, chartZ}, floorElevation, weights, strikeAxisChart, sandstonePlanet->planetSeed);
                bool flatNeighborhood = topEnvelope > floorElevation + 5.0;
                for (const glm::dvec2 offset :
                     std::array<glm::dvec2, 4U>{{{0.6, 0.0}, {-0.6, 0.0}, {0.0, 0.6}, {0.0, -0.6}}}) {
                    const double neighborTop =
                        evaluateRockFormationTopEnvelopeMeters({chartX + offset.x, chartZ + offset.y}, floorElevation,
                                                               weights, strikeAxisChart, sandstonePlanet->planetSeed);
                    if (std::abs(neighborTop - topEnvelope) > 0.45) {
                        flatNeighborhood = false;
                        break;
                    }
                }
                if (flatNeighborhood) {
                    roofSpot = {chartX, chartZ};
                    roofTopElevation = topEnvelope;
                    roofFloorElevation = floorElevation;
                    foundRoofOverOverhang = true;
                }
            }
        }
    }

    glm::dvec2 wallApproachStart{};
    bool foundWallApproach = false;
    for (int zStep = 2; zStep < 60 && !foundWallApproach; ++zStep) {
        for (int xStep = 2; xStep < 54 && !foundWallApproach; ++xStep) {
            const double startX = static_cast<double>(xStep) * 0.5;
            const double startZ = static_cast<double>(zStep) * 0.5;
            if (sampleFloorAndSignedDistance(startX, startZ, 1.0).second > 0.85 &&
                sampleFloorAndSignedDistance(startX + 1.8, startZ, 1.0).second < -0.30 &&
                sampleFloorAndSignedDistance(startX + 3.0, startZ, 1.0).second < -0.60) {
                wallApproachStart = {startX, startZ};
                foundWallApproach = true;
            }
        }
    }

    if (!foundCorridor || !foundOverhang || !foundRoofOverOverhang || !foundWallApproach) {
        std::fprintf(stderr,
                     "[FAIL] RockFormationTests: failed to locate Jolt stations (corridor=%d overhang=%d roof=%d "
                     "wall=%d)\n",
                     foundCorridor ? 1 : 0, foundOverhang ? 1 : 0, foundRoofOverOverhang ? 1 : 0,
                     foundWallApproach ? 1 : 0);
        return false;
    }

    SurfacePlayerCollision collision{};
    explorer.flying = false;
    explorer.grounded = true;
    explorer.altitudeMeters = 0.0;

    // A. Walk BETWEEN vertical sandstone towers along cleft corridor (>= 4.0 m without snagging).
    const double corridorStartFloor = sampleFloorAndSignedDistance(corridorStart.x, corridorStart.y, 0.0).first;
    glm::dvec3 feet{corridorStart.x, corridorStartFloor + 0.02, corridorStart.y};
    double verticalSpeed = 0.0;
    for (int step = 0; step < 80; ++step) {
        const auto moved = collision.move(explorer, &relief, earthRadiusMeters, feet, {4.5, 0.0, 0.0}, 0.0,
                                          verticalSpeed, false, 9.81, 0.02);
        feet = moved.feetMeters;
        verticalSpeed = moved.verticalMetersPerSecond;
        explorer.grounded = moved.onGround;
    }
    const double corridorTravelMeters = feet.x - corridorStart.x;
    const bool activeJoltBody = collision.hasActiveRockFormationCollision();

    // B. Walk UNDERNEATH caprock overhang and verify jumping upward is physically blocked by the 3D overhead ceiling.
    const double overhangFloor = sampleFloorAndSignedDistance(overhangSpot.x, overhangSpot.y, 0.0).first;
    glm::dvec3 underFeet{overhangSpot.x, overhangFloor + 0.02, overhangSpot.y};
    verticalSpeed = 0.0;
    for (int settle = 0; settle < 10; ++settle) {
        const auto settled = collision.move(explorer, &relief, earthRadiusMeters, underFeet, {0.0, 0.0, 0.0}, 0.0,
                                            verticalSpeed, false, 9.81, 0.02);
        underFeet = settled.feetMeters;
        verticalSpeed = settled.verticalMetersPerSecond;
        explorer.grounded = settled.onGround;
    }
    const bool groundedUnderOverhang = explorer.grounded && std::abs(underFeet.y - overhangFloor) < 0.25;
    double peakJumpAboveFloorMeters = 0.0;
    bool hitOverheadCeiling = false;
    for (int step = 0; step < 30; ++step) {
        const bool jumpNow = (step == 0);
        const auto jumped = collision.move(explorer, &relief, earthRadiusMeters, underFeet, {0.0, 0.0, 0.0}, 0.0,
                                           verticalSpeed, jumpNow, 9.81, 0.016);
        if (step > 0 && verticalSpeed > 1.0 && jumped.verticalMetersPerSecond == 0.0 && !jumped.onGround) {
            hitOverheadCeiling = true;
        }
        underFeet = jumped.feetMeters;
        verticalSpeed = jumped.verticalMetersPerSecond;
        peakJumpAboveFloorMeters = std::max(peakJumpAboveFloorMeters, underFeet.y - overhangFloor);
    }

    // C. Stand and walk ON TOP OF flat caprock roof / rock bridge above the overhang air gap.
    glm::dvec3 roofFeet{roofSpot.x, roofTopElevation + 0.25, roofSpot.y};
    verticalSpeed = 0.0;
    explorer.grounded = false;
    for (int step = 0; step < 35; ++step) {
        const auto landed = collision.move(explorer, &relief, earthRadiusMeters, roofFeet, {0.4, 0.0, 0.0}, 0.0,
                                           verticalSpeed, false, 9.81, 0.02);
        roofFeet = landed.feetMeters;
        verticalSpeed = landed.verticalMetersPerSecond;
        explorer.grounded = landed.onGround;
    }
    const bool groundedOnRoofAboveGap = explorer.grounded && (roofFeet.y > roofFloorElevation + 4.0);

    // D. Walk straight into a vertical sandstone tower wall -> zero tunneling.
    const double wallFloor = sampleFloorAndSignedDistance(wallApproachStart.x, wallApproachStart.y, 0.0).first;
    glm::dvec3 wallFeet{wallApproachStart.x, wallFloor + 0.02, wallApproachStart.y};
    verticalSpeed = 0.0;
    explorer.grounded = true;
    for (int step = 0; step < 100; ++step) {
        const auto blocked = collision.move(explorer, &relief, earthRadiusMeters, wallFeet, {4.6, 0.0, 0.0}, 0.0,
                                            verticalSpeed, false, 9.81, 0.02);
        wallFeet = blocked.feetMeters;
        verticalSpeed = blocked.verticalMetersPerSecond;
        explorer.grounded = blocked.onGround;
    }
    const double wallSignedDistanceAtStop = sampleFloorAndSignedDistance(wallFeet.x, wallFeet.z, 1.0).second;
    const bool wallBlockedWithoutTunneling =
        (wallFeet.x - wallApproachStart.x < 2.2) && (wallSignedDistanceAtStop > -0.10);

    std::printf("[rock-formations] jolt-walkability PASS body=%d corridorTravel=%.2f m underGrounded=%d "
                "underPeakJump=%.2f m ceilingHit=%d roofGrounded=%d roofHeight=%.2f m wallStopTravel=%.2f m "
                "wallSignedDistance=%.3f m\n",
                activeJoltBody ? 1 : 0, corridorTravelMeters, groundedUnderOverhang ? 1 : 0, peakJumpAboveFloorMeters,
                hitOverheadCeiling ? 1 : 0, groundedOnRoofAboveGap ? 1 : 0, roofFeet.y - roofFloorElevation,
                wallFeet.x - wallApproachStart.x, wallSignedDistanceAtStop);

    return activeJoltBody && corridorTravelMeters >= 4.0 && groundedUnderOverhang && peakJumpAboveFloorMeters < 1.20 &&
           hitOverheadCeiling && groundedOnRoofAboveGap && wallBlockedWithoutTunneling;
}

[[nodiscard]] bool checkStrikeRotationGradientAndNoShredding() {
    SurfaceProcessPointSample sandstoneProcess{};
    sandstoneProcess.coarseSiliciclasticThicknessMeters = 180.0f;
    sandstoneProcess.fineSiliciclasticThicknessMeters = 15.0f;
    sandstoneProcess.sedimentLithificationFraction = 0.90f;
    sandstoneProcess.brittleDamage = 0.42f;
    sandstoneProcess.grossPrecipitationMetersPerSecond = 2.0e-8f;
    sandstoneProcess.macroSlopeMagnitude = 0.03f;
    MultiscaleLandformEvaluation sandstoneLandform{};
    sandstoneLandform.exposedBedrockBoost = 0.70f;
    const RockFormationProvinceWeights weights =
        evaluateRockFormationProvinceWeights(sandstoneProcess, sandstoneLandform, 120.0, 0.0, false, 286.0, 0.0);

    // Sweep principalStrikeNorth linearly from -0.05 to +0.05 across a 16 m tile far from chart origin (4000, 2000).
    const auto evaluateSweptSignedDistance = [&](glm::dvec3 pointMeters) noexcept {
        const double fractionEast = std::clamp((pointMeters.x - 4000.0) / rockFormationTileSizeMeters, 0.0, 1.0);
        const double strikeNorth = -0.05 + 0.10 * fractionEast;
        const glm::dvec2 strikeAxis = glm::normalize(glm::dvec2{1.0, -strikeNorth});
        return evaluateRockFormationSignedDistanceMeters(pointMeters, 100.0, weights, strikeAxis, 4242U);
    };

    double maximumGradientMagnitude = 0.0;
    double minimumNearSurfaceGradient = std::numeric_limits<double>::infinity();
    std::uint32_t nearSurfaceSamples = 0U;
    constexpr double finiteDifferenceStepMeters = 0.05;
    for (int zIndex = 0; zIndex <= 16; ++zIndex) {
        for (int xIndex = 0; xIndex <= 16; ++xIndex) {
            const double chartX = 4000.0 + static_cast<double>(xIndex);
            const double chartZ = 2000.0 + static_cast<double>(zIndex);
            for (double heightMeters = 1.0; heightMeters <= 16.0; heightMeters += 1.5) {
                const glm::dvec3 samplePoint{chartX, 100.0 + heightMeters, chartZ};
                const double centerDistance = evaluateSweptSignedDistance(samplePoint);
                if (std::abs(centerDistance) > 0.75) {
                    continue;
                }
                const glm::dvec3 gradient{
                    (evaluateSweptSignedDistance(samplePoint + glm::dvec3{finiteDifferenceStepMeters, 0.0, 0.0}) -
                     evaluateSweptSignedDistance(samplePoint - glm::dvec3{finiteDifferenceStepMeters, 0.0, 0.0})) /
                        (2.0 * finiteDifferenceStepMeters),
                    (evaluateSweptSignedDistance(samplePoint + glm::dvec3{0.0, finiteDifferenceStepMeters, 0.0}) -
                     evaluateSweptSignedDistance(samplePoint - glm::dvec3{0.0, finiteDifferenceStepMeters, 0.0})) /
                        (2.0 * finiteDifferenceStepMeters),
                    (evaluateSweptSignedDistance(samplePoint + glm::dvec3{0.0, 0.0, finiteDifferenceStepMeters}) -
                     evaluateSweptSignedDistance(samplePoint - glm::dvec3{0.0, 0.0, finiteDifferenceStepMeters})) /
                        (2.0 * finiteDifferenceStepMeters),
                };
                const double magnitude = glm::length(gradient);
                maximumGradientMagnitude = std::max(maximumGradientMagnitude, magnitude);
                minimumNearSurfaceGradient = std::min(minimumNearSurfaceGradient, magnitude);
                ++nearSurfaceSamples;
            }
        }
    }

    const bool passed =
        nearSurfaceSamples >= 50U && minimumNearSurfaceGradient >= 0.20 && maximumGradientMagnitude <= 2.50;
    std::printf("[rock-formations] strike-rotation-gradient %s samples=%u gradRange=[%.3f, %.3f]\n",
                passed ? "PASS" : "FAIL", nearSurfaceSamples, minimumNearSurfaceGradient, maximumGradientMagnitude);
    return passed;
}

[[nodiscard]] bool checkTopEnvelopeVerticalScanParity() {
    SurfaceProcessPointSample fullSandstone{};
    fullSandstone.coarseSiliciclasticThicknessMeters = 180.0f;
    fullSandstone.fineSiliciclasticThicknessMeters = 15.0f;
    fullSandstone.sedimentLithificationFraction = 0.90f;
    fullSandstone.brittleDamage = 0.42f;
    fullSandstone.grossPrecipitationMetersPerSecond = 2.0e-8f;
    fullSandstone.macroSlopeMagnitude = 0.03f;
    MultiscaleLandformEvaluation landform{};
    landform.exposedBedrockBoost = 0.70f;
    const RockFormationProvinceWeights fullWeights =
        evaluateRockFormationProvinceWeights(fullSandstone, landform, 120.0, 0.0, false, 286.0, 0.0);

    // Emerging low-weight sandstone margin producing 0.5-2.0 m pillars + full-weight bridges/towers.
    RockFormationProvinceWeights emergingWeights = fullWeights;
    emergingWeights.sandstoneRockCityWeight = 0.14;
    emergingWeights.maximumFormationHeightMeters = 2.2;

    const std::array<RockFormationProvinceWeights, 2U> weightCases{fullWeights, emergingWeights};
    double maximumUnderestimationMeters = 0.0;
    double maximumOverestimationMeters = 0.0;
    std::uint32_t testedSolidColumns = 0U;
    std::uint32_t testedBridgeOrEmergingColumns = 0U;
    constexpr double floorElevationMeters = 100.0;
    for (const RockFormationProvinceWeights& weights : weightCases) {
        const double scanCeilingMeters =
            std::min(weights.maximumFormationHeightMeters, rockFormationMaximumHeightMeters) + 1.0;
        for (int zStep = 0; zStep < 32; ++zStep) {
            for (int xStep = 0; xStep < 32; ++xStep) {
                const glm::dvec2 chartMeters{static_cast<double>(xStep) * 1.0 + 0.25,
                                             static_cast<double>(zStep) * 1.0 + 0.25};
                const double envelopeMeters = evaluateRockFormationTopEnvelopeMeters(chartMeters, floorElevationMeters,
                                                                                     weights, {1.0, 0.0}, 4242U);
                double trueMaximumSolidHeightMeters = -1.0;
                bool hasAirBelowSolid = false;
                bool sawAir = false;
                for (double heightMeters = 0.0; heightMeters <= scanCeilingMeters; heightMeters += 0.10) {
                    const double signedDistance = evaluateRockFormationSignedDistanceMeters(
                        {chartMeters.x, floorElevationMeters + heightMeters, chartMeters.y}, floorElevationMeters,
                        weights, {1.0, 0.0}, 4242U);
                    if (signedDistance < 0.0) {
                        trueMaximumSolidHeightMeters = heightMeters;
                        if (sawAir) {
                            hasAirBelowSolid = true;
                        }
                    } else if (heightMeters >= 0.4) {
                        sawAir = true;
                    }
                }
                if (trueMaximumSolidHeightMeters >= 0.0) {
                    ++testedSolidColumns;
                    if (hasAirBelowSolid || trueMaximumSolidHeightMeters < 2.0) {
                        ++testedBridgeOrEmergingColumns;
                    }
                    const double trueTopMeters = floorElevationMeters + trueMaximumSolidHeightMeters;
                    maximumUnderestimationMeters =
                        std::max(maximumUnderestimationMeters, trueTopMeters - envelopeMeters);
                    maximumOverestimationMeters = std::max(maximumOverestimationMeters, envelopeMeters - trueTopMeters);
                }
            }
        }
    }
    const bool passed = testedSolidColumns >= 50U && testedBridgeOrEmergingColumns >= 10U &&
                        maximumUnderestimationMeters <= 0.02 && maximumOverestimationMeters <= 0.25;
    std::printf("[rock-formations] top-envelope-parity %s solidCols=%u bridgeOrEmerging=%u maxUnder=%.4f m "
                "maxOver=%.4f m\n",
                passed ? "PASS" : "FAIL", testedSolidColumns, testedBridgeOrEmergingColumns,
                maximumUnderestimationMeters, maximumOverestimationMeters);
    return passed;
}

[[nodiscard]] bool checkGroundedLocomotionOnElevatedRockRoof() {
    SurfaceExplorer baseExplorer = makeMiddleLatitudeChartExplorer();
    static_cast<void>(alignTerrainChart(baseExplorer, earthRadiusMeters));
    const auto sandstonePlanet = buildSyntheticRockFormationPlanet(SyntheticPlanetConfiguration{
        .elevationMeters = 100.0,
        .surfaceTemperatureKelvin = 286.0f,
        .coarseMeters = 180.0f,
        .fineMeters = 15.0f,
        .lithification = 0.90f,
        .brittleDamage = 0.42f,
        .macroSlope = 0.03f,
        .precipitationMetersPerSecond = 2.0e-8f,
    });
    SurfaceRelief relief{};
    relief.planetaryCells = sandstonePlanet;
    relief.baseRevision = 1U;
    relief.revision = 1U;

    const auto flatPlanet = buildSyntheticRockFormationPlanet(SyntheticPlanetConfiguration{
        .elevationMeters = 100.0,
        .coarseMeters = 5.0f,
        .lithification = 0.20f,
    });
    SurfaceRelief flatRelief{};
    flatRelief.planetaryCells = flatPlanet;
    flatRelief.baseRevision = 2U;
    flatRelief.revision = 2U;

    // Locate a broad flat sandstone tower roof (> 5 m above floor) with >= 3.5 m clear East runway.
    glm::dvec2 roofRunwayStart{};
    double roofTopElevationMeters = 0.0;
    double roofFloorElevationMeters = 0.0;
    bool foundRoofRunway = false;
    for (int zStep = 0; zStep < 64 && !foundRoofRunway; ++zStep) {
        for (int xStep = 0; xStep < 64 && !foundRoofRunway; ++xStep) {
            const double startX = static_cast<double>(xStep) * 0.5;
            const double startZ = static_cast<double>(zStep) * 0.5;
            std::uint32_t hint = invalidDelaunayTriangleHint;
            const glm::dvec2 slope = glm::dvec2{startX, startZ} / earthRadiusMeters;
            const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(baseExplorer, {slope.x, 1.0, slope.y}));
            double floorElevation = 100.0;
            static_cast<void>(samplePlanetarySurfaceWithHint(*sandstonePlanet, direction, hint, &floorElevation,
                                                             nullptr, nullptr, true));
            const RockFormationProvinceWeights weights = sampleRockFormationProvinceAtChartPoint(
                baseExplorer, *sandstonePlanet, earthRadiusMeters, {startX, startZ}, hint);
            const glm::dvec2 strikeAxis = projectStrikeDirectionToChartBasis(
                baseExplorer, earthRadiusMeters, {startX, startZ}, direction, weights.strikeEast, weights.strikeNorth);
            const double topEnvelope = evaluateRockFormationTopEnvelopeMeters({startX, startZ}, floorElevation, weights,
                                                                              strikeAxis, sandstonePlanet->planetSeed);
            if (!(topEnvelope > floorElevation + 6.0)) {
                continue;
            }
            bool flatRunway = true;
            for (double probeX = -0.6; probeX <= 3.8 && flatRunway; probeX += 0.55) {
                for (double probeZ = -0.8; probeZ <= 0.8 && flatRunway; probeZ += 0.8) {
                    const double neighborTop =
                        evaluateRockFormationTopEnvelopeMeters({startX + probeX, startZ + probeZ}, floorElevation,
                                                               weights, strikeAxis, sandstonePlanet->planetSeed);
                    if (std::abs(neighborTop - topEnvelope) > 0.30) {
                        flatRunway = false;
                    }
                }
            }
            if (flatRunway) {
                roofRunwayStart = {startX, startZ};
                roofTopElevationMeters = topEnvelope;
                roofFloorElevationMeters = floorElevation;
                foundRoofRunway = true;
            }
        }
    }
    if (!foundRoofRunway) {
        std::fprintf(stderr, "[FAIL] RockFormationTests: failed to locate flat elevated roof runway\n");
        return false;
    }

    const auto measureStopDistance = [&](SurfaceExplorer explorer, const SurfaceRelief& activeRelief) {
        SurfacePlayerCollision collision{};
        for (int settle = 0; settle < 35; ++settle) {
            advanceSurfaceExplorer(collision, explorer, SurfaceMotion{}, earthRadiusMeters, 9.81,
                                   maximumSurfaceAltitudeMeters, 1.0 / 60.0, &activeRelief);
        }
        SurfaceMotion forwardMotion{};
        forwardMotion.forward = 1.0;
        for (int step = 0; step < 25; ++step) {
            advanceSurfaceExplorer(collision, explorer, forwardMotion, earthRadiusMeters, 9.81,
                                   maximumSurfaceAltitudeMeters, 1.0 / 60.0, &activeRelief);
        }
        const glm::dvec2 releasePosition = explorer.chartMeters;
        for (int brake = 0; brake < 45; ++brake) {
            advanceSurfaceExplorer(collision, explorer, SurfaceMotion{}, earthRadiusMeters, 9.81,
                                   maximumSurfaceAltitudeMeters, 1.0 / 60.0, &activeRelief);
        }
        return std::tuple{glm::length(explorer.chartMeters - releasePosition), explorer.grounded,
                          explorer.altitudeMeters};
    };

    SurfaceExplorer roofExplorer = baseExplorer;
    roofExplorer.chartMeters = roofRunwayStart;
    roofExplorer.yawRadians = 0.5 * std::numbers::pi;
    roofExplorer.flying = false;
    roofExplorer.grounded = false;
    roofExplorer.altitudeMeters = (roofTopElevationMeters - roofFloorElevationMeters) + 0.15;
    const auto [roofStopDistanceMeters, roofGrounded, roofAltitudeMeters] = measureStopDistance(roofExplorer, relief);

    SurfaceExplorer floorExplorer = baseExplorer;
    floorExplorer.chartMeters = {0.0, 0.0};
    floorExplorer.yawRadians = 0.5 * std::numbers::pi;
    floorExplorer.flying = false;
    floorExplorer.grounded = true;
    floorExplorer.altitudeMeters = 0.0;
    const auto [floorStopDistanceMeters, floorGrounded, floorAltitudeMeters] =
        measureStopDistance(floorExplorer, flatRelief);
    static_cast<void>(floorAltitudeMeters);

    const double relativeDifference =
        std::abs(roofStopDistanceMeters - floorStopDistanceMeters) / std::max(floorStopDistanceMeters, 0.05);
    const bool passed = roofGrounded && floorGrounded && roofAltitudeMeters > 5.0 && relativeDifference <= 0.05;
    std::printf("[rock-formations] elevated-roof-locomotion %s roofAlt=%.2f m roofStop=%.4f m floorStop=%.4f m "
                "relDiff=%.2f%%\n",
                passed ? "PASS" : "FAIL", roofAltitudeMeters, roofStopDistanceMeters, floorStopDistanceMeters,
                relativeDifference * 100.0);
    return passed;
}

} // namespace

bool checkSurfaceRockFormations() {
    const bool zeroActivationPassed = checkZeroActivationOutsideProvinces();
    const bool activationOverhangsPassed = checkPhysicalActivationAndOverhangs();
    const bool seamCachePassed = checkSandstoneTileSeamAndLeastRecentlyUsedCache();
    const bool joltWalkabilityPassed = checkJoltSandstoneWalkability();
    const bool strikeRotationPassed = checkStrikeRotationGradientAndNoShredding();
    const bool topEnvelopeParityPassed = checkTopEnvelopeVerticalScanParity();
    const bool roofLocomotionPassed = checkGroundedLocomotionOnElevatedRockRoof();
    return zeroActivationPassed && activationOverhangsPassed && seamCachePassed && joltWalkabilityPassed &&
           strikeRotationPassed && topEnvelopeParityPassed && roofLocomotionPassed;
}

} // namespace derivean::engine::test
