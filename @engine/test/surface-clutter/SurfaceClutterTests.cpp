#include "surface-clutter/SurfaceClutterTests.hpp"

#include "surface-clutter/constant/SurfaceClutterConstants.hpp"
#include "surface-clutter/fn/BuildSurfaceClutterArchetypeAtlas.hpp"
#include "surface-clutter/fn/GenerateSurfaceClutterTile.hpp"
#include "surface-clutter/service/SurfaceClutterTileCache.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/gtc/quaternion.hpp>
#include <memory>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::surfaceClutter;
using namespace derivean::engine::surfaceExplorer;

constexpr double clutterTestEarthRadiusMeters = 6'371'000.0;

struct ClutterTestPlanetConfiguration {
    double elevationMeters = 650.0;
    float surfaceTemperatureKelvin = 282.0f;
    float liquidMassFraction = 0.0f;
    float brittleDamage = 0.0f;
    float macroSlope = 0.05f;
    float glacialErosionDepthMeters = 0.0f;
    float snowIceFraction = 0.0f;
    float glacierFraction = 0.0f;
    float sandAccumulation = 0.0f;
    float deflationLag = 0.0f;
    float soilThicknessMeters = 0.0f;
    float vegetationBiomass = 0.0f;
    float budykoAridity = 1.6f;
    float precipitationMetersPerSecond = 2.0e-8f;
    bool hasWater = false;
    float waterDepthMeters = 0.0f;
    double waterSurfaceElevationMeters = 0.0;
};

[[nodiscard]] std::shared_ptr<PlanetarySurfaceRelief> buildClutterTestPlanet(
    const ClutterTestPlanetConfiguration& configuration) {
    auto grid = world::voronoiSphere::buildVoronoiSphereGridForSubdivisionLevel(1U, clutterTestEarthRadiusMeters, 0U);
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = std::make_shared<const world::voronoiSphere::VoronoiSphereGrid>(std::move(grid));
    const std::size_t cellCount = planetary->grid->totalCellCount;
    const auto assignScalarField = [cellCount](std::vector<float>& target, float value) {
        target.assign(cellCount, value);
    };
    planetary->referenceRadiusMeters = clutterTestEarthRadiusMeters;
    planetary->characteristicCellSpacingMeters = 1.0e6;
    planetary->planetSeed = 918273645ULL;
    planetary->sourceRunIdentity = 1U;
    planetary->sourceMatterRevision = 1U;
    planetary->interpolateDelaunay = true;
    planetary->hasPlasticDamage = configuration.brittleDamage > 0.0f;
    planetary->cellElevationsMeters.assign(cellCount, configuration.elevationMeters);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(configuration.elevationMeters));
    planetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.30f, 0.28f, 0.26f});
    assignScalarField(planetary->cellSurfaceTemperaturesKelvin, configuration.surfaceTemperatureKelvin);
    assignScalarField(planetary->cellPlasticDamages, configuration.brittleDamage);
    assignScalarField(planetary->cellLiquidMassFractions, configuration.liquidMassFraction);

    auto& fields = planetary->processFields;
    fields.valid = true;
    fields.hasActiveMultiscaleLandforms = true;
    fields.hasAtmosphere = true;
    fields.hasSurfaceHydrosphere = true;
    fields.referenceBaseElevationMeters = 0.0;
    assignScalarField(fields.deformation.felsicSilicateFraction, 0.72f);
    assignScalarField(fields.deformation.crustalThicknessMeters, 38'000.0f);
    assignScalarField(fields.deformation.maximumIncidentEdgeDamage, configuration.brittleDamage);
    assignScalarField(fields.deformation.signedConvergencePerSecond, 0.0f);
    assignScalarField(fields.deformation.deviatoricShearRatePerSecond, 0.0f);
    assignScalarField(fields.deformation.principalStrikeEast, 1.0f);
    assignScalarField(fields.deformation.principalStrikeNorth, 0.0f);
    assignScalarField(fields.deformation.scarpPolarityCrossStrike, 0.0f);
    assignScalarField(fields.deformation.topographicGradientEast, configuration.macroSlope);
    assignScalarField(fields.deformation.topographicGradientNorth, 0.0f);
    assignScalarField(fields.cellSurfaceIronMassFraction, 0.0f);
    assignScalarField(fields.cellBasaltFreshness, 0.0f);
    assignScalarField(fields.cellCoarseSiliciclasticThicknessMeters, 0.0f);
    assignScalarField(fields.cellFineSiliciclasticThicknessMeters, 0.0f);
    assignScalarField(fields.cellCarbonateThicknessMeters, 0.0f);
    assignScalarField(fields.cellEvaporiteThicknessMeters, 0.0f);
    assignScalarField(fields.cellSedimentLithificationFraction, 0.80f);
    assignScalarField(fields.cellMaficVolcanicEdificeThicknessMeters, 0.0f);
    assignScalarField(fields.cellFelsicVolcanicEdificeThicknessMeters, 0.0f);
    assignScalarField(fields.cellGlacialErosionDepthMeters, configuration.glacialErosionDepthMeters);
    assignScalarField(fields.cellSoilThicknessMeters, configuration.soilThicknessMeters);
    assignScalarField(fields.cellVegetationBiomassKilogramsPerSquareMeter, configuration.vegetationBiomass);
    assignScalarField(fields.cellTopographicReliefSlope, configuration.macroSlope);
    assignScalarField(fields.cellTopographicLaplacianPerMeter, 0.0f);
    assignScalarField(fields.cellDrainageAreaRatio, 1.0f);
    assignScalarField(fields.drainage.grossPrecipitationMetersPerSecond, configuration.precipitationMetersPerSecond);
    assignScalarField(fields.drainage.budykoAridityIndex, configuration.budykoAridity);
    assignScalarField(fields.drainage.runoffDischargeCubicMetersPerSecond, 0.0f);
    assignScalarField(fields.drainage.closedBasinEvaporiteIndex, 0.0f);
    assignScalarField(fields.drainage.equilibriumSnowIceFraction, configuration.snowIceFraction);
    assignScalarField(fields.drainage.equilibriumGlacierFraction, configuration.glacierFraction);
    assignScalarField(fields.drainage.downhillFlowEast, 1.0f);
    assignScalarField(fields.drainage.downhillFlowNorth, 0.0f);
    assignScalarField(fields.aeolian.sandAccumulationPotential, configuration.sandAccumulation);
    assignScalarField(fields.aeolian.deflationLagPotential, configuration.deflationLag);
    assignScalarField(fields.aeolian.aerodynamicDragLengthMeters, 0.2f);
    assignScalarField(fields.surfaceWind.windSpeedTenMetersPerSecond, 4.0f);
    assignScalarField(fields.surfaceWind.windEastMetersPerSecond, 4.0f);
    assignScalarField(fields.surfaceWind.windNorthMetersPerSecond, 0.0f);

    if (configuration.hasWater) {
        planetary->hasAuthoritativeSurfaceWater = true;
        assignScalarField(planetary->hydrosphere.cellWaterDepthMeters, configuration.waterDepthMeters);
        planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount,
                                                                      configuration.waterSurfaceElevationMeters);
        assignScalarField(planetary->hydrosphere.cellOceanSignificantWaveHeightMeters, 1.5f);
    }
    refreshPlanetarySurfaceReliefBounds(*planetary);
    return planetary;
}

[[nodiscard]] SurfaceExplorer makeClutterTestExplorer() noexcept {
    SurfaceExplorer explorer{};
    explorer.up = glm::normalize(glm::dvec3{0.58, 0.50, 0.64});
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
    explorer.east = eastAxis;
    explorer.south = -northAxis;
    return explorer;
}

[[nodiscard]] bool verifyArchetypeAtlasValidity() {
    const SurfaceClutterArchetypeAtlas& atlas = acquireSharedSurfaceClutterArchetypeAtlas();
    const std::size_t vertexBytes = atlas.vertices.size() * sizeof(SurfaceClutterArchetypeVertex);
    const std::size_t indexBytes = atlas.indices.size() * sizeof(std::uint16_t);
    const std::size_t totalAtlasBytes = vertexBytes + indexBytes;

    if (atlas.vertices.empty() || atlas.indices.empty() || atlas.vertices.size() >= 6'500U ||
        atlas.indices.size() >= 26'000U || totalAtlasBytes >= 256U * 1024U || atlas.vertices.size() > 65'535U) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: atlas budget exceeded vertices=%zu indices=%zu bytes=%zu\n",
                     atlas.vertices.size(), atlas.indices.size(), totalAtlasBytes);
        return false;
    }

    for (std::uint32_t archetypeIndex = 0U; archetypeIndex < surfaceClutterArchetypeCount; ++archetypeIndex) {
        for (std::uint32_t levelIndex = 0U; levelIndex < surfaceClutterLevelOfDetailCount; ++levelIndex) {
            const SurfaceClutterArchetypeLevelSlice& slice = atlas.slices[archetypeIndex][levelIndex];
            if (slice.indexCount < 9U || (slice.indexCount % 3U) != 0U ||
                slice.firstIndex + slice.indexCount > atlas.indices.size() ||
                !(slice.boundingRadiusUnit > 0.1f && std::isfinite(slice.boundingRadiusUnit)) ||
                !(slice.localHalfExtentsUnit.x > 0.05f && slice.localHalfExtentsUnit.y > 0.05f &&
                  slice.localHalfExtentsUnit.z > 0.05f)) {
                std::fprintf(stderr, "[FAIL] SurfaceClutterTests: invalid slice archetype=%u lod=%u indexCount=%u\n",
                             archetypeIndex, levelIndex, slice.indexCount);
                return false;
            }
            for (std::uint32_t indexOffset = 0U; indexOffset < slice.indexCount; ++indexOffset) {
                const std::uint32_t globalVertexIndex =
                    slice.baseVertex + static_cast<std::uint32_t>(atlas.indices[slice.firstIndex + indexOffset]);
                if (globalVertexIndex >= atlas.vertices.size()) {
                    std::fprintf(stderr, "[FAIL] SurfaceClutterTests: out-of-range vertex index %u >= %zu\n",
                                 globalVertexIndex, atlas.vertices.size());
                    return false;
                }
            }
        }
    }

    for (const SurfaceClutterArchetypeVertex& vertex : atlas.vertices) {
        const float normalLength = glm::length(vertex.localNormal);
        if (!std::isfinite(vertex.localPosition.x) || !std::isfinite(vertex.localPosition.y) ||
            !std::isfinite(vertex.localPosition.z) || !std::isfinite(normalLength) ||
            std::abs(normalLength - 1.0f) > 1.0e-3f || !std::isfinite(vertex.basalContactFactor) ||
            vertex.basalContactFactor < 0.0f || vertex.basalContactFactor > 1.0f) {
            std::fprintf(stderr, "[FAIL] SurfaceClutterTests: invalid atlas vertex normalLength=%.5f contact=%.4f\n",
                         normalLength, vertex.basalContactFactor);
            return false;
        }
    }

    std::printf("[surface-clutter] atlas PASS vertices=%zu indices=%zu totalBytes=%zu (%.1f KiB)\n",
                atlas.vertices.size(), atlas.indices.size(), totalAtlasBytes,
                static_cast<double>(totalAtlasBytes) / 1024.0);
    return true;
}

[[nodiscard]] bool verifyBitExactDeterminismAndCache(const SurfaceExplorer& explorer,
                                                     const PlanetarySurfaceRelief& rockyPlanet) {
    const SurfaceClutterTileKey nearKey{.tileIndexX = 2, .tileIndexZ = -1, .tier = surfaceClutterNearDetailTier};
    const SurfaceClutterTileKey macroKey{.tileIndexX = 1, .tileIndexZ = 0, .tier = surfaceClutterMacroBoulderTier};
    const SurfaceClutterTileData firstNear =
        generateSurfaceClutterTile(explorer, rockyPlanet, clutterTestEarthRadiusMeters, nearKey);
    const SurfaceClutterTileData secondNear =
        generateSurfaceClutterTile(explorer, rockyPlanet, clutterTestEarthRadiusMeters, nearKey);
    const SurfaceClutterTileData firstMacro =
        generateSurfaceClutterTile(explorer, rockyPlanet, clutterTestEarthRadiusMeters, macroKey);
    const SurfaceClutterTileData secondMacro =
        generateSurfaceClutterTile(explorer, rockyPlanet, clutterTestEarthRadiusMeters, macroKey);

    const auto tilesBitEqual = [](const SurfaceClutterTileData& left, const SurfaceClutterTileData& right) noexcept {
        if (left.instances.size() != right.instances.size() ||
            left.minimumElevationMeters != right.minimumElevationMeters ||
            left.maximumElevationMeters != right.maximumElevationMeters) {
            return false;
        }
        for (std::size_t index = 0U; index < left.instances.size(); ++index) {
            const auto& leftInstance = left.instances[index];
            const auto& rightInstance = right.instances[index];
            if (leftInstance.chartPositionMeters != rightInstance.chartPositionMeters ||
                leftInstance.orientationChart != rightInstance.orientationChart ||
                leftInstance.mineralAlbedoRgb != rightInstance.mineralAlbedoRgb ||
                leftInstance.uniformScaleMeters != rightInstance.uniformScaleMeters ||
                leftInstance.snowCoverFraction != rightInstance.snowCoverFraction ||
                leftInstance.wetnessFraction != rightInstance.wetnessFraction ||
                leftInstance.dustOrMossCollarFraction != rightInstance.dustOrMossCollarFraction ||
                leftInstance.surfaceTemperatureKelvin != rightInstance.surfaceTemperatureKelvin ||
                leftInstance.archetypeIndex != rightInstance.archetypeIndex ||
                leftInstance.detailLayerIndex != rightInstance.detailLayerIndex ||
                leftInstance.collarMaterialMode != rightInstance.collarMaterialMode) {
                return false;
            }
        }
        return true;
    };

    if (firstNear.empty() || firstMacro.empty() || !tilesBitEqual(firstNear, secondNear) ||
        !tilesBitEqual(firstMacro, secondMacro)) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: determinism failed near=%zu macro=%zu\n",
                     firstNear.instances.size(), firstMacro.instances.size());
        return false;
    }

    SurfaceClutterTileCache cache{3U};
    core::WorkQueue workerQueue{2U};
    const std::array<SurfaceClutterTileKey, 4U> keys{{
        {0, 0, surfaceClutterNearDetailTier},
        {1, 0, surfaceClutterNearDetailTier},
        {2, 0, surfaceClutterNearDetailTier},
        {3, 0, surfaceClutterNearDetailTier},
    }};
    std::size_t remainingAfterFirst = 0U;
    const auto firstBatch = cache.requestVisibleTiles(explorer, rockyPlanet, clutterTestEarthRadiusMeters, 1U, keys,
                                                      &workerQueue, 2U, &remainingAfterFirst);
    std::size_t remainingAfterSecond = 0U;
    const auto secondBatch = cache.requestVisibleTiles(explorer, rockyPlanet, clutterTestEarthRadiusMeters, 1U, keys,
                                                       &workerQueue, 2U, &remainingAfterSecond);
    const bool cacheValid = remainingAfterFirst == 2U && remainingAfterSecond == 0U && !firstBatch.empty() &&
                            !secondBatch.empty() && cache.residentTileCount() == 3U && cache.containsTile(keys[3U], 1U);
    cache.invalidate();
    if (!cacheValid || cache.residentTileCount() != 0U) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: cache verification failed remaining=%zu->%zu\n",
                     remainingAfterFirst, remainingAfterSecond);
        return false;
    }
    std::printf("[surface-clutter] determinism-cache PASS nearInstances=%zu macroInstances=%zu\n",
                firstNear.instances.size(), firstMacro.instances.size());
    return true;
}

[[nodiscard]] bool verifyPhysicalSuppression(const SurfaceExplorer& explorer) {
    const std::array<std::pair<const char*, ClutterTestPlanetConfiguration>, 4U> suppressedCases{{
        {"molten-lava", ClutterTestPlanetConfiguration{.elevationMeters = 100.0,
                                                       .surfaceTemperatureKelvin = 1'400.0f,
                                                       .liquidMassFraction = 0.70f,
                                                       .brittleDamage = 0.80f,
                                                       .macroSlope = 0.35f}},
        {"deep-ocean", ClutterTestPlanetConfiguration{.elevationMeters = -50.0,
                                                      .brittleDamage = 0.75f,
                                                      .macroSlope = 0.30f,
                                                      .hasWater = true,
                                                      .waterDepthMeters = 50.0f,
                                                      .waterSurfaceElevationMeters = 0.0}},
        {"sheer-cliff",
         ClutterTestPlanetConfiguration{.elevationMeters = 800.0, .brittleDamage = 0.85f, .macroSlope = 1.45f}},
        {"pure-glacier", ClutterTestPlanetConfiguration{.elevationMeters = 1'200.0,
                                                        .surfaceTemperatureKelvin = 242.0f,
                                                        .brittleDamage = 0.75f,
                                                        .macroSlope = 0.25f,
                                                        .snowIceFraction = 0.98f,
                                                        .glacierFraction = 0.92f}},
    }};

    for (const auto& [label, configuration] : suppressedCases) {
        const auto planet = buildClutterTestPlanet(configuration);
        for (const std::uint8_t tier : {surfaceClutterNearDetailTier, surfaceClutterMacroBoulderTier}) {
            const SurfaceClutterTileData tile =
                generateSurfaceClutterTile(explorer, *planet, clutterTestEarthRadiusMeters, {0, 0, tier});
            if (!tile.empty()) {
                std::fprintf(stderr, "[FAIL] SurfaceClutterTests: suppressed case '%s' tier=%u spawned %zu instances\n",
                             label, static_cast<unsigned>(tier), tile.instances.size());
                return false;
            }
        }
    }
    const auto meadowPlanet = buildClutterTestPlanet(ClutterTestPlanetConfiguration{
        .elevationMeters = 240.0,
        .surfaceTemperatureKelvin = 288.0f,
        .brittleDamage = 0.0f,
        .macroSlope = 0.04f,
        .soilThicknessMeters = 1.4f,
        .vegetationBiomass = 4.5f,
        .budykoAridity = 0.75f,
        .precipitationMetersPerSecond = 3.5e-8f,
    });
    const SurfaceClutterTileData meadowNearTile = generateSurfaceClutterTile(
        explorer, *meadowPlanet, clutterTestEarthRadiusMeters, {0, 0, surfaceClutterNearDetailTier});
    const SurfaceClutterTileData meadowMacroTile = generateSurfaceClutterTile(
        explorer, *meadowPlanet, clutterTestEarthRadiusMeters, {0, 0, surfaceClutterMacroBoulderTier});
    const auto zeroSoilLushMeadowPlanet = buildClutterTestPlanet(ClutterTestPlanetConfiguration{
        .elevationMeters = 240.0,
        .surfaceTemperatureKelvin = 288.0f,
        .brittleDamage = 0.35f,
        .macroSlope = 0.08f,
        .soilThicknessMeters = 0.0f,
        .vegetationBiomass = 8.7f,
        .budykoAridity = 0.75f,
        .precipitationMetersPerSecond = 3.5e-8f,
    });
    const SurfaceClutterTileData zeroSoilMeadowNearTile = generateSurfaceClutterTile(
        explorer, *zeroSoilLushMeadowPlanet, clutterTestEarthRadiusMeters, {0, 0, surfaceClutterNearDetailTier});
    const SurfaceClutterTileData zeroSoilMeadowMacroTile = generateSurfaceClutterTile(
        explorer, *zeroSoilLushMeadowPlanet, clutterTestEarthRadiusMeters, {0, 0, surfaceClutterMacroBoulderTier});
    if (meadowNearTile.instances.size() > 10U || meadowMacroTile.instances.size() > 5U ||
        zeroSoilMeadowNearTile.instances.size() > 10U || zeroSoilMeadowMacroTile.instances.size() > 4U) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceClutterTests: lush meadow too cluttered near=%zu macro=%zu zeroSoilNear=%zu "
                     "zeroSoilMacro=%zu\n",
                     meadowNearTile.instances.size(), meadowMacroTile.instances.size(),
                     zeroSoilMeadowNearTile.instances.size(), zeroSoilMeadowMacroTile.instances.size());
        return false;
    }
    std::printf("[surface-clutter] suppression PASS (molten, deep-ocean, sheer-cliff, pure-glacier = 0; "
                "meadow near=%zu macro=%zu zeroSoilNear=%zu zeroSoilMacro=%zu)\n",
                meadowNearTile.instances.size(), meadowMacroTile.instances.size(),
                zeroSoilMeadowNearTile.instances.size(), zeroSoilMeadowMacroTile.instances.size());
    return true;
}

[[nodiscard]] bool verifyGroundingInvariant(const SurfaceExplorer& explorer,
                                            const PlanetarySurfaceRelief& rockyPlanet) {
    const SurfaceClutterArchetypeAtlas& atlas = acquireSharedSurfaceClutterArchetypeAtlas();
    std::size_t verifiedInstances = 0U;
    double maximumRootAboveThresholdMeters = -1.0e9;

    for (const std::uint8_t tier : {surfaceClutterNearDetailTier, surfaceClutterMacroBoulderTier}) {
        for (int tileIndexX = -1; tileIndexX <= 1; ++tileIndexX) {
            const SurfaceClutterTileData tile =
                generateSurfaceClutterTile(explorer, rockyPlanet, clutterTestEarthRadiusMeters, {tileIndexX, 0, tier});
            std::uint32_t hint = invalidDelaunayTriangleHint;
            for (const SurfaceClutterInstance& instance : tile.instances) {
                const glm::dvec2 slope = glm::dvec2{instance.chartPositionMeters.x, instance.chartPositionMeters.z} /
                                         clutterTestEarthRadiusMeters;
                const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
                double sampledElevationMeters = 0.0;
                const auto sample = samplePlanetarySurfaceWithHint(rockyPlanet, direction, hint,
                                                                   &sampledElevationMeters, nullptr, nullptr, true);
                const double groundElevationMeters = sample.oceanSurfaceDecomposition.hasWater
                                                         ? sample.oceanSurfaceDecomposition.solidBedElevationMeters
                                                         : sampledElevationMeters;
                const SurfaceClutterArchetypeLevelSlice& slice = atlas.slices[instance.archetypeIndex][0U];
                const glm::vec3 rotatedUp = instance.orientationChart * glm::vec3{0.0f, 1.0f, 0.0f};
                const double halfHeightMeters = static_cast<double>(slice.localHalfExtentsUnit.y) *
                                                static_cast<double>(instance.uniformScaleMeters);
                const double buriedRootElevation =
                    instance.chartPositionMeters.y - static_cast<double>(rotatedUp.y) * halfHeightMeters;
                const double thresholdElevation =
                    groundElevationMeters - 0.15 * static_cast<double>(instance.uniformScaleMeters);
                maximumRootAboveThresholdMeters =
                    std::max(maximumRootAboveThresholdMeters, buriedRootElevation - thresholdElevation);
                if (buriedRootElevation > thresholdElevation) {
                    std::fprintf(stderr,
                                 "[FAIL] SurfaceClutterTests: floating instance archetype=%u scale=%.3f root=%.4f "
                                 "threshold=%.4f ground=%.4f\n",
                                 static_cast<unsigned>(instance.archetypeIndex), instance.uniformScaleMeters,
                                 buriedRootElevation, thresholdElevation, groundElevationMeters);
                    return false;
                }
                ++verifiedInstances;
            }
        }
    }
    if (verifiedInstances < 20U) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: too few rocky talus instances verified (%zu)\n",
                     verifiedInstances);
        return false;
    }
    std::printf("[surface-clutter] grounding PASS verified=%zu maxRootMargin=%.4f m\n", verifiedInstances,
                maximumRootAboveThresholdMeters);
    return true;
}

[[nodiscard]] bool verifyJoltBoulderCollision(const SurfaceExplorer& baseExplorer,
                                              const std::shared_ptr<PlanetarySurfaceRelief>& rockyPlanet) {
    SurfaceExplorer explorer = baseExplorer;
    explorer.flying = false;
    explorer.grounded = true;
    explorer.altitudeMeters = 0.0;

    SurfaceRelief relief{};
    relief.planetaryCells = rockyPlanet;
    relief.baseRevision = 1U;
    relief.revision = 1U;

    const SurfaceClutterTileData macroTile = generateSurfaceClutterTile(
        explorer, *rockyPlanet, clutterTestEarthRadiusMeters, {0, 0, surfaceClutterMacroBoulderTier});
    const SurfaceClutterInstance* targetBoulder = nullptr;
    for (const SurfaceClutterInstance& instance : macroTile.instances) {
        if (static_cast<double>(instance.uniformScaleMeters) >= surfaceClutterCollisionMinimumRadiusMeters + 0.15) {
            targetBoulder = &instance;
            break;
        }
    }
    if (targetBoulder == nullptr) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: no collidable macro boulder found on rocky talus tile\n");
        return false;
    }

    const double startX = targetBoulder->chartPositionMeters.x - 3.2;
    const double startZ = targetBoulder->chartPositionMeters.z;
    std::uint32_t hint = invalidDelaunayTriangleHint;
    const glm::dvec3 startDirection = glm::normalize(surfaceDirectionToWorld(
        explorer, {startX / clutterTestEarthRadiusMeters, 1.0, startZ / clutterTestEarthRadiusMeters}));
    double startGroundElevation = 0.0;
    static_cast<void>(samplePlanetarySurfaceWithHint(*rockyPlanet, startDirection, hint, &startGroundElevation, nullptr,
                                                     nullptr, true));

    SurfacePlayerCollision collision{};
    const SurfaceClutterArchetypeAtlas& atlas = acquireSharedSurfaceClutterArchetypeAtlas();
    const SurfaceClutterArchetypeLevelSlice& boulderSlice = atlas.slices[targetBoulder->archetypeIndex][0U];
    const glm::vec3 boulderBoxHalfExtents =
        glm::max(0.85f * boulderSlice.localHalfExtentsUnit * targetBoulder->uniformScaleMeters, glm::vec3{0.10f});
    const glm::quat inverseBoulderOrientation = glm::inverse(glm::normalize(targetBoulder->orientationChart));
    glm::dvec3 feet{startX, startGroundElevation + 0.05, startZ};
    double verticalSpeed = 0.0;
    double minimumSignedClearanceMeters = 1.0e6;
    for (int stepIndex = 0; stepIndex < 90; ++stepIndex) {
        const auto moved = collision.move(explorer, &relief, clutterTestEarthRadiusMeters, feet, {3.8, 0.0, 0.0}, 0.0,
                                          verticalSpeed, false, 9.81, 0.02);
        if (!std::isfinite(moved.feetMeters.x) || !std::isfinite(moved.feetMeters.y) ||
            !std::isfinite(moved.feetMeters.z) || !std::isfinite(moved.verticalMetersPerSecond)) {
            std::fprintf(stderr, "[FAIL] SurfaceClutterTests: non-finite player state during boulder collision\n");
            return false;
        }
        feet = moved.feetMeters;
        verticalSpeed = moved.verticalMetersPerSecond;
        explorer.grounded = moved.onGround;

        const glm::vec3 torsoOffsetChart =
            glm::vec3(feet + glm::dvec3{0.0, 0.85, 0.0} - targetBoulder->chartPositionMeters);
        const glm::vec3 localTorso = inverseBoulderOrientation * torsoOffsetChart;
        const glm::vec3 excess = glm::abs(localTorso) - boulderBoxHalfExtents;
        const double signedBoxDistance = static_cast<double>(glm::length(glm::max(excess, glm::vec3{0.0f})) +
                                                             std::min(std::max({excess.x, excess.y, excess.z}), 0.0f));
        minimumSignedClearanceMeters = std::min(minimumSignedClearanceMeters, signedBoxDistance);
    }

    if (!collision.hasActiveSurfaceClutterCollision() || minimumSignedClearanceMeters < -0.05) {
        std::fprintf(
            stderr, "[FAIL] SurfaceClutterTests: Jolt surface-clutter collision failed active=%d minClearance=%.3f m\n",
            collision.hasActiveSurfaceClutterCollision() ? 1 : 0, minimumSignedClearanceMeters);
        return false;
    }

    // Confirm deep-ocean planets deactivate Jolt clutter collision cleanly.
    const auto oceanPlanet = buildClutterTestPlanet(ClutterTestPlanetConfiguration{
        .elevationMeters = -50.0,
        .hasWater = true,
        .waterDepthMeters = 50.0f,
        .waterSurfaceElevationMeters = 0.0,
    });
    SurfaceRelief oceanRelief{};
    oceanRelief.planetaryCells = oceanPlanet;
    oceanRelief.baseRevision = 2U;
    oceanRelief.revision = 2U;
    collision.invalidateTerrain();
    static_cast<void>(collision.move(explorer, &oceanRelief, clutterTestEarthRadiusMeters, {2.0, 0.5, 2.0},
                                     {0.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.016));
    if (collision.hasActiveSurfaceClutterCollision()) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: deep-ocean planet kept clutter collision active\n");
        return false;
    }

    std::printf("[surface-clutter] jolt-collision PASS activeOnTalus=1 inactiveOnOcean=1 targetScale=%.2f m "
                "finalFeet=(%.2f, %.2f, %.2f)\n",
                targetBoulder->uniformScaleMeters, feet.x, feet.y, feet.z);
    return true;
}

} // namespace

bool checkSurfaceClutter() {
    const SurfaceExplorer explorer = makeClutterTestExplorer();
    const auto rockyTalusPlanet = buildClutterTestPlanet(ClutterTestPlanetConfiguration{
        .elevationMeters = 900.0,
        .surfaceTemperatureKelvin = 278.0f,
        .brittleDamage = 0.72f,
        .macroSlope = 0.36f,
        .glacialErosionDepthMeters = 18.0f,
        .deflationLag = 0.45f,
        .budykoAridity = 1.8f,
    });

    return verifyArchetypeAtlasValidity() && verifyBitExactDeterminismAndCache(explorer, *rockyTalusPlanet) &&
           verifyPhysicalSuppression(explorer) && verifyGroundingInvariant(explorer, *rockyTalusPlanet) &&
           verifyJoltBoulderCollision(explorer, rockyTalusPlanet);
}

} // namespace derivean::engine::test
