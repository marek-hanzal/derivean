#pragma once

#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <vector>

namespace derivean::engine::test::volumetricCoreChecks {

using namespace derivean::engine::stratifiedContinuum;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::volumetricFixtures;

[[nodiscard]] inline std::shared_ptr<StratifiedMatterVolumeTile> buildOverhangTestStratifiedTile(
    const SurfaceExplorer& explorer, double floorElevationMeters, double ceilingElevationMeters,
    double roofTopElevationMeters) {
    const StratifiedContinuumMaterialCatalog catalog = buildDefaultStratifiedContinuumCatalog();
    const std::array<double, maximumReactiveSoluteSpeciesCount> zeroSolutes{};
    constexpr std::uint32_t side = 24U;
    std::vector<std::vector<StratifiedColumnSpan>> columns(side * side);
    const auto makeSpan = [&](double bottom, double top, std::uint32_t rowIndex, double cementation) noexcept {
        return makeStratifiedColumnSpan(bottom, top, rowIndex, 0.16, cementation, 0.0, 290.0,
                                        aqueousCarrierFluidRowIndex, 0.04, zeroSolutes, catalog);
    };
    const double basalElevationMeters = floorElevationMeters - 6.0;
    for (std::uint32_t northIndex = 0U; northIndex < side; ++northIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < side; ++eastIndex) {
            auto& column = columns[northIndex * side + eastIndex];
            const bool insideOverhangBand = (northIndex >= 6U && northIndex <= 17U);
            const bool isBackWall = eastIndex >= 14U;
            const bool isOverhangLedge = insideOverhangBand && eastIndex >= 6U && eastIndex <= 13U;
            if (isBackWall) {
                column.push_back(
                    makeSpan(basalElevationMeters, roofTopElevationMeters, ironOxideEndMemberSolidRowIndex, 0.92));
            } else {
                column.push_back(makeSpan(basalElevationMeters, floorElevationMeters,
                                          coarseSiliciclasticEndMemberSolidRowIndex, 0.72));
                if (isOverhangLedge) {
                    column.push_back(makeSpan(ceilingElevationMeters, roofTopElevationMeters,
                                              ironOxideEndMemberSolidRowIndex, 0.95));
                }
            }
        }
    }
    StratifiedMatterVolume volume = buildStratifiedVolumeFromColumnSpans(
        side, side, 1.0, -12.0, -12.0, basalElevationMeters, std::move(columns), catalog);
    const StratifiedMatterVolumeTileKey explicitKey{
        .cubeFaceIndex = explicitStratifiedTileCubeFaceIndex,
        .tileIndexEast = 576U,
        .tileIndexNorth = 576U,
    };
    return buildExplicitStratifiedMatterVolumeTile(explicitKey, explorer.up, explorer.east, -explorer.south,
                                                   testEarthRadiusMeters, 2.0, catalog, std::move(volume));
}

[[nodiscard]] inline bool checkSmoothClayHillAndLocalCracks() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto clayPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                         .baseElevationMeters = 120.0,
                                                                         .eastSlopeGradient = 0.12,
                                                                         .soilThicknessMeters = 1.25f,
                                                                         .budykoAridityIndex = 1.50f,
                                                                         .runoffDischargeCubicMetersPerSecond = 4.0f,
                                                                     });

    const glm::vec3 expectedHillNormal = glm::normalize(glm::vec3{-0.12f, 1.0f, 0.0f});
    std::uint32_t smoothClayCount = 0U;
    std::uint32_t totalVertices = 0U;
    std::uint32_t deepCrackCount = 0U;
    float minimumCrackOcclusion = 1.0f;
    float smoothClayOcclusionSum = 0.0f;
    float smoothClayLuminanceSum = 0.0f;
    float crackWallLuminanceSum = 0.0f;

    for (std::int32_t originSouth : {0, 4}) {
        for (std::int32_t originEast : {0, 4}) {
            const VolumetricTerrainColumnGrid grid = sampleVolumetricTerrainColumnGrid(
                explorer, *clayPlanet, testEarthRadiusMeters, originEast, originSouth, 4U);
            for (const VolumetricTerrainBrickKey& key : planVolumetricTerrainBricksFromColumnGrid(grid)) {
                const VolumetricTerrainBrickMesh mesh = buildVolumetricTerrainBrickMesh(grid, key);
                for (std::size_t vertexIndex = 0U; vertexIndex < mesh.surfaceVertexCount; ++vertexIndex) {
                    const VolumetricTerrainVertex& vertex = mesh.vertices[vertexIndex];
                    ++totalVertices;
                    const VolumetricTerrainColumnContext column = interpolateVolumetricTerrainColumn(
                        grid, {vertex.positionChartMeters.x, vertex.positionChartMeters.z});
                    const double depthBelowSurface = column.solidBedElevationMeters - vertex.positionChartMeters.y;
                    const float luminance = 0.2126f * vertex.linearAlbedoRgb.r + 0.7152f * vertex.linearAlbedoRgb.g +
                                            0.0722f * vertex.linearAlbedoRgb.b;
                    if (std::abs(depthBelowSurface) < 0.08 &&
                        glm::length(vertex.linearAlbedoRgb - terrainArchetypes::fallbackLinearAlbedoRgb) < 1.0e-3f &&
                        std::abs(vertex.roughness - terrainArchetypes::fallbackSurfaceRoughness) < 1.0e-3f &&
                        glm::dot(vertex.unitNormal, expectedHillNormal) > 0.96f) {
                        ++smoothClayCount;
                        smoothClayOcclusionSum += vertex.bakedVolumetricOcclusion;
                        smoothClayLuminanceSum += luminance;
                    } else if (depthBelowSurface > 0.35) {
                        ++deepCrackCount;
                        minimumCrackOcclusion = std::min(minimumCrackOcclusion, vertex.bakedVolumetricOcclusion);
                        crackWallLuminanceSum += luminance;
                    }
                }
            }
        }
    }

    const float smoothClayShare = totalVertices > 0U ? static_cast<float>(smoothClayCount) / totalVertices : 0.0f;
    const float averageSmoothOcclusion = smoothClayCount > 0U ? smoothClayOcclusionSum / smoothClayCount : 0.0f;
    const float averageSmoothLuminance = smoothClayCount > 0U ? smoothClayLuminanceSum / smoothClayCount : 0.0f;
    static_cast<void>(minimumCrackOcclusion);
    static_cast<void>(crackWallLuminanceSum);
    const bool passed = smoothClayShare > 0.90f && averageSmoothOcclusion > 0.90f && deepCrackCount == 0U &&
                        averageSmoothLuminance > 0.0f;
    std::printf("[volumetric-terrain] clay-hill-smooth smoothShare=%.2f smoothAO=%.3f spuriousCrackVerts=%u "
                "smoothLuma=%.3f\n",
                smoothClayShare, averageSmoothOcclusion, deepCrackCount, averageSmoothLuminance);
    return passed;
}

[[nodiscard]] inline bool checkSnowSheddingAndGlacierContinuity() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto flatSnowPlanet = buildSyntheticVolumetricPlanet(explorer, {.baseElevationMeters = 120.0,
                                                                          .eastSlopeGradient = 0.04,
                                                                          .surfaceTemperatureKelvin = 256.0f,
                                                                          .snowIceFraction = 0.92f});
    const auto alpineCliffPlanet = buildSyntheticVolumetricPlanet(explorer, {.baseElevationMeters = 120.0,
                                                                             .eastSlopeGradient = 1.50,
                                                                             .surfaceTemperatureKelvin = 256.0f,
                                                                             .coarseSiliciclasticMeters = 200.0f,
                                                                             .fineSiliciclasticMeters = 100.0f,
                                                                             .lithificationFraction = 0.85f,
                                                                             .brittleDamage = 0.40f,
                                                                             .snowIceFraction = 0.92f});
    const auto glacierPlanet = buildSyntheticVolumetricPlanet(explorer, {.baseElevationMeters = 120.0,
                                                                         .eastSlopeGradient = 0.91,
                                                                         .surfaceTemperatureKelvin = 248.0f,
                                                                         .snowIceFraction = 0.90f,
                                                                         .glacierFraction = 0.95f});

    std::uint32_t flatFallbackGreyCount = 0U;
    double maximumFlatBedResidualMeters = 0.0;
    const VolumetricTerrainColumnGrid flatGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *flatSnowPlanet, testEarthRadiusMeters, 0, 0, 4U);
    for (const VolumetricTerrainBrickKey& key : planVolumetricTerrainBricksFromColumnGrid(flatGrid)) {
        const VolumetricTerrainBrickMesh mesh = buildVolumetricTerrainBrickMesh(flatGrid, key);
        for (std::size_t vertexIndex = 0U; vertexIndex < mesh.surfaceVertexCount; ++vertexIndex) {
            const VolumetricTerrainVertex& vertex = mesh.vertices[vertexIndex];
            const VolumetricTerrainColumnContext column = interpolateVolumetricTerrainColumn(
                flatGrid, {vertex.positionChartMeters.x, vertex.positionChartMeters.z});
            maximumFlatBedResidualMeters = std::max(
                maximumFlatBedResidualMeters, std::abs(column.solidBedElevationMeters - vertex.positionChartMeters.y));
            if (glm::length(vertex.linearAlbedoRgb - terrainArchetypes::fallbackLinearAlbedoRgb) < 1.0e-3f) {
                ++flatFallbackGreyCount;
            }
        }
    }

    std::uint32_t steepRockVertices = 0U;
    std::uint32_t steepSnowViolations = 0U;
    const VolumetricTerrainColumnGrid cliffGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *alpineCliffPlanet, testEarthRadiusMeters, 0, 0, 4U);
    for (const VolumetricTerrainBrickKey& key : planVolumetricTerrainBricksFromColumnGrid(cliffGrid)) {
        for (const VolumetricTerrainVertex& vertex : buildVolumetricTerrainBrickMesh(cliffGrid, key).vertices) {
            if (vertex.unitNormal.y < 0.60f) {
                ++steepRockVertices;
                if (vertex.primaryMatterClass == volumetricMatterSnowFirn) {
                    ++steepSnowViolations;
                }
            }
        }
    }

    std::uint32_t glacierFallbackVertices = 0U;
    for (std::int32_t originEast : {0, 4}) {
        const VolumetricTerrainColumnGrid glacierGrid =
            sampleVolumetricTerrainColumnGrid(explorer, *glacierPlanet, testEarthRadiusMeters, originEast, 0, 4U);
        for (const VolumetricTerrainBrickKey& key : planVolumetricTerrainBricksFromColumnGrid(glacierGrid)) {
            for (const VolumetricTerrainVertex& vertex : buildVolumetricTerrainBrickMesh(glacierGrid, key).vertices) {
                if (glm::length(vertex.linearAlbedoRgb - terrainArchetypes::fallbackLinearAlbedoRgb) < 1.0e-3f) {
                    ++glacierFallbackVertices;
                }
            }
        }
    }

    const bool passed = flatFallbackGreyCount >= 100U && maximumFlatBedResidualMeters < 0.05 &&
                        steepRockVertices >= 60U && steepSnowViolations == 0U && glacierFallbackVertices >= 100U;
    std::printf("[volumetric-terrain] cryosphere-fallback flatGrey=%u maxBedErr=%.3e m steepRock=%u "
                "steepSnowViolations=%u glacierGrey=%u\n",
                flatFallbackGreyCount, maximumFlatBedResidualMeters, steepRockVertices, steepSnowViolations,
                glacierFallbackVertices);
    return passed;
}

} // namespace derivean::engine::test::volumetricCoreChecks
