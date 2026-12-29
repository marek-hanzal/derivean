#pragma once

#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainCoreChecks.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainPerimeterTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

namespace derivean::engine::test::volumetricSeams {

using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::volumetricFixtures;

[[nodiscard]] inline bool checkCreasedCliffCoarseEdgeSkirts() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto canyonPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                           .baseElevationMeters = 120.0,
                                                                           .eastSlopeGradient = 1.25,
                                                                           .coarseSiliciclasticMeters = 240.0f,
                                                                           .fineSiliciclasticMeters = 160.0f,
                                                                           .lithificationFraction = 0.90f,
                                                                           .brittleDamage = 0.55f,
                                                                       });
    auto stratifiedCache = std::make_shared<stratifiedContinuum::StratifiedMatterVolumeTileCache>();
    stratifiedCache->registerMutableTile(
        volumetricCoreChecks::buildOverhangTestStratifiedTile(explorer, 118.0, 120.2, 123.0));
    const surfaceExplorer::SurfaceRelief overhangRelief{
        .planetaryCells = canyonPlanet,
        .stratifiedContinuumCache = stratifiedCache,
        .baseRevision = 1U,
        .revision = 1U,
    };
    const VolumetricTerrainColumnGrid grid =
        sampleVolumetricTerrainColumnGrid(explorer, *canyonPlanet, testEarthRadiusMeters, 0, 0, 4U, &overhangRelief);
    const std::uint8_t coarseMask = surfaceExplorer::eastCoarseEdge | surfaceExplorer::southCoarseEdge;

    auto quantizeKey = [](const glm::vec3& position) noexcept {
        constexpr double scale = 10'000.0;
        return std::tuple{static_cast<std::int64_t>(std::llround(static_cast<double>(position.x) * scale)),
                          static_cast<std::int64_t>(std::llround(static_cast<double>(position.y) * scale)),
                          static_cast<std::int64_t>(std::llround(static_cast<double>(position.z) * scale))};
    };

    std::uint32_t testedBricks = 0U;
    std::uint32_t observedCreaseSplitPairs = 0U;
    float maximumCreaseTearMeters = 0.0f;
    bool exactSkirtVertexCountMatched = true;
    bool boundsEnclosedAllVertices = true;

    for (const VolumetricTerrainBrickKey& baseKey : planVolumetricTerrainBricksFromColumnGrid(grid, 0U)) {
        const VolumetricTerrainBrickMesh unmasked = buildVolumetricTerrainBrickMesh(grid, baseKey);
        if (unmasked.empty || unmasked.vertices.empty()) {
            continue;
        }
        VolumetricTerrainBrickKey maskedKey = baseKey;
        maskedKey.coarseEdgesMask = coarseMask;
        const VolumetricTerrainBrickMesh masked = buildVolumetricTerrainBrickMesh(grid, maskedKey);
        if (unmasked.surfaceVertexCount == 0U || masked.surfaceVertexCount != unmasked.surfaceVertexCount ||
            unmasked.vertices.size() <= unmasked.surfaceVertexCount ||
            masked.vertices.size() <= masked.surfaceVertexCount) {
            return false;
        }
        ++testedBricks;

        // Group pre-projection crease-split copies by quantized geometric coordinates.
        const std::size_t surfaceVertexCount = unmasked.surfaceVertexCount;
        std::map<std::tuple<std::int64_t, std::int64_t, std::int64_t>, std::vector<std::uint32_t>> groups;
        std::vector<std::uint32_t> weldedIdentifiers(surfaceVertexCount, 0U);
        std::vector<glm::dvec3> weldedPositions;
        std::map<std::tuple<std::int64_t, std::int64_t, std::int64_t>, std::uint32_t> keyToWelded;
        for (std::size_t index = 0U; index < surfaceVertexCount; ++index) {
            const auto key = quantizeKey(unmasked.vertices[index].positionChartMeters);
            groups[key].push_back(static_cast<std::uint32_t>(index));
            const auto [iterator, inserted] =
                keyToWelded.emplace(key, static_cast<std::uint32_t>(weldedPositions.size()));
            if (inserted) {
                weldedPositions.emplace_back(unmasked.vertices[index].positionChartMeters);
            }
            weldedIdentifiers[index] = iterator->second;
        }

        // (a) Every split crease vertex pair sharing the same geometric coordinate must stay coincident (gap == 0.0 m).
        for (const auto& [key, indices] : groups) {
            if (indices.size() < 2U) {
                continue;
            }
            ++observedCreaseSplitPairs;
            const glm::vec3 referencePosition = masked.vertices[indices[0U]].positionChartMeters;
            for (std::size_t slot = 1U; slot < indices.size(); ++slot) {
                const float tearDistance =
                    glm::length(masked.vertices[indices[slot]].positionChartMeters - referencePosition);
                maximumCreaseTearMeters = std::max(maximumCreaseTearMeters, tearDistance);
            }
        }

        // (b) Count true welded open boundary edges across all 4 horizontal perimeter faces; interior creases get 0.
        std::map<std::pair<std::uint32_t, std::uint32_t>, std::uint32_t> directedWeldedEdges;
        for (std::size_t offset = 0U; offset + 2U < unmasked.surfaceTriangleIndexCount; offset += 3U) {
            const std::array<std::uint32_t, 3U> corners{
                weldedIdentifiers[unmasked.triangleIndices[offset]],
                weldedIdentifiers[unmasked.triangleIndices[offset + 1U]],
                weldedIdentifiers[unmasked.triangleIndices[offset + 2U]],
            };
            for (std::size_t slot = 0U; slot < 3U; ++slot) {
                if (corners[slot] != corners[(slot + 1U) % 3U]) {
                    ++directedWeldedEdges[{corners[slot], corners[(slot + 1U) % 3U]}];
                }
            }
        }
        const double lowSideBandMeters = 0.05 * grid.voxelSpacingMeters;
        const double highSideBandMeters = 1.05 * grid.voxelSpacingMeters;
        const double minimumEast = static_cast<double>(baseKey.originEastMeters);
        const double minimumSouth = static_cast<double>(baseKey.originSouthMeters);
        const double maximumEast = minimumEast + static_cast<double>(baseKey.brickEdgeMeters);
        const double maximumSouth = minimumSouth + static_cast<double>(baseKey.brickEdgeMeters);
        const auto isPerimeterBoundary = [&](std::uint32_t weldedIdentifier) noexcept {
            const glm::dvec3 point = weldedPositions[weldedIdentifier];
            return (point.x - minimumEast <= lowSideBandMeters) || (maximumEast - point.x <= highSideBandMeters) ||
                   (point.z - minimumSouth <= lowSideBandMeters) || (maximumSouth - point.z <= highSideBandMeters);
        };
        std::size_t expectedOpenBoundaryEdges = 0U;
        for (const auto& [edge, count] : directedWeldedEdges) {
            if (count == 1U && !directedWeldedEdges.contains({edge.second, edge.first}) &&
                isPerimeterBoundary(edge.first) && isPerimeterBoundary(edge.second)) {
                ++expectedOpenBoundaryEdges;
            }
        }
        const auto verifyMeshSkirts = [&](const VolumetricTerrainBrickMesh& candidateMesh) noexcept {
            const std::size_t appendedSkirtVertices = candidateMesh.vertices.size() - candidateMesh.surfaceVertexCount;
            bool skirtStrictlyVertical = true;
            for (std::size_t skirtIndex = candidateMesh.surfaceVertexCount; skirtIndex < candidateMesh.vertices.size();
                 ++skirtIndex) {
                const glm::vec3 skirtPosition = candidateMesh.vertices[skirtIndex].positionChartMeters;
                bool matchedVerticalTopVertex = false;
                for (std::size_t topIndex = 0U; topIndex < candidateMesh.surfaceVertexCount; ++topIndex) {
                    const glm::vec3 topPosition = candidateMesh.vertices[topIndex].positionChartMeters;
                    if (std::abs(skirtPosition.x - topPosition.x) < 1.0e-5f &&
                        std::abs(skirtPosition.z - topPosition.z) < 1.0e-5f &&
                        skirtPosition.y < topPosition.y - 2.35f) {
                        matchedVerticalTopVertex = true;
                        break;
                    }
                }
                if (!matchedVerticalTopVertex) {
                    skirtStrictlyVertical = false;
                    break;
                }
            }
            return !(expectedOpenBoundaryEdges > 0U &&
                     (appendedSkirtVertices == 0U || appendedSkirtVertices > expectedOpenBoundaryEdges * 2U)) &&
                   skirtStrictlyVertical;
        };
        if (!verifyMeshSkirts(unmasked) || !verifyMeshSkirts(masked)) {
            exactSkirtVertexCountMatched = false;
        }

        // (c) Post-skirt elevation bounds must enclose every vertex (including projected & skirt vertices).
        for (const VolumetricTerrainBrickMesh* candidateMesh : {&unmasked, &masked}) {
            for (const VolumetricTerrainVertex& vertex : candidateMesh->vertices) {
                if (vertex.positionChartMeters.y < candidateMesh->minimumElevationMeters - 1.0e-5f ||
                    vertex.positionChartMeters.y > candidateMesh->maximumElevationMeters + 1.0e-5f) {
                    boundsEnclosedAllVertices = false;
                    break;
                }
            }
        }
    }

    const bool passed = testedBricks > 0U && observedCreaseSplitPairs > 0U && maximumCreaseTearMeters == 0.0f &&
                        exactSkirtVertexCountMatched && boundsEnclosedAllVertices;
    std::printf(
        "[volumetric-terrain] creased-skirts bricks=%u splitPairs=%u maxTear=%.3e m exactSkirts=%d boundsOk=%d\n",
        testedBricks, observedCreaseSplitPairs, maximumCreaseTearMeters, exactSkirtVertexCountMatched ? 1 : 0,
        boundsEnclosedAllVertices ? 1 : 0);
    return passed;
}

[[nodiscard]] inline bool checkWatertightHorizontalAndVerticalBrickSeams() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto canyonPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                           .baseElevationMeters = 118.2,
                                                                           .eastSlopeGradient = 1.05,
                                                                           .coarseSiliciclasticMeters = 240.0f,
                                                                           .fineSiliciclasticMeters = 140.0f,
                                                                           .lithificationFraction = 0.88f,
                                                                           .brittleDamage = 0.40f,
                                                                       });

    const auto measureSeamGap = [](const std::vector<glm::dvec3>& firstBoundary,
                                   const std::vector<glm::dvec3>& secondBoundary, auto onSharedPlane) {
        double maximumGapMeters = 0.0;
        std::uint32_t matchedVertices = 0U;
        for (const glm::dvec3& firstPoint : firstBoundary) {
            if (!onSharedPlane(firstPoint)) {
                continue;
            }
            double nearestDistance = std::numeric_limits<double>::infinity();
            for (const glm::dvec3& secondPoint : secondBoundary) {
                nearestDistance = std::min(nearestDistance, glm::length(firstPoint - secondPoint));
            }
            maximumGapMeters = std::max(maximumGapMeters, nearestDistance);
            ++matchedVertices;
        }
        return std::pair{matchedVertices, maximumGapMeters};
    };

    const VolumetricTerrainColumnGrid rightProbeGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *canyonPlanet, testEarthRadiusMeters, 4, 0, 4U);
    const VolumetricTerrainColumnContext seamCenter = interpolateVolumetricTerrainColumn(rightProbeGrid, {4.0, 2.0});
    const VolumetricTerrainColumnContext rightMidpoint = interpolateVolumetricTerrainColumn(rightProbeGrid, {6.0, 2.0});
    const auto lowerElevationOrigin =
        static_cast<std::int32_t>(std::floor(rightMidpoint.solidBedElevationMeters / 4.0)) * 4 - 4;
    const std::int32_t middleElevationOrigin = lowerElevationOrigin + 4;
    const std::int32_t upperElevationOrigin = lowerElevationOrigin + 8;

    const VolumetricTerrainBrickMesh lowerLeftMesh = buildVolumetricTerrainBrickMesh(
        explorer, *canyonPlanet, testEarthRadiusMeters, {0, lowerElevationOrigin, 0, 4U, 0U});
    const VolumetricTerrainBrickMesh middleLeftMesh = buildVolumetricTerrainBrickMesh(
        explorer, *canyonPlanet, testEarthRadiusMeters, {0, middleElevationOrigin, 0, 4U, 0U});
    const VolumetricTerrainBrickMesh lowerRightMesh = buildVolumetricTerrainBrickMesh(
        explorer, *canyonPlanet, testEarthRadiusMeters, {4, lowerElevationOrigin, 0, 4U, 0U});
    const VolumetricTerrainBrickMesh middleRightMesh = buildVolumetricTerrainBrickMesh(
        explorer, *canyonPlanet, testEarthRadiusMeters, {4, middleElevationOrigin, 0, 4U, 0U});
    const VolumetricTerrainBrickMesh upperRightMesh = buildVolumetricTerrainBrickMesh(
        explorer, *canyonPlanet, testEarthRadiusMeters, {4, upperElevationOrigin, 0, 4U, 0U});

    const auto lowerLeftBoundary = collectBrickOpenBoundaryVertices(lowerLeftMesh, true);
    const auto middleLeftBoundary = collectBrickOpenBoundaryVertices(middleLeftMesh, true);
    auto leftBoundary = lowerLeftBoundary;
    leftBoundary.insert(leftBoundary.end(), middleLeftBoundary.begin(), middleLeftBoundary.end());
    const auto lowerRightBoundary = collectBrickOpenBoundaryVertices(lowerRightMesh, true);
    const auto middleRightBoundary = collectBrickOpenBoundaryVertices(middleRightMesh, true);
    auto rightBoundary = lowerRightBoundary;
    rightBoundary.insert(rightBoundary.end(), middleRightBoundary.begin(), middleRightBoundary.end());
    const auto upperRightBoundary = collectBrickOpenBoundaryVertices(upperRightMesh, true);

    const double seamLowerY = static_cast<double>(lowerElevationOrigin);
    const double seamMiddleY = static_cast<double>(middleElevationOrigin);
    const double seamUpperY = static_cast<double>(upperElevationOrigin);
    const auto [horizontalCount, horizontalGap] =
        measureSeamGap(leftBoundary, rightBoundary, [seamLowerY, seamMiddleY, seamUpperY](const glm::dvec3& point) {
            return std::abs(point.x - 4.0) < 0.30 && point.y > seamLowerY + 0.30 && point.y < seamUpperY - 0.30 &&
                   std::abs(point.y - seamMiddleY) > 0.30 && point.z > 0.30 && point.z < 3.70;
        });
    const auto measureVerticalPlane = [&](const std::vector<glm::dvec3>& lowerPlane,
                                          const std::vector<glm::dvec3>& upperPlane, double planeY, double minimumX,
                                          double maximumX) {
        return measureSeamGap(lowerPlane, upperPlane, [planeY, minimumX, maximumX](const glm::dvec3& point) {
            return std::abs(point.y - planeY) < 0.30 && point.x > minimumX && point.x < maximumX && point.z > 0.30 &&
                   point.z < 3.70;
        });
    };
    const auto [leftVerticalCount, leftVerticalGap] =
        measureVerticalPlane(lowerLeftBoundary, middleLeftBoundary, seamMiddleY, 0.30, 3.70);
    const auto [lowerRightVerticalCount, lowerRightVerticalGap] =
        measureVerticalPlane(lowerRightBoundary, middleRightBoundary, seamMiddleY, 4.30, 7.70);
    const auto [upperRightVerticalCount, upperRightVerticalGap] =
        measureVerticalPlane(middleRightBoundary, upperRightBoundary, seamUpperY, 4.30, 7.70);
    const std::uint32_t verticalCount = leftVerticalCount + lowerRightVerticalCount + upperRightVerticalCount;
    const double verticalGap = std::max({leftVerticalGap, lowerRightVerticalGap, upperRightVerticalGap});

    const bool passed = horizontalCount >= 8U && horizontalGap < 1.0e-4 && verticalCount >= 8U && verticalGap < 1.0e-4;
    std::printf(
        "[volumetric-terrain] brick-seams seamY=%.2f horiz=(%u verts, gap=%.3e m) vert=(%u verts, gap=%.3e m)\n",
        seamCenter.solidBedElevationMeters, horizontalCount, horizontalGap, verticalCount, verticalGap);
    return passed && checkCreasedCliffCoarseEdgeSkirts() && volumetricPerimeter::checkCoarsePerimeterBedProjection();
}

} // namespace derivean::engine::test::volumetricSeams
