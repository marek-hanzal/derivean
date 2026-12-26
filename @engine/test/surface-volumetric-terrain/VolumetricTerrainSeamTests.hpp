#pragma once

#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <utility>
#include <vector>

namespace derivean::engine::test::volumetricSeams {

using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::volumetricFixtures;

[[nodiscard]] inline bool checkWatertightHorizontalAndVerticalBrickSeams() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto canyonPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                           .baseElevationMeters = 120.0,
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
        sampleVolumetricTerrainColumnGrid(explorer, *canyonPlanet, testEarthRadiusMeters, 4, 0, 4U, {0.0, 0.0});
    const VolumetricTerrainColumnContext seamCenter = interpolateVolumetricTerrainColumn(rightProbeGrid, {4.0, 2.0});
    const VolumetricTerrainColumnContext rightMidpoint = interpolateVolumetricTerrainColumn(rightProbeGrid, {6.0, 2.0});
    const auto lowerElevationOrigin =
        static_cast<std::int32_t>(std::floor(rightMidpoint.solidBedElevationMeters / 4.0)) * 4 - 4;
    const std::int32_t middleElevationOrigin = lowerElevationOrigin + 4;
    const std::int32_t upperElevationOrigin = lowerElevationOrigin + 8;

    const VolumetricTerrainBrickMesh lowerLeftMesh = buildVolumetricTerrainBrickMesh(
        explorer, *canyonPlanet, testEarthRadiusMeters, {0.0, 0.0}, {0, lowerElevationOrigin, 0, 4U, 0U});
    const VolumetricTerrainBrickMesh middleLeftMesh = buildVolumetricTerrainBrickMesh(
        explorer, *canyonPlanet, testEarthRadiusMeters, {0.0, 0.0}, {0, middleElevationOrigin, 0, 4U, 0U});
    const VolumetricTerrainBrickMesh lowerRightMesh = buildVolumetricTerrainBrickMesh(
        explorer, *canyonPlanet, testEarthRadiusMeters, {0.0, 0.0}, {4, lowerElevationOrigin, 0, 4U, 0U});
    const VolumetricTerrainBrickMesh middleRightMesh = buildVolumetricTerrainBrickMesh(
        explorer, *canyonPlanet, testEarthRadiusMeters, {0.0, 0.0}, {4, middleElevationOrigin, 0, 4U, 0U});
    const VolumetricTerrainBrickMesh upperRightMesh = buildVolumetricTerrainBrickMesh(
        explorer, *canyonPlanet, testEarthRadiusMeters, {0.0, 0.0}, {4, upperElevationOrigin, 0, 4U, 0U});

    auto leftBoundary = collectBrickOpenBoundaryVertices(lowerLeftMesh);
    const auto middleLeftBoundary = collectBrickOpenBoundaryVertices(middleLeftMesh);
    leftBoundary.insert(leftBoundary.end(), middleLeftBoundary.begin(), middleLeftBoundary.end());
    auto rightBoundary = collectBrickOpenBoundaryVertices(lowerRightMesh);
    const auto middleRightBoundary = collectBrickOpenBoundaryVertices(middleRightMesh);
    rightBoundary.insert(rightBoundary.end(), middleRightBoundary.begin(), middleRightBoundary.end());
    const auto upperRightBoundary = collectBrickOpenBoundaryVertices(upperRightMesh);

    const double seamLowerY = static_cast<double>(lowerElevationOrigin);
    const double seamMiddleY = static_cast<double>(middleElevationOrigin);
    const double seamUpperY = static_cast<double>(upperElevationOrigin);
    const auto [horizontalCount, horizontalGap] =
        measureSeamGap(leftBoundary, rightBoundary, [seamLowerY, seamMiddleY, seamUpperY](const glm::dvec3& point) {
            return std::abs(point.x - 4.0) < 0.30 && point.y > seamLowerY + 0.30 && point.y < seamUpperY - 0.30 &&
                   std::abs(point.y - seamMiddleY) > 0.30 && point.z > 0.30 && point.z < 3.70;
        });
    const double verticalSeamY = static_cast<double>(upperElevationOrigin);
    const auto [verticalCount, verticalGap] =
        measureSeamGap(middleRightBoundary, upperRightBoundary, [verticalSeamY](const glm::dvec3& point) {
            return std::abs(point.y - verticalSeamY) < 0.30 && point.x > 4.30 && point.x < 7.70 && point.z > 0.30 &&
                   point.z < 3.70;
        });

    const bool passed = horizontalCount >= 8U && horizontalGap < 1.0e-4 && verticalCount >= 8U && verticalGap < 1.0e-4;
    std::printf(
        "[volumetric-terrain] brick-seams seamY=%.2f horiz=(%u verts, gap=%.3e m) vert=(%u verts, gap=%.3e m)\n",
        seamCenter.solidBedElevationMeters, horizontalCount, horizontalGap, verticalCount, verticalGap);
    return passed;
}

} // namespace derivean::engine::test::volumetricSeams
