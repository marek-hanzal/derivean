#pragma once

#include "horizon-envelope-pyramid/fn/EvaluateSphericalCurvature.hpp"
#include "horizon-envelope-pyramid/fn/QueryHorizonEnvelopePyramid.hpp"
#include "horizon-envelope-pyramid/schema/HorizonEnvelopePyramid.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "three-band-terrain/fn/BilinearGridStencil.hpp"
#include "three-band-terrain/schema/HorizonRingGpuVertex.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::world::detail {

struct HorizonOpticalCellRecord {
    glm::vec3 linearAlbedo{0.16f, 0.14f, 0.12f};
    engine::surfaceExplorer::SurfaceOpticalProperties opticalProperties{};
    float surfaceTemperatureKelvin = 285.0f;
    float snowIceCoverFraction = 0.0f;
    bool authoritativeMoltenPlate = false;
};

[[nodiscard]] inline HorizonOpticalCellRecord sampleInterpolatedOpticalGrid(
    const std::vector<HorizonOpticalCellRecord>& opticalGrid, std::uint32_t gridSide, double originEastMeters,
    double originSouthMeters, double cellSpacingMeters, double eastMeters, double southMeters) noexcept {
    const BilinearGridStencil stencil = computeBilinearGridStencil(gridSide, originEastMeters, originSouthMeters,
                                                                   cellSpacingMeters, eastMeters, southMeters, 0.5);
    const auto& cellZeroZero = opticalGrid[stencil.indexZeroZero];
    const auto& cellOneZero = opticalGrid[stencil.indexOneZero];
    const auto& cellZeroOne = opticalGrid[stencil.indexZeroOne];
    const auto& cellOneOne = opticalGrid[stencil.indexOneOne];

    HorizonOpticalCellRecord result{};
    result.linearAlbedo =
        stencil.weightZeroZero * cellZeroZero.linearAlbedo + stencil.weightOneZero * cellOneZero.linearAlbedo +
        stencil.weightZeroOne * cellZeroOne.linearAlbedo + stencil.weightOneOne * cellOneOne.linearAlbedo;
    result.surfaceTemperatureKelvin =
        stencil.blendScalar(cellZeroZero.surfaceTemperatureKelvin, cellOneZero.surfaceTemperatureKelvin,
                            cellZeroOne.surfaceTemperatureKelvin, cellOneOne.surfaceTemperatureKelvin);
    result.opticalProperties.roughness =
        stencil.blendScalar(cellZeroZero.opticalProperties.roughness, cellOneZero.opticalProperties.roughness,
                            cellZeroOne.opticalProperties.roughness, cellOneOne.opticalProperties.roughness);
    result.opticalProperties.wetness =
        stencil.blendScalar(cellZeroZero.opticalProperties.wetness, cellOneZero.opticalProperties.wetness,
                            cellZeroOne.opticalProperties.wetness, cellOneOne.opticalProperties.wetness);
    result.opticalProperties.snowIceCover =
        stencil.blendScalar(cellZeroZero.opticalProperties.snowIceCover, cellOneZero.opticalProperties.snowIceCover,
                            cellZeroOne.opticalProperties.snowIceCover, cellOneOne.opticalProperties.snowIceCover);
    result.snowIceCoverFraction =
        stencil.blendScalar(cellZeroZero.snowIceCoverFraction, cellOneZero.snowIceCoverFraction,
                            cellZeroOne.snowIceCoverFraction, cellOneOne.snowIceCoverFraction);
    result.authoritativeMoltenPlate = cellZeroZero.authoritativeMoltenPlate || cellOneZero.authoritativeMoltenPlate ||
                                      cellZeroOne.authoritativeMoltenPlate || cellOneOne.authoritativeMoltenPlate;
    return result;
}

// Evaluates authoritative surface elevation (including live bolide craters, coseismic scarps, and open water surface
// height) at each perimeter vertex of a Band C inner (65,536 m) or outer (262,144 m) square boundary ring.
[[nodiscard]] inline std::vector<double> sampleBandCPerimeterBoundaryElevations(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, glm::dvec2 centerOriginChartMeters, double boundaryHalfExtentMeters,
    std::uint32_t edgeSubdivisions, double filterWidthMeters) {
    using namespace engine::horizonEnvelopePyramid;
    using namespace engine::surfaceExplorer;

    const std::uint32_t perimeterCount = 4U * edgeSubdivisions;
    std::vector<double> elevationsMeters(perimeterCount, 0.0);
    std::uint32_t seamHint = invalidDelaunayTriangleHint;
    for (std::uint32_t perimeterIndex = 0U; perimeterIndex < perimeterCount; ++perimeterIndex) {
        const glm::dvec2 seamPoint =
            evaluateHorizonSquarePerimeterPoint(centerOriginChartMeters.x, centerOriginChartMeters.y,
                                                boundaryHalfExtentMeters, perimeterIndex, edgeSubdivisions);
        const glm::dvec3 directionUnit = glm::normalize(surfaceDirectionToWorld(
            explorer, {seamPoint.x / planetRadiusMeters, 1.0, seamPoint.y / planetRadiusMeters}));
        double seamElevationMeters = 0.0;
        const SurfaceMaterialSample seamSample = sampleSurfaceReliefWithHint(
            relief, directionUnit, seamHint, &seamElevationMeters, nullptr, nullptr, true, nullptr, filterWidthMeters);
        const auto& ocean = seamSample.oceanSurfaceDecomposition;
        const bool seamHasSeaIce = ocean.seaIceConcentrationFraction > 0.05f || ocean.seaIceThicknessMeters > 0.01f;
        elevationsMeters[perimeterIndex] =
            (ocean.hasWater && !seamHasSeaIce && std::isfinite(ocean.waterSurfaceReferenceElevationMeters) &&
             ocean.waterSurfaceReferenceElevationMeters > seamElevationMeters)
                ? ocean.waterSurfaceReferenceElevationMeters
                : seamElevationMeters;
    }
    return elevationsMeters;
}

// Appends a closed downward sealing skirt ring along either the Band C inner (facing inward toward Band B) or outer
// (facing outward toward far static heightfield chunks) boundary, preserving top-edge normals and optical channels.
inline void appendBandCRingPerimeterSkirt(std::vector<HorizonRingGpuVertex>& verticesInOut,
                                          std::vector<std::uint32_t>& indicesInOut, std::uint32_t topRingStartIndex,
                                          std::uint32_t perimeterCount, glm::dvec2 centerOriginChartMeters,
                                          float skirtDropMeters, bool faceInwardTowardCenter) {
    if (perimeterCount < 4U || !(skirtDropMeters > 0.0f) ||
        static_cast<std::size_t>(topRingStartIndex) + perimeterCount > verticesInOut.size()) {
        return;
    }
    const auto bottomRingStartIndex = static_cast<std::uint32_t>(verticesInOut.size());
    verticesInOut.reserve(verticesInOut.size() + perimeterCount);
    for (std::uint32_t perimeterIndex = 0U; perimeterIndex < perimeterCount; ++perimeterIndex) {
        HorizonRingGpuVertex bottomVertex = verticesInOut[topRingStartIndex + perimeterIndex];
        bottomVertex.positionChartAndDistantShadowVisibility.y -= skirtDropMeters;
        verticesInOut.push_back(bottomVertex);
    }

    indicesInOut.reserve(indicesInOut.size() + static_cast<std::size_t>(perimeterCount) * 6U);
    for (std::uint32_t perimeterIndex = 0U; perimeterIndex < perimeterCount; ++perimeterIndex) {
        const std::uint32_t nextPerimeter = (perimeterIndex + 1U) % perimeterCount;
        const std::uint32_t topFirst = topRingStartIndex + perimeterIndex;
        const std::uint32_t topSecond = topRingStartIndex + nextPerimeter;
        const std::uint32_t bottomFirst = bottomRingStartIndex + perimeterIndex;
        const std::uint32_t bottomSecond = bottomRingStartIndex + nextPerimeter;

        const glm::vec4 firstPosition = verticesInOut[topFirst].positionChartAndDistantShadowVisibility;
        const glm::vec4 secondPosition = verticesInOut[topSecond].positionChartAndDistantShadowVisibility;
        const glm::dvec3 vertexZero{firstPosition.x, firstPosition.y, firstPosition.z};
        const glm::dvec3 vertexOne{firstPosition.x, firstPosition.y - skirtDropMeters, firstPosition.z};
        const glm::dvec3 vertexTwo{secondPosition.x, secondPosition.y, secondPosition.z};
        const glm::dvec3 candidateNormal = glm::cross(vertexOne - vertexZero, vertexTwo - vertexZero);

        const glm::dvec2 edgeMidpoint{0.5 * (firstPosition.x + secondPosition.x),
                                      0.5 * (firstPosition.z + secondPosition.z)};
        const glm::dvec2 radialHorizontal = faceInwardTowardCenter ? (centerOriginChartMeters - edgeMidpoint)
                                                                   : (edgeMidpoint - centerOriginChartMeters);
        const glm::dvec3 desiredOutward{radialHorizontal.x, 0.0, radialHorizontal.y};
        if (glm::dot(candidateNormal, desiredOutward) >= 0.0) {
            indicesInOut.push_back(topFirst);
            indicesInOut.push_back(bottomFirst);
            indicesInOut.push_back(topSecond);
            indicesInOut.push_back(topSecond);
            indicesInOut.push_back(bottomFirst);
            indicesInOut.push_back(bottomSecond);
        } else {
            indicesInOut.push_back(topFirst);
            indicesInOut.push_back(topSecond);
            indicesInOut.push_back(bottomFirst);
            indicesInOut.push_back(topSecond);
            indicesInOut.push_back(bottomSecond);
            indicesInOut.push_back(bottomFirst);
        }
    }
}

} // namespace derivean::render::world::detail
