#include "three-band-terrain/fn/BuildBandCHorizonRingGeometry.hpp"

#include "horizon-envelope-pyramid/fn/BuildCurvedHorizonRingMesh.hpp"
#include "horizon-envelope-pyramid/fn/BuildHorizonEnvelopePyramid.hpp"
#include "horizon-envelope-pyramid/fn/QueryHorizonEnvelopePyramid.hpp"
#include "planet-surface/fn/PackSurfaceAlbedo.hpp"
#include "planet-surface/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/PackVolumetricTerrainGpuVertices.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/EvaluateThreeBandArchetypeNode.hpp"
#include "three-band-terrain/fn/InternalBandCSkirtsAndShadows.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <limits>
#include <vector>

namespace derivean::render::world {
namespace {

constexpr double bandCDistantShadowRayRangeMeters = 180'000.0;
constexpr float bandCInnerPerimeterSkirtDropMeters = 320.0f;
constexpr float bandCOuterPerimeterSkirtDropMeters = 480.0f;

} // namespace

glm::dvec2 snapBandCHorizonRingCenterMeters(glm::dvec2 observerChartMeters) noexcept {
    return {std::round(observerChartMeters.x / bandCRingCenterSnapMeters) * bandCRingCenterSnapMeters,
            std::round(observerChartMeters.y / bandCRingCenterSnapMeters) * bandCRingCenterSnapMeters};
}

void refreshBandCHorizonSolarShadows(BuiltBandCHorizonRingPayload& payload, glm::dvec3 solarDirectionChartUnit,
                                     core::WorkQueue* workQueue) {
    if (!payload.valid || payload.pyramid.levels.empty() || payload.ringSurfaceVertexCount == 0U ||
        payload.ringSurfaceVertexCount > payload.vertices.size()) {
        return;
    }
    const bool hasSolarDirection = glm::dot(solarDirectionChartUnit, solarDirectionChartUnit) > 1.0e-8;
    const glm::dvec3 normalizedSolar =
        hasSolarDirection ? glm::normalize(solarDirectionChartUnit) : glm::dvec3{0.0, 1.0, 0.0};
    const auto updateVertex = [&](std::size_t vertexIndex) {
        glm::vec4& positionAndVisibility = payload.vertices[vertexIndex].positionChartAndDistantShadowVisibility;
        positionAndVisibility.w =
            hasSolarDirection
                ? static_cast<float>(engine::horizonEnvelopePyramid::evaluateDistantRidgeShadowVisibility(
                      payload.pyramid, static_cast<double>(positionAndVisibility.x),
                      static_cast<double>(positionAndVisibility.z), static_cast<double>(positionAndVisibility.y),
                      normalizedSolar, bandCDistantShadowRayRangeMeters))
                : 1.0f;
    };
    if (workQueue != nullptr && payload.ringSurfaceVertexCount >= 256U) {
        workQueue->runBatch(payload.ringSurfaceVertexCount, updateVertex);
    } else {
        for (std::size_t vertexIndex = 0U; vertexIndex < payload.ringSurfaceVertexCount; ++vertexIndex) {
            updateVertex(vertexIndex);
        }
    }

    const std::size_t perimeterCount = payload.perimeterVertexCount;
    const std::size_t innerSkirtStart = payload.ringSurfaceVertexCount;
    const std::size_t outerTopStart =
        payload.ringSurfaceVertexCount >= perimeterCount ? (payload.ringSurfaceVertexCount - perimeterCount) : 0U;
    const std::size_t outerSkirtStart = innerSkirtStart + perimeterCount;
    if (perimeterCount > 0U && outerSkirtStart + perimeterCount <= payload.vertices.size()) {
        for (std::size_t perimeterIndex = 0U; perimeterIndex < perimeterCount; ++perimeterIndex) {
            payload.vertices[innerSkirtStart + perimeterIndex].positionChartAndDistantShadowVisibility.w =
                payload.vertices[perimeterIndex].positionChartAndDistantShadowVisibility.w;
            payload.vertices[outerSkirtStart + perimeterIndex].positionChartAndDistantShadowVisibility.w =
                payload.vertices[outerTopStart + perimeterIndex].positionChartAndDistantShadowVisibility.w;
        }
    }
}

BuiltBandCHorizonRingPayload buildBandCHorizonRingGeometry(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                           const engine::surfaceExplorer::SurfaceRelief& relief,
                                                           double planetRadiusMeters,
                                                           glm::dvec2 centerOriginChartMeters,
                                                           glm::dvec3 solarDirectionChartUnit,
                                                           core::WorkQueue* workQueue, double innerHalfExtentMeters,
                                                           double outerHalfExtentMeters) {
    using namespace engine::horizonEnvelopePyramid;
    using namespace engine::surfaceExplorer;

    const double resolvedInnerHalfExtentMeters =
        innerHalfExtentMeters > 0.0 ? innerHalfExtentMeters : bandCAlignedInnerHalfExtentMeters;
    const double resolvedOuterHalfExtentMeters =
        outerHalfExtentMeters > resolvedInnerHalfExtentMeters
            ? outerHalfExtentMeters
            : engine::threeBandTerrain::computeAdaptiveBandCOuterHalfExtentMeters(planetRadiusMeters,
                                                                                  explorer.altitudeMeters);

    BuiltBandCHorizonRingPayload payload{
        .centerOriginChartMeters = centerOriginChartMeters,
        .innerHalfExtentMeters = resolvedInnerHalfExtentMeters,
        .outerHalfExtentMeters = resolvedOuterHalfExtentMeters,
    };
    if (!relief.planetaryCells || !relief.planetaryCells->grid || !(planetRadiusMeters > 0.0)) {
        return payload;
    }

    const PlanetarySurfaceRelief& planetary = *relief.planetaryCells;
    constexpr std::uint32_t gridSide = bandCPyramidBaseGridSize;
    const double cellSpacingMeters = (2.0 * resolvedOuterHalfExtentMeters) / static_cast<double>(gridSide);
    const double originEastMeters = centerOriginChartMeters.x - resolvedOuterHalfExtentMeters;
    const double originSouthMeters = centerOriginChartMeters.y - resolvedOuterHalfExtentMeters;
    const std::size_t totalCells = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    std::vector<double> baseElevationsMeters(totalCells, 0.0);
    std::vector<detail::HorizonOpticalCellRecord> opticalCells(totalCells);

    const auto sampleRow = [&](std::size_t rowIndex) {
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        const double southMeters = originSouthMeters + (static_cast<double>(rowIndex) + 0.5) * cellSpacingMeters;
        for (std::uint32_t eastIndex = 0U; eastIndex < gridSide; ++eastIndex) {
            const double eastMeters = originEastMeters + (static_cast<double>(eastIndex) + 0.5) * cellSpacingMeters;
            const glm::dvec3 directionUnit = glm::normalize(surfaceDirectionToWorld(
                explorer, {eastMeters / planetRadiusMeters, 1.0, southMeters / planetRadiusMeters}));
            double elevationMeters = 0.0;
            const SurfaceMaterialSample sample =
                sampleSurfaceReliefWithHint(relief, directionUnit, triangleHint, &elevationMeters, nullptr, nullptr,
                                            false, nullptr, bandCSamplingFilterWidthMeters);
            const detail::EvaluatedThreeBandArchetypeNode evaluatedNode = detail::evaluateBandCArchetypeNode(
                sample, directionUnit, planetRadiusMeters, planetary.planetSeed, elevationMeters);
            const std::size_t slot = rowIndex * static_cast<std::size_t>(gridSide) + eastIndex;
            baseElevationsMeters[slot] = evaluatedNode.elevationMeters;
            opticalCells[slot] = detail::HorizonOpticalCellRecord{
                .linearAlbedo = evaluatedNode.linearAlbedoRgb,
                .opticalProperties = evaluatedNode.opticalProperties,
                .surfaceTemperatureKelvin = evaluatedNode.surfaceTemperatureKelvin,
                .snowIceCoverFraction = evaluatedNode.snowIceCoverFraction,
                .authoritativeMoltenPlate = evaluatedNode.authoritativeMoltenPlate,
            };
        }
    };
    if (workQueue != nullptr) {
        workQueue->runBatch(gridSide, sampleRow);
    } else {
        for (std::size_t rowIndex = 0U; rowIndex < gridSide; ++rowIndex) {
            sampleRow(rowIndex);
        }
    }

    const HorizonEnvelopePyramidSpecification specification{
        .centerOriginEastMeters = centerOriginChartMeters.x,
        .centerOriginSouthMeters = centerOriginChartMeters.y,
        .baseCellSpacingMeters = cellSpacingMeters,
        .baseGridSideCells = gridSide,
        .planetRadiusMeters = planetRadiusMeters,
        .azimuthSectorCount = defaultHorizonAzimuthSectorCount,
        .maximumShadowConeRangeMeters = resolvedOuterHalfExtentMeters,
    };
    payload.pyramid = buildHorizonEnvelopePyramid(specification, baseElevationsMeters, workQueue);
    if (payload.pyramid.levels.empty()) {
        return payload;
    }

    const std::vector<double> innerBoundaryElevationsMeters = detail::sampleBandCPerimeterBoundaryElevations(
        explorer, relief, planetRadiusMeters, centerOriginChartMeters, resolvedInnerHalfExtentMeters,
        bandCInnerEdgeSubdivisions, 1'024.0);
    const std::vector<double> outerBoundaryElevationsMeters = detail::sampleBandCPerimeterBoundaryElevations(
        explorer, relief, planetRadiusMeters, centerOriginChartMeters, resolvedOuterHalfExtentMeters,
        bandCInnerEdgeSubdivisions, 4'096.0);

    const CurvedHorizonRingMesh ringMesh = buildCurvedHorizonRingMesh(
        payload.pyramid, resolvedInnerHalfExtentMeters, resolvedOuterHalfExtentMeters, bandCInnerEdgeSubdivisions,
        bandCRadialRingCount, innerBoundaryElevationsMeters, outerBoundaryElevationsMeters);
    if (ringMesh.vertexPositionsMeters.empty() || ringMesh.triangleIndices.size() < 3U) {
        return payload;
    }

    constexpr std::uint32_t perimeterCount = 4U * bandCInnerEdgeSubdivisions;
    const std::uint32_t totalRings = bandCRadialRingCount + 1U;
    const std::size_t totalSurfaceVertices = ringMesh.vertexPositionsMeters.size();
    payload.vertices.resize(totalSurfaceVertices);
    double maximumElevationMeters = -std::numeric_limits<double>::infinity();

    for (std::uint32_t ringIndex = 0U; ringIndex < totalRings; ++ringIndex) {
        const double ringFraction = static_cast<double>(ringIndex) / static_cast<double>(bandCRadialRingCount);
        const double ringHalfExtent =
            resolvedInnerHalfExtentMeters *
            std::pow(resolvedOuterHalfExtentMeters / resolvedInnerHalfExtentMeters, ringFraction);
        for (std::uint32_t perimeterIndex = 0U; perimeterIndex < perimeterCount; ++perimeterIndex) {
            const std::size_t vertexIndex =
                static_cast<std::size_t>(ringIndex) * static_cast<std::size_t>(perimeterCount) + perimeterIndex;
            const glm::dvec2 planform =
                evaluateHorizonSquarePerimeterPoint(centerOriginChartMeters.x, centerOriginChartMeters.y,
                                                    ringHalfExtent, perimeterIndex, bandCInnerEdgeSubdivisions);
            const double elevationMeters = static_cast<double>(ringMesh.uncurvedEnvelopeElevationsMeters[vertexIndex]);
            maximumElevationMeters = std::max(maximumElevationMeters, elevationMeters);
            const detail::HorizonOpticalCellRecord optical = detail::sampleInterpolatedOpticalGrid(
                opticalCells, gridSide, originEastMeters, originSouthMeters, cellSpacingMeters, planform.x, planform.y);
            const glm::vec2 encodedNormal = encodeOctahedralChartUnitNormal(ringMesh.vertexNormalsUnit[vertexIndex]);
            const float packedTemperature = packSurfaceTemperatureAndAttributesToSafeFloat(
                optical.surfaceTemperatureKelvin, optical.opticalProperties, optical.authoritativeMoltenPlate);
            const float packedAlbedo =
                packSurfaceMatteAlbedoToSafeFloat(optical.linearAlbedo, 0.0f, optical.snowIceCoverFraction);
            payload.vertices[vertexIndex] = HorizonRingGpuVertex{
                .positionChartAndDistantShadowVisibility = {static_cast<float>(planform.x),
                                                            static_cast<float>(elevationMeters),
                                                            static_cast<float>(planform.y), 1.0f},
                .octahedralNormalAndThermalAlbedo = {encodedNormal.x, encodedNormal.y, packedTemperature, packedAlbedo},
            };
        }
    }

    payload.ringSurfaceVertexCount = static_cast<std::uint32_t>(totalSurfaceVertices);
    payload.perimeterVertexCount = perimeterCount;
    payload.triangleIndices = ringMesh.triangleIndices;
    detail::appendBandCRingPerimeterSkirt(payload.vertices, payload.triangleIndices, 0U, perimeterCount,
                                          centerOriginChartMeters, bandCInnerPerimeterSkirtDropMeters, true);
    const std::uint32_t outerRingStart = bandCRadialRingCount * perimeterCount;
    detail::appendBandCRingPerimeterSkirt(payload.vertices, payload.triangleIndices, outerRingStart, perimeterCount,
                                          centerOriginChartMeters, bandCOuterPerimeterSkirtDropMeters, false);
    payload.maximumRingElevationMeters = maximumElevationMeters;
    payload.valid = true;
    refreshBandCHorizonSolarShadows(payload, solarDirectionChartUnit, workQueue);
    return payload;
}

} // namespace derivean::render::world
