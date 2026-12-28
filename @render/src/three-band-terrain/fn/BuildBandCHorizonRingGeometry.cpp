#include "three-band-terrain/fn/BuildBandCHorizonRingGeometry.hpp"

#include "horizon-envelope-pyramid/fn/BuildCurvedHorizonRingMesh.hpp"
#include "horizon-envelope-pyramid/fn/BuildHorizonEnvelopePyramid.hpp"
#include "horizon-envelope-pyramid/fn/QueryHorizonEnvelopePyramid.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/PackVolumetricTerrainGpuVertices.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/BilinearGridStencil.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <limits>
#include <vector>

namespace derivean::render::world {
namespace {

struct HorizonOpticalCellRecord {
    glm::vec3 linearAlbedo{0.16f, 0.14f, 0.12f};
    engine::surfaceExplorer::SurfaceOpticalProperties opticalProperties{};
    float surfaceTemperatureKelvin = 285.0f;
    float snowIceCoverFraction = 0.0f;
    bool authoritativeMoltenPlate = false;
};

[[nodiscard]] HorizonOpticalCellRecord sampleInterpolatedOpticalGrid(
    const std::vector<HorizonOpticalCellRecord>& opticalGrid, std::uint32_t gridSide, double originEastMeters,
    double originSouthMeters, double cellSpacingMeters, double eastMeters, double southMeters) noexcept {
    const detail::BilinearGridStencil stencil = detail::computeBilinearGridStencil(
        gridSide, originEastMeters, originSouthMeters, cellSpacingMeters, eastMeters, southMeters, 0.5);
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

} // namespace

glm::dvec2 snapBandCHorizonRingCenterMeters(glm::dvec2 observerChartMeters) noexcept {
    return {std::round(observerChartMeters.x / bandCRingCenterSnapMeters) * bandCRingCenterSnapMeters,
            std::round(observerChartMeters.y / bandCRingCenterSnapMeters) * bandCRingCenterSnapMeters};
}

BuiltBandCHorizonRingPayload buildBandCHorizonRingGeometry(
    const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, double planetRadiusMeters,
    glm::dvec2 centerOriginChartMeters, glm::dvec3 solarDirectionChartUnit, core::WorkQueue* workQueue) {
    using namespace engine::horizonEnvelopePyramid;
    using namespace engine::surfaceExplorer;

    BuiltBandCHorizonRingPayload payload{.centerOriginChartMeters = centerOriginChartMeters};
    if (!planetary.grid || !(planetRadiusMeters > 0.0)) {
        return payload;
    }

    constexpr std::uint32_t gridSide = bandCPyramidBaseGridSize;
    const double cellSpacingMeters = (2.0 * bandCOuterHalfExtentMeters) / static_cast<double>(gridSide);
    const double originEastMeters = centerOriginChartMeters.x - bandCOuterHalfExtentMeters;
    const double originSouthMeters = centerOriginChartMeters.y - bandCOuterHalfExtentMeters;
    const std::size_t totalCells = static_cast<std::size_t>(gridSide) * static_cast<std::size_t>(gridSide);
    std::vector<double> baseElevationsMeters(totalCells, 0.0);
    std::vector<HorizonOpticalCellRecord> opticalCells(totalCells);

    const auto sampleRow = [&](std::size_t rowIndex) {
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        const double southMeters = originSouthMeters + (static_cast<double>(rowIndex) + 0.5) * cellSpacingMeters;
        for (std::uint32_t eastIndex = 0U; eastIndex < gridSide; ++eastIndex) {
            const double eastMeters = originEastMeters + (static_cast<double>(eastIndex) + 0.5) * cellSpacingMeters;
            const glm::dvec3 directionUnit = glm::normalize(surfaceDirectionToWorld(
                explorer, {eastMeters / planetRadiusMeters, 1.0, southMeters / planetRadiusMeters}));
            double elevationMeters = 0.0;
            const SurfaceMaterialSample sample =
                samplePlanetarySurfaceWithHint(planetary, directionUnit, triangleHint, &elevationMeters, nullptr,
                                               nullptr, false, nullptr, bandCSamplingFilterWidthMeters);
            const auto& ocean = sample.oceanSurfaceDecomposition;
            const bool hasSeaIce = ocean.seaIceConcentrationFraction > 0.05f || ocean.seaIceThicknessMeters > 0.01f;
            const bool submergedSurface = ocean.hasWater && !hasSeaIce &&
                                          std::isfinite(ocean.waterSurfaceReferenceElevationMeters) &&
                                          ocean.waterSurfaceReferenceElevationMeters > elevationMeters;
            const std::size_t slot = rowIndex * static_cast<std::size_t>(gridSide) + eastIndex;
            baseElevationsMeters[slot] =
                submergedSurface ? ocean.waterSurfaceReferenceElevationMeters : elevationMeters;
            HorizonOpticalCellRecord opticalRecord{
                .linearAlbedo = submergedSurface ? glm::vec3{0.015f, 0.042f, 0.085f} : sample.matteAlbedoRgb,
                .opticalProperties = sample.opticalProperties,
                .surfaceTemperatureKelvin = sample.surfaceTemperatureKelvin,
                .snowIceCoverFraction = sample.opticalProperties.snowIceCover,
                .authoritativeMoltenPlate = sample.hasNearbyMoltenFluid && sample.liquidMassFraction > 0.05f,
            };
            if (submergedSurface) {
                opticalRecord.opticalProperties.roughness = 0.18f;
                opticalRecord.opticalProperties.wetness = 1.0f;
            }
            opticalCells[slot] = opticalRecord;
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
        .maximumShadowConeRangeMeters = bandCOuterHalfExtentMeters,
    };
    payload.pyramid = buildHorizonEnvelopePyramid(specification, baseElevationsMeters, workQueue);
    if (payload.pyramid.levels.empty()) {
        return payload;
    }

    constexpr std::uint32_t perimeterCount = 4U * bandCInnerEdgeSubdivisions;
    std::vector<double> innerBoundaryElevationsMeters(perimeterCount, 0.0);
    std::uint32_t seamHint = invalidDelaunayTriangleHint;
    for (std::uint32_t perimeterIndex = 0U; perimeterIndex < perimeterCount; ++perimeterIndex) {
        const glm::dvec2 seamPoint =
            evaluateHorizonSquarePerimeterPoint(centerOriginChartMeters.x, centerOriginChartMeters.y,
                                                bandCInnerHalfExtentMeters, perimeterIndex, bandCInnerEdgeSubdivisions);
        const glm::dvec3 directionUnit = glm::normalize(surfaceDirectionToWorld(
            explorer, {seamPoint.x / planetRadiusMeters, 1.0, seamPoint.y / planetRadiusMeters}));
        double seamElevationMeters = 0.0;
        const SurfaceMaterialSample seamSample = samplePlanetarySurfaceWithHint(
            planetary, directionUnit, seamHint, &seamElevationMeters, nullptr, nullptr, true, nullptr, 1'024.0);
        const auto& ocean = seamSample.oceanSurfaceDecomposition;
        const bool seamHasSeaIce = ocean.seaIceConcentrationFraction > 0.05f || ocean.seaIceThicknessMeters > 0.01f;
        innerBoundaryElevationsMeters[perimeterIndex] =
            (ocean.hasWater && !seamHasSeaIce && std::isfinite(ocean.waterSurfaceReferenceElevationMeters) &&
             ocean.waterSurfaceReferenceElevationMeters > seamElevationMeters)
                ? ocean.waterSurfaceReferenceElevationMeters
                : seamElevationMeters;
    }

    const CurvedHorizonRingMesh ringMesh =
        buildCurvedHorizonRingMesh(payload.pyramid, bandCInnerHalfExtentMeters, bandCOuterHalfExtentMeters,
                                   bandCInnerEdgeSubdivisions, bandCRadialRingCount, innerBoundaryElevationsMeters);
    if (ringMesh.vertexPositionsMeters.empty() || ringMesh.triangleIndices.size() < 3U) {
        return payload;
    }

    const std::uint32_t totalRings = bandCRadialRingCount + 1U;
    const std::size_t totalVertices = ringMesh.vertexPositionsMeters.size();
    payload.vertices.resize(totalVertices);
    double maximumElevationMeters = -std::numeric_limits<double>::infinity();
    const bool hasSolarDirection = glm::dot(solarDirectionChartUnit, solarDirectionChartUnit) > 1.0e-8;
    const glm::dvec3 normalizedSolar =
        hasSolarDirection ? glm::normalize(solarDirectionChartUnit) : glm::dvec3{0.0, 1.0, 0.0};

    for (std::uint32_t ringIndex = 0U; ringIndex < totalRings; ++ringIndex) {
        const double ringFraction = static_cast<double>(ringIndex) / static_cast<double>(bandCRadialRingCount);
        const double ringHalfExtent = bandCInnerHalfExtentMeters *
                                      std::pow(bandCOuterHalfExtentMeters / bandCInnerHalfExtentMeters, ringFraction);
        for (std::uint32_t perimeterIndex = 0U; perimeterIndex < perimeterCount; ++perimeterIndex) {
            const std::size_t vertexIndex =
                static_cast<std::size_t>(ringIndex) * static_cast<std::size_t>(perimeterCount) + perimeterIndex;
            const glm::dvec2 planform =
                evaluateHorizonSquarePerimeterPoint(centerOriginChartMeters.x, centerOriginChartMeters.y,
                                                    ringHalfExtent, perimeterIndex, bandCInnerEdgeSubdivisions);
            const double elevationMeters = static_cast<double>(ringMesh.uncurvedEnvelopeElevationsMeters[vertexIndex]);
            maximumElevationMeters = std::max(maximumElevationMeters, elevationMeters);
            const float distantShadowVisibility =
                hasSolarDirection
                    ? static_cast<float>(evaluateDistantRidgeShadowVisibility(
                          payload.pyramid, planform.x, planform.y, elevationMeters, normalizedSolar, 180'000.0))
                    : 1.0f;
            const HorizonOpticalCellRecord optical = sampleInterpolatedOpticalGrid(
                opticalCells, gridSide, originEastMeters, originSouthMeters, cellSpacingMeters, planform.x, planform.y);
            const glm::vec2 encodedNormal = encodeOctahedralChartUnitNormal(ringMesh.vertexNormalsUnit[vertexIndex]);
            const float packedTemperature = packSurfaceTemperatureAndAttributesToSafeFloat(
                optical.surfaceTemperatureKelvin, optical.opticalProperties, optical.authoritativeMoltenPlate);
            const float packedAlbedo =
                packSurfaceMatteAlbedoToSafeFloat(optical.linearAlbedo, 0.0f, optical.snowIceCoverFraction);
            payload.vertices[vertexIndex] = HorizonRingGpuVertex{
                .positionChartAndDistantShadowVisibility = {static_cast<float>(planform.x),
                                                            static_cast<float>(elevationMeters),
                                                            static_cast<float>(planform.y), distantShadowVisibility},
                .octahedralNormalAndThermalAlbedo = {encodedNormal.x, encodedNormal.y, packedTemperature, packedAlbedo},
            };
        }
    }

    payload.triangleIndices = ringMesh.triangleIndices;
    payload.maximumRingElevationMeters = maximumElevationMeters;
    payload.valid = true;
    return payload;
}

} // namespace derivean::render::world
