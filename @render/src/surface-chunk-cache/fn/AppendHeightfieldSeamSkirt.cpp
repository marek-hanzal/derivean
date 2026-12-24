#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "surface-chunk-cache/fn/AppendWaterHeightfieldSeamSkirt.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);

} // namespace

void appendHeightfieldSeamSkirt(std::vector<glm::vec4>& wallWords, glm::vec4 chunk,
                                const SurfaceBorderSideDescriptor& descriptor, const SampledChunkCells* cells,
                                const SampledSurfaceCell* uniformCell, const SurfaceRelief& relief,
                                const PlanetarySurfaceRelief& planetary, const SurfaceExplorer& explorer,
                                double radiusMeters, bool usesLocalFlow, std::uint32_t& hintTriangleIndex,
                                const SurfaceChunkContinuousGrid* continuousGrid,
                                const ChunkMagmaCrustContext* magmaCrustOverride,
                                const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters) {
    const double spacingMeters = static_cast<double>(chunk.z) / cellsPerSide;
    const glm::dvec2 origin(chunk.x, chunk.y);
    const bool worldHasLiquidWater =
        planetary.hasAuthoritativeSurfaceWater ||
        (usesLocalFlow && relief.localFlow && relief.localFlow->fluidKind == SurfaceFlowFluidKind::Water);
    const bool neighborHasCombinedSeaIce =
        worldHasLiquidWater && neighborChunkMayContainFloatingSeaIce(chunk, descriptor, true, planetary, explorer,
                                                                     radiusMeters, hintTriangleIndex);
    const bool separateNeighborWater =
        worldHasLiquidWater && !neighborHasCombinedSeaIce && (chunk.z * 2.0f <= maximumTranslucentWaterChunkMeters);
    const ChunkMagmaCrustContext crustContext = magmaCrustOverride != nullptr
                                                    ? *magmaCrustOverride
                                                    : makeChunkMagmaCrustContext(relief, &planetary, radiusMeters);
    bool unusedAppliedCrust = false;

    struct SeamVertexSample {
        float elevationMeters = 0.0f;
        float waterElevationMeters = 0.0f;
        float temperatureKelvin = 0.0f;
        float packedAlbedo = 0.0f;
        SurfaceOpticalProperties opticalProperties{};
        bool hasWater = false;
    };

    const auto sampleVertex = [&](glm::ivec2 vertex) -> SeamVertexSample {
        const glm::dvec2 chartPoint = origin + glm::dvec2(vertex) * spacingMeters;
        const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
        double primaryElevationMeters = 0.0;
        const SurfaceMaterialSample primarySample = sampleStaticPlanetaryWithMagmaCrust(
            relief, planetary, direction, hintTriangleIndex, usesLocalFlow, crustContext, spacingMeters * 2.0, false,
            unusedAppliedCrust, primaryElevationMeters, regionalImpactCraters);
        const auto& ocean = primarySample.oceanSurfaceDecomposition;
        const bool vertexHasWater = ocean.hasWater || ocean.hasNearbyWaterSurface;
        const float vertexWaterElevation = static_cast<float>(
            ocean.hasWater
                ? (ocean.waterSurfaceReferenceElevationMeters + ocean.liquidWaveDisplacementMeters)
                : (ocean.hasNearbyWaterSurface ? ocean.waterSurfaceReferenceElevationMeters : primaryElevationMeters));
        if (separateNeighborWater && !isFloatingSeaIceHeightfieldSample(ocean)) {
            double opaqueElevationMeters = primaryElevationMeters;
            const SampledSurfaceCell opaqueCell = resolveOpaquePassCellFromMaterialSample(
                primarySample, primaryElevationMeters, false, false, nullptr, &opaqueElevationMeters);
            return SeamVertexSample{
                .elevationMeters = static_cast<float>(opaqueElevationMeters),
                .waterElevationMeters = vertexWaterElevation,
                .temperatureKelvin = opaqueCell.surfaceTemperatureKelvin,
                .packedAlbedo = opaqueCell.packedMatteAlbedo,
                .opticalProperties = opaqueCell.opticalProperties,
                .hasWater = vertexHasWater,
            };
        }
        return SeamVertexSample{
            .elevationMeters = static_cast<float>(primaryElevationMeters),
            .waterElevationMeters = vertexWaterElevation,
            .temperatureKelvin = primarySample.surfaceTemperatureKelvin,
            .packedAlbedo = packSurfaceMatteAlbedoToSafeFloat(
                primarySample.matteAlbedoRgb, computeSurfaceMaterialLiquidWaterFraction(primarySample),
                computeSurfaceMaterialContinuousWaterMeshFlag(primarySample),
                primarySample.opticalProperties.snowIceCover),
            .opticalProperties = primarySample.opticalProperties,
            .hasWater = vertexHasWater,
        };
    };

    int insideIndex = descriptor.insideStartIndex;
    SeamVertexSample firstSample = sampleVertex(descriptor.startVertex);
    for (int offset = 0; offset < cellsPerSide; offset += 2) {
        const glm::ivec2 firstCorner = descriptor.startVertex + offset * descriptor.tangentDirection;
        const glm::ivec2 middleCorner = firstCorner + descriptor.tangentDirection;
        const glm::ivec2 lastCorner = firstCorner + 2 * descriptor.tangentDirection;
        const SeamVertexSample lastSample = sampleVertex(lastCorner);
        const SeamVertexSample middleSample{
            .elevationMeters = 0.5f * (firstSample.elevationMeters + lastSample.elevationMeters),
            .waterElevationMeters = 0.5f * (firstSample.waterElevationMeters + lastSample.waterElevationMeters),
            .temperatureKelvin = 0.5f * (firstSample.temperatureKelvin + lastSample.temperatureKelvin),
            .packedAlbedo = lastSample.elevationMeters > firstSample.elevationMeters ? lastSample.packedAlbedo
                                                                                     : firstSample.packedAlbedo,
            .opticalProperties =
                blendSurfaceOpticalProperties(firstSample.opticalProperties, lastSample.opticalProperties, 0.5f),
            .hasWater = firstSample.hasWater || lastSample.hasWater,
        };
        const float neighborPackedTemperature = packSurfaceTemperatureAndAttributesToSafeFloat(
            middleSample.temperatureKelvin, middleSample.opticalProperties);

        const auto emitHalfSkirt = [&](glm::ivec2 segmentStart, glm::ivec2 segmentEnd,
                                       const SeamVertexSample& startSample, const SeamVertexSample& endSample,
                                       const SampledSurfaceCell& insideCell) {
            const float seamStartElevation = startSample.elevationMeters;
            const float seamEndElevation = endSample.elevationMeters;
            const float roofElevation = static_cast<float>(surfaceVoxelColumnElevationMeters(insideCell.column));
            const float insideAlbedo =
                insideCell.packedMatteAlbedo != 0.0f
                    ? insideCell.packedMatteAlbedo
                    : packSurfaceMatteAlbedoToSafeFloat(insideCell.matteAlbedoRgb, 0.0f, false,
                                                        insideCell.opticalProperties.snowIceCover);
            if (isPackedSurfaceContinuousLiquidWaterMesh(insideAlbedo)) {
                return;
            }
            const glm::vec2 slope = continuousGrid != nullptr
                                        ? 0.5f * (continuousGrid->evaluateCornerSlope(segmentStart) +
                                                  continuousGrid->evaluateCornerSlope(segmentEnd))
                                        : glm::vec2{0.0f, 0.0f};
            const glm::vec4 forwardGeomorph{seamStartElevation, seamEndElevation, slope.x, slope.y};
            const glm::vec4 reverseGeomorph{seamEndElevation, seamStartElevation, slope.x, slope.y};
            if (roofElevation > std::min(seamStartElevation, seamEndElevation)) {
                appendSlopedSurfaceWallPacked(wallWords, chunk, segmentStart, segmentEnd,
                                              std::min(roofElevation, seamStartElevation),
                                              std::min(roofElevation, seamEndElevation), roofElevation, roofElevation,
                                              packSurfaceTemperatureAndAttributesToSafeFloat(
                                                  insideCell.surfaceTemperatureKelvin, insideCell.opticalProperties),
                                              insideAlbedo, false, &forwardGeomorph);
            }
            if (std::max(seamStartElevation, seamEndElevation) > roofElevation) {
                const float higherSeamAlbedo =
                    seamEndElevation > seamStartElevation ? endSample.packedAlbedo : startSample.packedAlbedo;
                const bool splitUnderwaterClosureSkirt =
                    neighborHasCombinedSeaIce &&
                    (std::max(seamStartElevation, seamEndElevation) - roofElevation > 0.5f);
                if (splitUnderwaterClosureSkirt) {
                    // Keep the permanent underwater seabed closure skirt strictly 1 cm below waterline so it never
                    // pokes above Pass 2 water as black triangles, and paint any above-water 8 m sea-ice freeboard
                    // rim in the neighbor floe's snow-white albedo.
                    const float underwaterStartTop =
                        startSample.hasWater
                            ? std::clamp(startSample.waterElevationMeters - 0.01f, roofElevation, seamStartElevation)
                            : seamStartElevation;
                    const float underwaterEndTop =
                        endSample.hasWater
                            ? std::clamp(endSample.waterElevationMeters - 0.01f, roofElevation, seamEndElevation)
                            : seamEndElevation;
                    if (underwaterStartTop - roofElevation > 0.005f || underwaterEndTop - roofElevation > 0.005f) {
                        appendSlopedSurfaceWallPacked(
                            wallWords, chunk, segmentEnd, segmentStart, roofElevation, roofElevation, underwaterEndTop,
                            underwaterStartTop, neighborPackedTemperature, insideAlbedo, false, &reverseGeomorph, true);
                    }
                    if (seamStartElevation - underwaterStartTop > 0.005f ||
                        seamEndElevation - underwaterEndTop > 0.005f) {
                        appendSlopedSurfaceWallPacked(wallWords, chunk, segmentEnd, segmentStart, underwaterEndTop,
                                                      underwaterStartTop, std::max(underwaterEndTop, seamEndElevation),
                                                      std::max(underwaterStartTop, seamStartElevation),
                                                      neighborPackedTemperature, higherSeamAlbedo, false,
                                                      &reverseGeomorph, true);
                    }
                } else {
                    appendSlopedSurfaceWallPacked(
                        wallWords, chunk, segmentEnd, segmentStart, roofElevation, roofElevation,
                        std::max(roofElevation, seamEndElevation), std::max(roofElevation, seamStartElevation),
                        neighborPackedTemperature, higherSeamAlbedo, false, &reverseGeomorph, false);
                }
            }
        };
        const SampledSurfaceCell& firstInside =
            cells != nullptr ? (*cells)[static_cast<std::size_t>(insideIndex)] : *uniformCell;
        emitHalfSkirt(firstCorner, middleCorner, firstSample, middleSample, firstInside);
        insideIndex += descriptor.insideStride;
        const SampledSurfaceCell& secondInside =
            cells != nullptr ? (*cells)[static_cast<std::size_t>(insideIndex)] : *uniformCell;
        emitHalfSkirt(middleCorner, lastCorner, middleSample, lastSample, secondInside);
        insideIndex += descriptor.insideStride;
        firstSample = lastSample;
    }
}

} // namespace derivean::render::world
