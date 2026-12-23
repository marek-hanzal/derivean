#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "surface-chunk-cache/fn/AppendWaterHeightfieldSeamSkirt.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/CheckHighSpeedSurfaceFlight.hpp"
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
    const bool highSpeedFlight = isHighSpeedSurfaceFlight(explorer);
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
    const auto sampleVertex = [&](glm::ivec2 vertex, float& temperatureOut, float& packedAlbedoOut) {
        const glm::dvec2 chartPoint = origin + glm::dvec2(vertex) * spacingMeters;
        const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
        const auto sample = sampleStaticPlanetaryDualStageWithMagmaCrust(
            relief, planetary, direction, hintTriangleIndex, PlanetaryCascadeEvaluationMode::StageCOnly,
            highSpeedFlight, usesLocalFlow, crustContext, spacingMeters * 2.0, false, unusedAppliedCrust,
            regionalImpactCraters);
        if (separateNeighborWater && !isFloatingSeaIceHeightfieldSample(sample.primary.oceanSurfaceDecomposition)) {
            double opaqueElevationMeters = sample.primaryElevationMeters;
            const SampledSurfaceCell opaqueCell = resolveOpaquePassCellFromMaterialSample(
                sample.primary, sample.primaryElevationMeters, false, false, nullptr, &opaqueElevationMeters);
            temperatureOut = opaqueCell.surfaceTemperatureKelvin;
            packedAlbedoOut = opaqueCell.packedMatteAlbedo;
            return static_cast<float>(opaqueElevationMeters);
        }
        temperatureOut = sample.primary.surfaceTemperatureKelvin;
        packedAlbedoOut = packSurfaceMatteAlbedoToSafeFloat(
            sample.primary.matteAlbedoRgb, computeSurfaceMaterialLiquidWaterFraction(sample.primary),
            computeSurfaceMaterialContinuousWaterMeshFlag(sample.primary));
        return static_cast<float>(sample.primaryElevationMeters);
    };

    int insideIndex = descriptor.insideStartIndex;
    for (int offset = 0; offset < cellsPerSide; offset += 2) {
        const glm::ivec2 firstCorner = descriptor.startVertex + offset * descriptor.tangentDirection;
        const glm::ivec2 middleCorner = firstCorner + descriptor.tangentDirection;
        const glm::ivec2 lastCorner = firstCorner + 2 * descriptor.tangentDirection;
        float firstTemperature = 0.0f;
        float firstAlbedo = 0.0f;
        float lastTemperature = 0.0f;
        float lastAlbedo = 0.0f;
        const float firstElevation = sampleVertex(firstCorner, firstTemperature, firstAlbedo);
        const float lastElevation = sampleVertex(lastCorner, lastTemperature, lastAlbedo);
        const float middleElevation = 0.5f * (firstElevation + lastElevation);
        const float neighborTemperature = 0.5f * (firstTemperature + lastTemperature);

        const auto emitHalfSkirt = [&](glm::ivec2 segmentStart, glm::ivec2 segmentEnd, float seamStartElevation,
                                       float seamEndElevation, const SampledSurfaceCell& insideCell) {
            const float roofElevation = static_cast<float>(surfaceVoxelColumnElevationMeters(insideCell.column));
            const float insideAlbedo = insideCell.packedMatteAlbedo != 0.0f
                                           ? insideCell.packedMatteAlbedo
                                           : packSurfaceMatteAlbedoToSafeFloat(insideCell.matteAlbedoRgb);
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
                appendSlopedSurfaceWallPacked(
                    wallWords, chunk, segmentStart, segmentEnd, std::min(roofElevation, seamStartElevation),
                    std::min(roofElevation, seamEndElevation), roofElevation, roofElevation,
                    insideCell.surfaceTemperatureKelvin, insideAlbedo, false, &forwardGeomorph);
            }
            if (std::max(seamStartElevation, seamEndElevation) > roofElevation) {
                const bool permanentClosureSkirt =
                    neighborHasCombinedSeaIce &&
                    (std::max(seamStartElevation, seamEndElevation) - roofElevation > 0.5f);
                appendSlopedSurfaceWallPacked(wallWords, chunk, segmentEnd, segmentStart, roofElevation, roofElevation,
                                              std::max(roofElevation, seamEndElevation),
                                              std::max(roofElevation, seamStartElevation), neighborTemperature,
                                              permanentClosureSkirt ? insideAlbedo : firstAlbedo, false,
                                              &reverseGeomorph, permanentClosureSkirt);
            }
        };
        const SampledSurfaceCell& firstInside =
            cells != nullptr ? (*cells)[static_cast<std::size_t>(insideIndex)] : *uniformCell;
        emitHalfSkirt(firstCorner, middleCorner, firstElevation, middleElevation, firstInside);
        insideIndex += descriptor.insideStride;
        const SampledSurfaceCell& secondInside =
            cells != nullptr ? (*cells)[static_cast<std::size_t>(insideIndex)] : *uniformCell;
        emitHalfSkirt(middleCorner, lastCorner, middleElevation, lastElevation, secondInside);
        insideIndex += descriptor.insideStride;
    }
}

} // namespace derivean::render::world
