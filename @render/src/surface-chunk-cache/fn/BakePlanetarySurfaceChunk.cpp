#include "surface-chunk-cache/fn/BakePlanetarySurfaceChunk.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/CheckWarmRegionalCascade.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBorderLine.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);

} // namespace

void bakePlanetarySurfaceChunk(CachedSurfaceChunkGeometry& output, const SurfaceChunkSampling& sampling,
                               const SurfaceRelief& relief, const PlanetarySurfaceRelief& planetary,
                               const SurfaceExplorer& explorer, double radiusMeters, bool ignoreLocalFlow) {
    const auto& [chunk, hintSeed, uniformCell] = sampling;
    const double spacingMeters = static_cast<double>(chunk.z) / cellsPerSide;
    const glm::dvec2 origin(chunk.x, chunk.y);
    const double borderPaddingMeters = 2.0 * spacingMeters;
    const bool touchesLocalFlow =
        !ignoreLocalFlow && relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow) &&
        chartBoundsOverlapLocalSurfaceFlow(*relief.localFlow, explorer, radiusMeters,
                                           origin - glm::dvec2{borderPaddingMeters},
                                           origin + glm::dvec2{static_cast<double>(chunk.z) + borderPaddingMeters});

    // Only the finest chunk level renders discrete voxels; every coarser level renders a continuous stitched
    // heightfield.
    if (chunk.z >= continuousHeightfieldMinimumChunkMeters) {
        bakeContinuousHeightfieldChunk(output, chunk, hintSeed, relief, planetary, explorer, radiusMeters,
                                       touchesLocalFlow);
        return;
    }

    const auto edgeFlags = static_cast<unsigned>(chunk.w);
    const bool bordersContinuousHeightfield = chunk.z * 2.0f >= continuousHeightfieldMinimumChunkMeters;
    const bool highSpeedFlight = isHighSpeedRegionalCascadeFlight(explorer);
    const bool usedNonBlockingFallback =
        highSpeedFlight && !hasWarmRegionalCascadeForChunk(planetary, explorer, radiusMeters, chunk);
    std::uint32_t hintTriangleIndex = hintSeed;
    if (uniformCell) {
        bakeUniformSurfaceChunk(output, chunk, *uniformCell);
        output.bakedWithNonBlockingFallback = usedNonBlockingFallback;
        if (bordersContinuousHeightfield) {
            for (const auto& descriptor : surfaceBorderSideDescriptors) {
                if (surfaceBorderSideIsOwned(edgeFlags, descriptor.sideBit) && (edgeFlags & descriptor.sideBit) != 0U) {
                    appendHeightfieldSeamSkirt(output.wallWords, chunk, descriptor, nullptr, &*uniformCell, relief,
                                               planetary, explorer, radiusMeters, touchesLocalFlow, hintTriangleIndex);
                }
            }
            updateEstimatedSurfaceChunkBytes(output);
        }
        return;
    }

    const auto readSurfaceCell = [&](glm::dvec2 centerCell) {
        const glm::dvec2 chartPoint = origin + centerCell * spacingMeters;
        const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
        const engine::regionalCrustCascade::RegionalCascadeSamplingOptions cascadeOptions{
            .anchorDistanceMeters = std::hypot(chartPoint.x, chartPoint.y),
            .forceAuthoritativeStageB = false,
            .allowNonBlockingVisualFallback = highSpeedFlight,
        };
        const auto sample =
            touchesLocalFlow
                ? sampleSurfaceReliefWithHint(relief, direction, hintTriangleIndex, nullptr, &cascadeOptions)
                : samplePlanetarySurfaceWithHint(planetary, direction, hintTriangleIndex, nullptr, &cascadeOptions);
        return SampledSurfaceCell{
            .column = sample.column,
            .surfaceTemperatureKelvin = sample.surfaceTemperatureKelvin,
            .matteAlbedoRgb = sample.matteAlbedoRgb,
            .packedMatteAlbedo = packSurfaceMatteAlbedoToSafeFloat(sample.matteAlbedoRgb),
            .stratigraphy =
                touchesLocalFlow ? StratigraphicWallProfile{} : makeStratigraphicWallProfile(sample.stratigraphy),
        };
    };

    SampledChunkCells cells{};
    constexpr std::size_t sideCells = static_cast<std::size_t>(cellsPerSide);
    for (std::size_t cellIndex = 0U; cellIndex < cells.size(); ++cellIndex) {
        const std::size_t column = cellIndex % sideCells;
        const std::size_t row = cellIndex / sideCells;
        cells[cellIndex] = readSurfaceCell(glm::dvec2{static_cast<double>(column), static_cast<double>(row)} + 0.5);
    }

    SurfaceChunkContinuousGrid continuousGrid{};
    continuousGrid.spacingMeters = static_cast<float>(spacingMeters);
    for (std::size_t row = 0U; row < heightfieldVerticesPerSide; ++row) {
        for (std::size_t column = 0U; column < heightfieldVerticesPerSide; ++column) {
            const glm::dvec2 chartPoint = origin + glm::dvec2{static_cast<double>(column) * spacingMeters,
                                                              static_cast<double>(row) * spacingMeters};
            const glm::dvec3 direction = computeSurfaceChartDirection(explorer, chartPoint, radiusMeters);
            const engine::regionalCrustCascade::RegionalCascadeSamplingOptions cascadeOptions{
                .anchorDistanceMeters = std::hypot(chartPoint.x, chartPoint.y),
                .forceAuthoritativeStageB = false,
                .allowNonBlockingVisualFallback = highSpeedFlight,
            };
            double continuousElevationMeters = 0.0;
            if (touchesLocalFlow) {
                static_cast<void>(sampleSurfaceReliefWithHint(relief, direction, hintTriangleIndex,
                                                              &continuousElevationMeters, &cascadeOptions));
            } else {
                static_cast<void>(samplePlanetarySurfaceWithHint(planetary, direction, hintTriangleIndex,
                                                                 &continuousElevationMeters, &cascadeOptions));
            }
            continuousGrid.cornerElevationsMeters[row * heightfieldVerticesPerSide + column] =
                static_cast<float>(continuousElevationMeters);
        }
    }

    const auto borderLines = populateOwnedSurfaceBorderLines(
        edgeFlags, bordersContinuousHeightfield,
        [&](const SurfaceBorderSideDescriptor& descriptor, int offset, int width) {
            const glm::ivec2 corner = descriptor.startVertex + offset * descriptor.tangentDirection;
            const glm::dvec2 center = glm::dvec2(corner) + (0.5 * width) * glm::dvec2(descriptor.tangentDirection +
                                                                                      descriptor.outwardDirection);
            return readSurfaceCell(center);
        });

    bakeSampledSurfaceChunk(output, chunk, cells, borderLines, radiusMeters, {}, &continuousGrid);
    output.bakedWithNonBlockingFallback = usedNonBlockingFallback;
    if (bordersContinuousHeightfield) {
        for (const auto& descriptor : surfaceBorderSideDescriptors) {
            if (surfaceBorderSideIsOwned(edgeFlags, descriptor.sideBit) && (edgeFlags & descriptor.sideBit) != 0U) {
                appendHeightfieldSeamSkirt(output.wallWords, chunk, descriptor, &cells, nullptr, relief, planetary,
                                           explorer, radiusMeters, touchesLocalFlow, hintTriangleIndex,
                                           &continuousGrid);
            }
        }
        updateEstimatedSurfaceChunkBytes(output);
    }
}

} // namespace derivean::render::world
