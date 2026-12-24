#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"

#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "regional-surface-walls/fn/StratigraphicWallSpans.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);
constexpr std::uint32_t maximumPackedWallHeightLayers = 131071U;
constexpr std::uint32_t cavityOcclusionAttributeBit = 1U << 21U;
constexpr std::uint32_t permanentWaterClosureSkirtAttributeBit = 1U << 22U;
constexpr std::uint32_t packedSafeFloatExponentTag = 0x20000000U;

} // namespace

std::uint32_t readSurfaceWallVertexStitchBits(unsigned coarseEdges, glm::ivec2 vertex) noexcept {
    const bool stitchSouth =
        (vertex.y % 2) != 0 && ((vertex.x == 0 && (coarseEdges & westCoarseEdge) != 0U) ||
                                (vertex.x == cellsPerSide && (coarseEdges & eastCoarseEdge) != 0U));
    const bool stitchEast =
        (vertex.x % 2) != 0 && ((vertex.y == 0 && (coarseEdges & northCoarseEdge) != 0U) ||
                                (vertex.y == cellsPerSide && (coarseEdges & southCoarseEdge) != 0U));
    return (stitchEast ? 1U : 0U) | (stitchSouth ? 2U : 0U);
}

void appendSlopedSurfaceWallPacked(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 start,
                                   glm::ivec2 end, float startLowerMeters, float endLowerMeters, float startUpperMeters,
                                   float endUpperMeters, float packedTemperatureAndAttributes, float packedMatteAlbedo,
                                   bool insideOverhangCavity, const glm::vec4* geomorphWord,
                                   bool permanentWaterClosureSkirt) {
    const auto coarseEdges = static_cast<unsigned>(chunk.w);
    const float spacingMeters = chunk.z / static_cast<float>(cellsPerSide);
    const auto startMeters = glm::vec2(chunk.x, chunk.y) + glm::vec2(start) * spacingMeters;
    const auto endMeters = glm::vec2(chunk.x, chunk.y) + glm::vec2(end) * spacingMeters;
    const std::uint32_t stitchBits =
        readSurfaceWallVertexStitchBits(coarseEdges, start) | (readSurfaceWallVertexStitchBits(coarseEdges, end) << 2U);
    const float peakHeightMeters =
        std::max(std::abs(startUpperMeters - startLowerMeters), std::abs(endUpperMeters - endLowerMeters));
    const auto rawLayers =
        static_cast<std::int64_t>(std::llround(static_cast<double>(peakHeightMeters) * surfaceCellsPerMeter));
    const std::uint32_t clampedLayers = static_cast<std::uint32_t>(
        std::clamp<std::int64_t>(rawLayers, 0, static_cast<std::int64_t>(maximumPackedWallHeightLayers)));
    const std::uint32_t packedAttributes = packedSafeFloatExponentTag | stitchBits | (clampedLayers << 4U) |
                                           (insideOverhangCavity ? cavityOcclusionAttributeBit : 0U) |
                                           (permanentWaterClosureSkirt ? permanentWaterClosureSkirtAttributeBit : 0U);
    const glm::vec4 resolvedGeomorphWord = geomorphWord != nullptr
                                               ? *geomorphWord
                                               : glm::vec4{0.5f * (startLowerMeters + startUpperMeters),
                                                           0.5f * (endLowerMeters + endUpperMeters), 0.0f, 0.0f};

    destination.emplace_back(startMeters, endMeters);
    destination.emplace_back(startLowerMeters, endLowerMeters, startUpperMeters, endUpperMeters);
    destination.emplace_back(packedTemperatureAndAttributes, packedMatteAlbedo, spacingMeters,
                             std::bit_cast<float>(packedAttributes));
    destination.push_back(resolvedGeomorphWord);
}

void appendRegionalSurfaceWallPacked(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 start,
                                     glm::ivec2 end, double lowerElevationMeters, double upperElevationMeters,
                                     float packedTemperatureAndAttributes, float packedMatteAlbedo,
                                     bool insideOverhangCavity, const glm::vec4* geomorphWord) {
    const float lowerMeters = static_cast<float>(lowerElevationMeters);
    const float upperMeters = static_cast<float>(upperElevationMeters);
    appendSlopedSurfaceWallPacked(destination, chunk, start, end, lowerMeters, lowerMeters, upperMeters, upperMeters,
                                  packedTemperatureAndAttributes, packedMatteAlbedo, insideOverhangCavity,
                                  geomorphWord);
}

void appendRegionalSurfaceWall(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 start, glm::ivec2 end,
                               double lowerElevationMeters, double upperElevationMeters, float surfaceTemperatureKelvin,
                               glm::vec3 matteAlbedoRgb, float cavityOcclusion) {
    appendRegionalSurfaceWallPacked(destination, chunk, start, end, lowerElevationMeters, upperElevationMeters,
                                    packSurfaceTemperatureAndAttributesToSafeFloat(surfaceTemperatureKelvin),
                                    packSurfaceMatteAlbedoToSafeFloat(matteAlbedoRgb), cavityOcclusion > 0.5f);
}

void appendExposedSurfaceWalls(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 start, glm::ivec2 end,
                               const SampledSurfaceCell& inside, const SampledSurfaceCell& outside) {
    if (inside.column == outside.column ||
        (isSurfaceCellContinuousLiquidWater(inside) && isSurfaceCellContinuousLiquidWater(outside))) {
        return;
    }
    const auto appendSide = [&](const SampledSurfaceCell& rock, const SampledSurfaceCell& neighbor, glm::ivec2 first,
                                glm::ivec2 second) {
        forEachExposedSurfaceWall(rock.column, neighbor.column, [&](std::int32_t bottomLayer, std::int32_t topLayer) {
            const bool insideOverhangCavity = hasSurfaceGap(neighbor.column) &&
                                              bottomLayer >= neighbor.column.floorLayer &&
                                              topLayer <= neighbor.column.ceilingLayer;
            forEachStratigraphicWallBand(rock, bottomLayer, topLayer,
                                         [&](std::int32_t bandBottom, std::int32_t bandTop, float bandPackedAlbedo) {
                                             appendRegionalSurfaceWallPacked(
                                                 destination, chunk, first, second,
                                                 bandBottom * surfaceVoxelHeightMeters,
                                                 bandTop * surfaceVoxelHeightMeters,
                                                 packSurfaceTemperatureAndAttributesToSafeFloat(
                                                     rock.surfaceTemperatureKelvin, rock.opticalProperties),
                                                 bandPackedAlbedo, insideOverhangCavity);
                                         });
        });
    };
    appendSide(inside, outside, start, end);
    appendSide(outside, inside, end, start);
}

void appendInteriorSurfaceWalls(std::vector<glm::vec4>& destination, glm::vec4 chunk, const SampledChunkCells& cells) {
    std::size_t index = 0U;
    for (int south = 0; south < cellsPerSide; ++south) {
        for (int east = 0; east < cellsPerSide; ++east, ++index) {
            if (east + 1 < cellsPerSide) {
                appendExposedSurfaceWalls(destination, chunk, {east + 1, south + 1}, {east + 1, south}, cells[index],
                                          cells[index + 1U]);
            }
            if (south + 1 < cellsPerSide) {
                appendExposedSurfaceWalls(destination, chunk, {east, south + 1}, {east + 1, south + 1}, cells[index],
                                          cells[index + cellsPerSide]);
            }
        }
    }
}

} // namespace derivean::render::world
