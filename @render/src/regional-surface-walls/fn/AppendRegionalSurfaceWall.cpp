#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);

[[nodiscard]] glm::vec2 readStitchOffset(unsigned coarseEdges, glm::ivec2 vertex, float spacingMeters) noexcept {
    const bool stitchSouth = (vertex.y % 2) != 0 && ((vertex.x == 0 && (coarseEdges & westCoarseEdge)) ||
                                                     (vertex.x == cellsPerSide && (coarseEdges & eastCoarseEdge)));
    const bool stitchEast = (vertex.x % 2) != 0 && ((vertex.y == 0 && (coarseEdges & northCoarseEdge)) ||
                                                    (vertex.y == cellsPerSide && (coarseEdges & southCoarseEdge)));
    return glm::vec2(stitchEast, stitchSouth) * spacingMeters;
}

} // namespace

void appendRegionalSurfaceWall(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 start, glm::ivec2 end,
                               double lowerElevationMeters, double upperElevationMeters, float surfaceTemperatureKelvin,
                               glm::vec3 matteAlbedoRgb, float cavityOcclusion) {
    const auto coarseEdges = static_cast<unsigned>(chunk.w);
    const float spacingMeters = chunk.z / static_cast<float>(cellsPerSide);
    const auto startMeters = glm::vec2(chunk.x, chunk.y) + glm::vec2(start) * spacingMeters;
    const auto endMeters = glm::vec2(chunk.x, chunk.y) + glm::vec2(end) * spacingMeters;
    destination.emplace_back(startMeters, endMeters);
    destination.emplace_back(readStitchOffset(coarseEdges, start, spacingMeters),
                             readStitchOffset(coarseEdges, end, spacingMeters));
    destination.emplace_back(static_cast<float>(lowerElevationMeters), static_cast<float>(upperElevationMeters),
                             surfaceTemperatureKelvin, 0.0f);
    destination.emplace_back(matteAlbedoRgb, cavityOcclusion);
}

void appendExposedSurfaceWalls(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 start, glm::ivec2 end,
                               const SampledSurfaceCell& inside, const SampledSurfaceCell& outside) {
    if (inside.column == outside.column) {
        return;
    }
    const auto appendSide = [&](const SampledSurfaceCell& rock, const SampledSurfaceCell& neighbor, glm::ivec2 first,
                                glm::ivec2 second) {
        forEachExposedSurfaceWall(rock.column, neighbor.column, [&](std::int32_t bottomLayer, std::int32_t topLayer) {
            const bool insideOverhangCavity = hasSurfaceGap(neighbor.column) &&
                                              bottomLayer >= neighbor.column.floorLayer &&
                                              topLayer <= neighbor.column.ceilingLayer;
            appendRegionalSurfaceWall(destination, chunk, first, second, bottomLayer * surfaceVoxelHeightMeters,
                                      topLayer * surfaceVoxelHeightMeters, rock.surfaceTemperatureKelvin,
                                      rock.matteAlbedoRgb, insideOverhangCavity ? 1.0f : 0.0f);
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
