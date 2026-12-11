#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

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
                               double lowerElevationMeters, double upperElevationMeters,
                               float surfaceTemperatureKelvin) {
    const auto coarseEdges = static_cast<unsigned>(chunk.w);
    const float spacingMeters = chunk.z / static_cast<float>(cellsPerSide);
    const auto startMeters = glm::vec2(chunk.x, chunk.y) + glm::vec2(start) * spacingMeters;
    const auto endMeters = glm::vec2(chunk.x, chunk.y) + glm::vec2(end) * spacingMeters;
    destination.emplace_back(startMeters, endMeters);
    destination.emplace_back(readStitchOffset(coarseEdges, start, spacingMeters),
                             readStitchOffset(coarseEdges, end, spacingMeters));
    destination.emplace_back(static_cast<float>(lowerElevationMeters), static_cast<float>(upperElevationMeters),
                             surfaceTemperatureKelvin, 0.0f);
}

} // namespace derivean::render::world
