#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <cstddef>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);

void appendGapRecord(std::vector<glm::vec4>& gapWords, glm::vec4 chunk, std::size_t cellIndex,
                     const SampledSurfaceCell& cell) {
    const float packedCeilingAlbedo = resolveSampledCellPackedAlbedo(cell);
    const float packedFloorAlbedo = cell.packedGapFloorAlbedo != 0.0f ? cell.packedGapFloorAlbedo : packedCeilingAlbedo;
    gapWords.push_back(chunk);
    gapWords.emplace_back(static_cast<float>(cell.column.floorLayer * surfaceVoxelHeightMeters),
                          static_cast<float>(cell.column.ceilingLayer * surfaceVoxelHeightMeters),
                          packSampledCellTemperatureWord(cell), static_cast<float>(cellIndex));
    gapWords.emplace_back(packedFloorAlbedo, packedCeilingAlbedo, 0.0f, 1.0f);
}

} // namespace

void updateEstimatedSurfaceChunkBytes(CachedSurfaceChunkGeometry& output) noexcept {
    const std::size_t vectorWords =
        output.heightfieldRoofWords.capacity() + output.gapWords.capacity() + output.waterSurfaceWords.capacity();
    output.estimatedBytes = sizeof(CachedSurfaceChunkGeometry) + vectorWords * sizeof(glm::vec4);
}

void bakeUniformSurfaceChunk(CachedSurfaceChunkGeometry& output, glm::vec4 chunk, const SampledSurfaceCell& cell) {
    output.heightfieldRoofWords.clear();
    output.gapWords.clear();
    output.waterSurfaceWords.clear();
    output.waterSurfaceHasDryShorelineVertex = false;
    output.omitOpaqueRoofPass = false;
    output.bakedWithNonBlockingFallback = false;
    const bool joinsFinerRoof = (static_cast<unsigned>(chunk.w) >> 4U) != 0U;
    output.roofKind = joinsFinerRoof ? SurfaceChunkRoofKind::Transition : SurfaceChunkRoofKind::Uniform;
    const float packedAlbedo = resolveSampledCellPackedAlbedo(cell);
    output.uniformRoofWords[0] = chunk;
    output.uniformRoofWords[1] = {static_cast<float>(surfaceVoxelColumnElevationMeters(cell.column)),
                                  packSampledCellTemperatureWord(cell), packedAlbedo, 0.0f};
    if (hasSurfaceGap(cell.column)) {
        constexpr std::size_t cellCount =
            static_cast<std::size_t>(cellsPerSide) * static_cast<std::size_t>(cellsPerSide);
        output.gapWords.reserve(cellCount * surfaceGapDrawWords);
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            appendGapRecord(output.gapWords, chunk, cellIndex, cell);
        }
    }
    updateEstimatedSurfaceChunkBytes(output);
}

} // namespace derivean::render::world
