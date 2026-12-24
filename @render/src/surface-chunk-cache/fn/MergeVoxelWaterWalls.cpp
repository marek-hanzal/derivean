#include "surface-chunk-cache/fn/MergeVoxelWaterWalls.hpp"

#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <utility>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);
constexpr std::uint32_t maximumPackedWaterWallLayers = 131071U;
constexpr std::uint32_t safeWaterWallFlagsExponentTag = 0x20000000U;
// Relaxed linearity tolerance for translucent water wave-step contours (solid rock walls retain 0.002 m default).
constexpr float waterWallLinearityMergeToleranceMeters = 0.015f;

struct ActiveWaterWallStrip {
    bool active = false;
    bool reverseEndpoints = false;
    int startSlot = 0;
    int endSlot = 0;
    std::int32_t bottomLayer = 0;
    std::int32_t topLayer = 0;
    float packedAttributes = 0.0f;
};

[[nodiscard]] bool packedWaterAttributesCompatible(float firstPacked, float secondPacked) noexcept {
    const std::uint32_t firstBits = std::bit_cast<std::uint32_t>(firstPacked);
    const std::uint32_t secondBits = std::bit_cast<std::uint32_t>(secondPacked);
    if (firstBits == secondBits) {
        return true;
    }
    const int deltaFoam = static_cast<int>(firstBits & 0xFFU) - static_cast<int>(secondBits & 0xFFU);
    const int deltaPresence =
        static_cast<int>((firstBits >> 8U) & 0x0FU) - static_cast<int>((secondBits >> 8U) & 0x0FU);
    const int deltaOcclusion =
        static_cast<int>((firstBits >> 12U) & 0x1FU) - static_cast<int>((secondBits >> 12U) & 0x1FU);
    const int deltaExposure =
        static_cast<int>((firstBits >> 17U) & 0x3FU) - static_cast<int>((secondBits >> 17U) & 0x3FU);
    const int deltaDepth = static_cast<int>((firstBits >> 23U) & 0x3FU) - static_cast<int>((secondBits >> 23U) & 0x3FU);
    return deltaPresence == 0 && std::abs(deltaFoam) <= 6 && std::abs(deltaOcclusion) <= 1 &&
           std::abs(deltaExposure) <= 2 && std::abs(deltaDepth) <= 2;
}

void appendWaterWallRecord(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 startVertex,
                           glm::ivec2 endVertex, std::int32_t bottomLayer, std::int32_t topLayer,
                           float packedWaterAttributes, const SurfaceChunkContinuousGrid& waterContinuousGrid) {
    const auto coarseEdges = static_cast<unsigned>(chunk.w);
    const float spacingMeters = chunk.z / static_cast<float>(cellsPerSide);
    const glm::vec2 startMeters = glm::vec2(chunk.x, chunk.y) + glm::vec2(startVertex) * spacingMeters;
    const glm::vec2 endMeters = glm::vec2(chunk.x, chunk.y) + glm::vec2(endVertex) * spacingMeters;
    const float bottomMeters = static_cast<float>(bottomLayer * surfaceVoxelHeightMeters);
    const float topMeters = static_cast<float>(topLayer * surfaceVoxelHeightMeters);
    const std::uint32_t stitchBits = readSurfaceWallVertexStitchBits(coarseEdges, startVertex) |
                                     (readSurfaceWallVertexStitchBits(coarseEdges, endVertex) << 2U);
    const std::uint32_t clampedLayers = static_cast<std::uint32_t>(
        std::clamp<std::int64_t>(static_cast<std::int64_t>(topLayer) - static_cast<std::int64_t>(bottomLayer), 0,
                                 static_cast<std::int64_t>(maximumPackedWaterWallLayers)));
    const std::uint32_t packedFlags = safeWaterWallFlagsExponentTag | stitchBits | (clampedLayers << 4U);
    destination.emplace_back(startMeters, endMeters);
    destination.emplace_back(bottomMeters, bottomMeters, topMeters, topMeters);
    destination.emplace_back(packedWaterAttributes, spacingMeters, 0.0f, std::bit_cast<float>(packedFlags));
    destination.push_back(waterContinuousGrid.buildWallGeomorphWord(startVertex, endVertex));
}

void flushWaterWallStrip(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 lineOrigin,
                         glm::ivec2 lineTangent, ActiveWaterWallStrip& strip,
                         const SurfaceChunkContinuousGrid& waterContinuousGrid) {
    if (!strip.active) {
        return;
    }
    const glm::ivec2 firstVertex = lineOrigin + strip.startSlot * lineTangent;
    const glm::ivec2 secondVertex = lineOrigin + strip.endSlot * lineTangent;
    appendWaterWallRecord(destination, chunk, strip.reverseEndpoints ? secondVertex : firstVertex,
                          strip.reverseEndpoints ? firstVertex : secondVertex, strip.bottomLayer, strip.topLayer,
                          strip.packedAttributes, waterContinuousGrid);
    strip.active = false;
}

[[nodiscard]] bool resolveExposedWaterWallSpan(const VoxelWaterCellState& firstCell,
                                               const VoxelWaterCellState& secondCell, bool firstReverseEndpoints,
                                               bool& reverseEndpointsOut, std::int32_t& bottomLayerOut,
                                               std::int32_t& topLayerOut, float& packedAttributesOut) noexcept {
    const auto checkDirection = [&](const VoxelWaterCellState& source, const VoxelWaterCellState& neighbor,
                                    bool reverse) noexcept -> bool {
        if (!source.isLiquidWater) {
            return false;
        }
        const std::int32_t neighborTopLayer = neighbor.isLiquidWater ? neighbor.waterTopLayer : neighbor.solidTopLayer;
        const std::int32_t bottomLayer = std::max(source.solidTopLayer, neighborTopLayer);
        if (source.waterTopLayer <= bottomLayer) {
            return false;
        }
        reverseEndpointsOut = reverse;
        bottomLayerOut = bottomLayer;
        topLayerOut = source.waterTopLayer;
        packedAttributesOut = source.packedAttributes;
        return true;
    };
    return checkDirection(firstCell, secondCell, firstReverseEndpoints) ||
           checkDirection(secondCell, firstCell, !firstReverseEndpoints);
}

template <typename ReadPair>
void emitGreedyWaterWallLine(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 lineOrigin,
                             glm::ivec2 lineTangent, bool firstReverseEndpoints, int maximumMergedCells,
                             const SurfaceChunkContinuousGrid& waterContinuousGrid, const ReadPair& readCellPair) {
    const auto coarseEdges = static_cast<unsigned>(chunk.w);
    ActiveWaterWallStrip strip{};
    for (int slot = 0; slot < cellsPerSide; ++slot) {
        const auto [firstCell, secondCell] = readCellPair(slot);
        bool reverseEndpoints = false;
        std::int32_t bottomLayer = 0;
        std::int32_t topLayer = 0;
        float packedAttributes = 0.0f;
        if (!resolveExposedWaterWallSpan(firstCell, secondCell, firstReverseEndpoints, reverseEndpoints, bottomLayer,
                                         topLayer, packedAttributes)) {
            flushWaterWallStrip(destination, chunk, lineOrigin, lineTangent, strip, waterContinuousGrid);
            continue;
        }
        const glm::ivec2 firstVertex = lineOrigin + slot * lineTangent;
        const glm::ivec2 secondVertex = lineOrigin + (slot + 1) * lineTangent;
        if (readSurfaceWallVertexStitchBits(coarseEdges, firstVertex) != 0U ||
            readSurfaceWallVertexStitchBits(coarseEdges, secondVertex) != 0U) {
            flushWaterWallStrip(destination, chunk, lineOrigin, lineTangent, strip, waterContinuousGrid);
            appendWaterWallRecord(destination, chunk, reverseEndpoints ? secondVertex : firstVertex,
                                  reverseEndpoints ? firstVertex : secondVertex, bottomLayer, topLayer,
                                  packedAttributes, waterContinuousGrid);
            continue;
        }
        if (strip.active && strip.reverseEndpoints == reverseEndpoints && strip.endSlot == slot &&
            (slot + 1 - strip.startSlot) <= maximumMergedCells && strip.bottomLayer == bottomLayer &&
            strip.topLayer == topLayer &&
            waterContinuousGrid.isWallEdgeLinearWithinTolerance(lineOrigin, lineTangent, strip.startSlot, slot + 1,
                                                                waterWallLinearityMergeToleranceMeters) &&
            packedWaterAttributesCompatible(strip.packedAttributes, packedAttributes)) {
            strip.endSlot = slot + 1;
        } else {
            flushWaterWallStrip(destination, chunk, lineOrigin, lineTangent, strip, waterContinuousGrid);
            strip = {true, reverseEndpoints, slot, slot + 1, bottomLayer, topLayer, packedAttributes};
        }
    }
    flushWaterWallStrip(destination, chunk, lineOrigin, lineTangent, strip, waterContinuousGrid);
}

} // namespace

void appendGreedyVoxelWaterWalls(std::vector<glm::vec4>& waterWallWordsOut, glm::vec4 chunk,
                                 const std::array<VoxelWaterCellState, voxelWaterPaddedCellCount>& paddedCellGrid,
                                 const std::array<SurfaceChunkBorderLine, 4U>& opaqueBorderLines,
                                 const SurfaceChunkContinuousGrid& waterContinuousGrid, double planetRadiusMeters,
                                 bool anyInteriorLiquidWater) {
    const int maximumMergedCells = computeMaximumMergedWallCells(chunk.z, planetRadiusMeters);
    if (anyInteriorLiquidWater) {
        for (int eastIndex = 1; eastIndex < cellsPerSide; ++eastIndex) {
            emitGreedyWaterWallLine(waterWallWordsOut, chunk, {eastIndex, 0}, {0, 1}, true, maximumMergedCells,
                                    waterContinuousGrid, [&](int slot) noexcept {
                                        return std::pair<const VoxelWaterCellState&, const VoxelWaterCellState&>{
                                            paddedCellGrid[voxelWaterPaddedCellIndex(eastIndex - 1, slot)],
                                            paddedCellGrid[voxelWaterPaddedCellIndex(eastIndex, slot)]};
                                    });
        }
        for (int southIndex = 1; southIndex < cellsPerSide; ++southIndex) {
            emitGreedyWaterWallLine(waterWallWordsOut, chunk, {0, southIndex}, {1, 0}, false, maximumMergedCells,
                                    waterContinuousGrid, [&](int slot) noexcept {
                                        return std::pair<const VoxelWaterCellState&, const VoxelWaterCellState&>{
                                            paddedCellGrid[voxelWaterPaddedCellIndex(slot, southIndex - 1)],
                                            paddedCellGrid[voxelWaterPaddedCellIndex(slot, southIndex)]};
                                    });
        }
    }
    for (std::size_t sideIndex = 0U; sideIndex < surfaceBorderSideDescriptors.size(); ++sideIndex) {
        if (!opaqueBorderLines[sideIndex].owned || opaqueBorderLines[sideIndex].coarseNeighbor) {
            continue;
        }
        const auto& descriptor = surfaceBorderSideDescriptors[sideIndex];
        emitGreedyWaterWallLine(
            waterWallWordsOut, chunk, descriptor.startVertex, descriptor.tangentDirection, false, maximumMergedCells,
            waterContinuousGrid, [&](int slot) noexcept {
                const int insideIndex = descriptor.insideStartIndex + slot * descriptor.insideStride;
                const int insideColumn = insideIndex % cellsPerSide;
                const int insideRow = insideIndex / cellsPerSide;
                return std::pair<const VoxelWaterCellState&, const VoxelWaterCellState&>{
                    paddedCellGrid[voxelWaterPaddedCellIndex(insideColumn, insideRow)],
                    paddedCellGrid[voxelWaterPaddedCellIndex(insideColumn + descriptor.outwardDirection.x,
                                                             insideRow + descriptor.outwardDirection.y)]};
            });
    }
}

} // namespace derivean::render::world
