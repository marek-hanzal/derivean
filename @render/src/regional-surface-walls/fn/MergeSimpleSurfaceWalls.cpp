#include "regional-surface-walls/fn/MergeSimpleSurfaceWalls.hpp"

#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);

void pushSimpleSpan(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 lineOrigin, glm::ivec2 lineTangent,
                    bool reverseEndpoints, int slot, std::int32_t bottomLayer, std::int32_t topLayer,
                    const SampledSurfaceCell& rockCell, int maximumMergedCells, ActiveWallStrip& strip,
                    const SurfaceChunkContinuousGrid* continuousGrid) {
    const float packedAlbedo = readSurfaceCellPackedAlbedo(rockCell);
    const float temperatureKelvin = rockCell.surfaceTemperatureKelvin;
    const bool continuousEdgeLinear =
        continuousGrid == nullptr ||
        continuousGrid->isWallEdgeLinearWithinTolerance(lineOrigin, lineTangent, strip.startSlot, slot + 1);
    if (strip.active && strip.reverseEndpoints == reverseEndpoints && !strip.insideOverhangCavity &&
        strip.endSlot == slot && (slot + 1 - strip.startSlot) <= maximumMergedCells &&
        strip.bottomLayer == bottomLayer && strip.topLayer == topLayer && continuousEdgeLinear &&
        packedSurfaceAlbedosCompatible(strip.packedMatteAlbedo, packedAlbedo) &&
        packedSurfaceOpticalAttributesMatch(strip.opticalProperties, rockCell.opticalProperties,
                                            strip.minimumTemperatureKelvin, temperatureKelvin)) {
        const float nextMinimum = std::min(strip.minimumTemperatureKelvin, temperatureKelvin);
        const float nextMaximum = std::max(strip.maximumTemperatureKelvin, temperatureKelvin);
        if (nextMaximum - nextMinimum <= maximumMergedWallTemperatureSpanKelvin) {
            strip.endSlot = slot + 1;
            strip.minimumTemperatureKelvin = nextMinimum;
            strip.maximumTemperatureKelvin = nextMaximum;
            strip.temperatureSumKelvin += temperatureKelvin;
            ++strip.mergedSegmentCount;
            return;
        }
    }
    flushActiveWallStrip(destination, chunk, lineOrigin, lineTangent, strip, continuousGrid);
    strip = ActiveWallStrip{
        .active = true,
        .reverseEndpoints = reverseEndpoints,
        .insideOverhangCavity = false,
        .startSlot = slot,
        .endSlot = slot + 1,
        .bottomLayer = bottomLayer,
        .topLayer = topLayer,
        .packedMatteAlbedo = packedAlbedo,
        .minimumTemperatureKelvin = temperatureKelvin,
        .maximumTemperatureKelvin = temperatureKelvin,
        .temperatureSumKelvin = temperatureKelvin,
        .mergedSegmentCount = 1,
        .opticalProperties = rockCell.opticalProperties,
    };
}

void emitSimpleInteriorLine(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 lineOrigin,
                            glm::ivec2 lineTangent, bool firstReverseEndpoints, const SampledChunkCells& cells,
                            std::size_t firstStartIndex, std::size_t secondStartIndex, std::size_t slotStride,
                            int maximumMergedCells, const SurfaceChunkContinuousGrid* continuousGrid) {
    const auto coarseEdges = static_cast<unsigned>(chunk.w);
    ActiveWallStrip strip{};
    for (int slot = 0; slot < cellsPerSide; ++slot) {
        const auto& firstCell = cells[firstStartIndex + static_cast<std::size_t>(slot) * slotStride];
        const auto& secondCell = cells[secondStartIndex + static_cast<std::size_t>(slot) * slotStride];
        const bool firstContinuousWater = isSurfaceCellContinuousLiquidWater(firstCell);
        const bool secondContinuousWater = isSurfaceCellContinuousLiquidWater(secondCell);
        if (firstContinuousWater && secondContinuousWater) {
            flushActiveWallStrip(destination, chunk, lineOrigin, lineTangent, strip, continuousGrid);
            continue;
        }
        const glm::ivec2 firstVertex = lineOrigin + slot * lineTangent;
        const glm::ivec2 secondVertex = lineOrigin + (slot + 1) * lineTangent;
        const std::int32_t firstTop = firstCell.column.topLayer;
        const std::int32_t secondTop = secondCell.column.topLayer;
        bool reverseEndpoints = false;
        const SampledSurfaceCell* rockPointer = nullptr;
        std::int32_t bottomLayer = 0;
        std::int32_t topLayer = 0;
        if (firstContinuousWater != secondContinuousWater) {
            const bool solidIsFirst = !firstContinuousWater;
            const SampledSurfaceCell& solidCell = solidIsFirst ? firstCell : secondCell;
            const SampledSurfaceCell& waterCell = solidIsFirst ? secondCell : firstCell;
            const bool solidReverse = solidIsFirst ? firstReverseEndpoints : !firstReverseEndpoints;
            if (continuousGrid != nullptr) {
                static_cast<void>(tryEmitSlopedPureWaterBoundaryWall(destination, chunk, firstVertex, secondVertex,
                                                                     !solidReverse, waterCell, solidCell,
                                                                     continuousGrid));
                const float solidTopMeters = static_cast<float>(solidCell.column.topLayer * surfaceVoxelHeightMeters);
                const bool continuousDipsBelowSolid =
                    std::min(continuousGrid->readCornerElevationMeters(firstVertex),
                             continuousGrid->readCornerElevationMeters(secondVertex)) < solidTopMeters - 1.0e-3f;
                if (solidCell.column.topLayer >= waterCell.column.topLayer || continuousDipsBelowSolid) {
                    reverseEndpoints = solidReverse;
                    rockPointer = &solidCell;
                    bottomLayer =
                        computeWaterBoundaryBottomLayer(std::min(solidCell.column.topLayer, waterCell.column.topLayer),
                                                        continuousGrid, firstVertex, secondVertex);
                    topLayer = solidCell.column.topLayer;
                } else {
                    flushActiveWallStrip(destination, chunk, lineOrigin, lineTangent, strip, continuousGrid);
                    continue;
                }
            } else if (solidCell.column.topLayer >= waterCell.column.topLayer) {
                reverseEndpoints = solidReverse;
                rockPointer = &solidCell;
                bottomLayer =
                    computeWaterBoundaryBottomLayer(waterCell.column.topLayer, nullptr, firstVertex, secondVertex);
                topLayer = solidCell.column.topLayer;
            } else {
                reverseEndpoints = !solidReverse;
                rockPointer = &waterCell;
                bottomLayer = solidCell.column.topLayer;
                topLayer = waterCell.column.topLayer;
            }
        } else {
            if (firstTop == secondTop) {
                flushActiveWallStrip(destination, chunk, lineOrigin, lineTangent, strip, continuousGrid);
                continue;
            }
            const bool firstIsHigher = firstTop > secondTop;
            reverseEndpoints = firstIsHigher ? firstReverseEndpoints : !firstReverseEndpoints;
            rockPointer = firstIsHigher ? &firstCell : &secondCell;
            bottomLayer = firstIsHigher ? secondTop : firstTop;
            topLayer = firstIsHigher ? firstTop : secondTop;
        }
        const SampledSurfaceCell& rock = *rockPointer;
        if (readSurfaceWallVertexStitchBits(coarseEdges, firstVertex) != 0U ||
            readSurfaceWallVertexStitchBits(coarseEdges, secondVertex) != 0U) {
            flushActiveWallStrip(destination, chunk, lineOrigin, lineTangent, strip, continuousGrid);
            const glm::ivec2 startVertex = reverseEndpoints ? secondVertex : firstVertex;
            const glm::ivec2 endVertex = reverseEndpoints ? firstVertex : secondVertex;
            const glm::vec4 geomorphWord =
                continuousGrid != nullptr ? continuousGrid->buildWallGeomorphWord(startVertex, endVertex) : glm::vec4{};
            appendRegionalSurfaceWallPacked(
                destination, chunk, startVertex, endVertex, bottomLayer * surfaceVoxelHeightMeters,
                topLayer * surfaceVoxelHeightMeters,
                packSurfaceTemperatureAndAttributesToSafeFloat(rock.surfaceTemperatureKelvin, rock.opticalProperties),
                readSurfaceCellPackedAlbedo(rock), false, continuousGrid != nullptr ? &geomorphWord : nullptr);
            continue;
        }
        pushSimpleSpan(destination, chunk, lineOrigin, lineTangent, reverseEndpoints, slot, bottomLayer, topLayer, rock,
                       maximumMergedCells, strip, continuousGrid);
    }
    flushActiveWallStrip(destination, chunk, lineOrigin, lineTangent, strip, continuousGrid);
}

} // namespace

float readSurfaceCellPackedAlbedo(const SampledSurfaceCell& cell) noexcept {
    return readSurfaceCellPackedAlbedoWord(cell);
}

bool packedSurfaceAlbedosCompatible(float firstPacked, float secondPacked) noexcept {
    const std::uint32_t firstBits = std::bit_cast<std::uint32_t>(firstPacked);
    const std::uint32_t secondBits = std::bit_cast<std::uint32_t>(secondPacked);
    if (firstBits == secondBits) {
        return true;
    }
    if (readPackedSurfaceLiquidWaterTag(firstPacked) != readPackedSurfaceLiquidWaterTag(secondPacked) ||
        readPackedSurfaceSnowIceCoverTag(firstPacked) != readPackedSurfaceSnowIceCoverTag(secondPacked) ||
        isPackedSurfaceContinuousLiquidWaterMesh(firstPacked) !=
            isPackedSurfaceContinuousLiquidWaterMesh(secondPacked)) {
        return false;
    }
    const int deltaRed = static_cast<int>(firstBits & 255U) - static_cast<int>(secondBits & 255U);
    const int deltaGreen = static_cast<int>((firstBits >> 8U) & 255U) - static_cast<int>((secondBits >> 8U) & 255U);
    const int deltaBlue = static_cast<int>((firstBits >> 16U) & 255U) - static_cast<int>((secondBits >> 16U) & 255U);
    return std::abs(deltaRed) <= 1 && std::abs(deltaGreen) <= 1 && std::abs(deltaBlue) <= 1;
}

void flushActiveWallStrip(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 lineOrigin,
                          glm::ivec2 lineTangent, ActiveWallStrip& strip,
                          const SurfaceChunkContinuousGrid* continuousGrid) {
    if (!strip.active) {
        return;
    }
    const glm::ivec2 firstVertex = lineOrigin + strip.startSlot * lineTangent;
    const glm::ivec2 secondVertex = lineOrigin + strip.endSlot * lineTangent;
    const glm::ivec2 startVertex = strip.reverseEndpoints ? secondVertex : firstVertex;
    const glm::ivec2 endVertex = strip.reverseEndpoints ? firstVertex : secondVertex;
    const float averageTemperature = strip.mergedSegmentCount > 0
                                         ? (strip.temperatureSumKelvin / static_cast<float>(strip.mergedSegmentCount))
                                         : strip.minimumTemperatureKelvin;
    const glm::vec4 geomorphWord =
        continuousGrid != nullptr ? continuousGrid->buildWallGeomorphWord(startVertex, endVertex) : glm::vec4{};
    appendRegionalSurfaceWallPacked(
        destination, chunk, startVertex, endVertex, strip.bottomLayer * surfaceVoxelHeightMeters,
        strip.topLayer * surfaceVoxelHeightMeters,
        packSurfaceTemperatureAndAttributesToSafeFloat(averageTemperature, strip.opticalProperties),
        strip.packedMatteAlbedo, strip.insideOverhangCavity, continuousGrid != nullptr ? &geomorphWord : nullptr);
    strip.active = false;
}

int computeMaximumMergedWallCells(float chunkEdgeMeters, double planetRadiusMeters) noexcept {
    const double spacingMeters = static_cast<double>(chunkEdgeMeters) / static_cast<double>(cellsPerSurfaceChunkSide);
    const double maximumChordSagMeters = std::max(0.004, 0.0002 * static_cast<double>(chunkEdgeMeters));
    const double safeLengthMeters = std::sqrt(8.0 * std::max(planetRadiusMeters, 1.0) * maximumChordSagMeters);
    const int maximumCells = static_cast<int>(std::floor(safeLengthMeters / std::max(spacingMeters, 1.0e-6)));
    return std::clamp(maximumCells, 1, cellsPerSide);
}

void appendGreedySimpleInteriorSurfaceWalls(std::vector<glm::vec4>& destination, glm::vec4 chunk,
                                            const SampledChunkCells& cells, int maximumMergedCells,
                                            const SurfaceChunkContinuousGrid* continuousGrid) {
    for (int east = 1; east < cellsPerSide; ++east) {
        emitSimpleInteriorLine(destination, chunk, {east, 0}, {0, 1}, true, cells, static_cast<std::size_t>(east - 1),
                               static_cast<std::size_t>(east), static_cast<std::size_t>(cellsPerSide),
                               maximumMergedCells, continuousGrid);
    }
    for (int south = 1; south < cellsPerSide; ++south) {
        emitSimpleInteriorLine(destination, chunk, {0, south}, {1, 0}, false, cells,
                               static_cast<std::size_t>(south - 1) * cellsPerSurfaceChunkSide,
                               static_cast<std::size_t>(south) * cellsPerSurfaceChunkSide, 1U, maximumMergedCells,
                               continuousGrid);
    }
}

} // namespace derivean::render::world
