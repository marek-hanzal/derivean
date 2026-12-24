#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"

#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "regional-surface-walls/fn/MergeSimpleSurfaceWalls.hpp"
#include "regional-surface-walls/fn/StratigraphicWallSpans.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);
constexpr std::size_t maximumSpansPerEdge = 8U;

void mergeGeneralSegmentSpans(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 lineOrigin,
                              glm::ivec2 lineTangent, bool reverseEndpoints, int segmentStartSlot, int segmentEndSlot,
                              const SampledSurfaceCell& rockCell, const SampledSurfaceCell& neighborCell,
                              int maximumMergedCells, std::array<ActiveWallStrip, maximumSpansPerEdge>& strips,
                              const SurfaceChunkContinuousGrid* continuousGrid) {
    const glm::ivec2 segmentStartVertex = lineOrigin + segmentStartSlot * lineTangent;
    const glm::ivec2 segmentEndVertex = lineOrigin + segmentEndSlot * lineTangent;
    if (tryEmitSlopedPureWaterBoundaryWall(destination, chunk, segmentStartVertex, segmentEndVertex, reverseEndpoints,
                                           rockCell, neighborCell, continuousGrid)) {
        flushWallStripArray(destination, chunk, lineOrigin, lineTangent, strips, continuousGrid);
        return;
    }
    std::array<ExposedWallSpan, maximumSpansPerEdge> spans{};
    std::size_t spanCount = 0U;
    forEachExposedStratigraphicSpan(
        rockCell, neighborCell,
        [&](const ExposedWallSpan& span) {
            if (spanCount < maximumSpansPerEdge) {
                spans[spanCount++] = span;
            }
        },
        continuousGrid, segmentStartVertex, segmentEndVertex);
    if (spanCount == 0U) {
        flushWallStripArray(destination, chunk, lineOrigin, lineTangent, strips, continuousGrid);
        return;
    }

    const float temperatureKelvin = rockCell.surfaceTemperatureKelvin;
    const int segmentCellCount = segmentEndSlot - segmentStartSlot;
    std::array<bool, maximumSpansPerEdge> spanConsumed{};
    for (auto& strip : strips) {
        if (!strip.active) {
            continue;
        }
        bool extended = false;
        const bool continuousEdgeLinear =
            continuousGrid == nullptr ||
            continuousGrid->isWallEdgeLinearWithinTolerance(lineOrigin, lineTangent, strip.startSlot, segmentEndSlot);
        if (strip.endSlot == segmentStartSlot && (segmentEndSlot - strip.startSlot) <= maximumMergedCells &&
            continuousEdgeLinear &&
            packedSurfaceOpticalAttributesMatch(strip.opticalProperties, rockCell.opticalProperties,
                                                strip.minimumTemperatureKelvin, temperatureKelvin)) {
            const float nextMinimum = std::min(strip.minimumTemperatureKelvin, temperatureKelvin);
            const float nextMaximum = std::max(strip.maximumTemperatureKelvin, temperatureKelvin);
            if (nextMaximum - nextMinimum <= maximumMergedWallTemperatureSpanKelvin) {
                for (std::size_t spanIndex = 0U; spanIndex < spanCount; ++spanIndex) {
                    if (!spanConsumed[spanIndex] && spans[spanIndex].bottomLayer == strip.bottomLayer &&
                        spans[spanIndex].topLayer == strip.topLayer &&
                        spans[spanIndex].insideOverhangCavity == strip.insideOverhangCavity &&
                        packedSurfaceAlbedosCompatible(strip.packedMatteAlbedo, spans[spanIndex].packedMatteAlbedo)) {
                        strip.endSlot = segmentEndSlot;
                        strip.minimumTemperatureKelvin = nextMinimum;
                        strip.maximumTemperatureKelvin = nextMaximum;
                        strip.temperatureSumKelvin += temperatureKelvin * static_cast<float>(segmentCellCount);
                        strip.mergedSegmentCount += segmentCellCount;
                        spanConsumed[spanIndex] = true;
                        extended = true;
                        break;
                    }
                }
            }
        }
        if (!extended) {
            flushActiveWallStrip(destination, chunk, lineOrigin, lineTangent, strip, continuousGrid);
        }
    }
    for (std::size_t spanIndex = 0U; spanIndex < spanCount; ++spanIndex) {
        if (spanConsumed[spanIndex]) {
            continue;
        }
        for (auto& strip : strips) {
            if (!strip.active) {
                const auto& span = spans[spanIndex];
                strip = makeActiveWallStrip(reverseEndpoints, span.insideOverhangCavity, segmentStartSlot,
                                            segmentEndSlot, span.bottomLayer, span.topLayer, span.packedMatteAlbedo,
                                            temperatureKelvin, rockCell.opticalProperties);
                break;
            }
        }
    }
}

void emitGeneralLineDirection(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 lineOrigin,
                              glm::ivec2 lineTangent, bool reverseEndpoints, bool coarsePairLine,
                              const std::array<SampledSurfaceCell, cellsPerSurfaceChunkSide>& rockCells,
                              const std::array<SampledSurfaceCell, cellsPerSurfaceChunkSide>& neighborCells,
                              int maximumMergedCells, const SurfaceChunkContinuousGrid* continuousGrid) {
    const auto coarseEdges = static_cast<unsigned>(chunk.w);
    std::array<ActiveWallStrip, maximumSpansPerEdge> strips{};
    const auto flushAll = [&] {
        flushWallStripArray(destination, chunk, lineOrigin, lineTangent, strips, continuousGrid);
    };
    const auto emitUnmerged = [&](int startSlot, int endSlot, const SampledSurfaceCell& rock,
                                  const SampledSurfaceCell& neighbor) {
        const glm::ivec2 firstVertex = lineOrigin + startSlot * lineTangent;
        const glm::ivec2 secondVertex = lineOrigin + endSlot * lineTangent;
        if (tryEmitSlopedPureWaterBoundaryWall(destination, chunk, firstVertex, secondVertex, reverseEndpoints, rock,
                                               neighbor, continuousGrid)) {
            return;
        }
        const glm::ivec2 startVertex = reverseEndpoints ? secondVertex : firstVertex;
        const glm::ivec2 endVertex = reverseEndpoints ? firstVertex : secondVertex;
        const glm::vec4 geomorphWord =
            continuousGrid != nullptr ? continuousGrid->buildWallGeomorphWord(startVertex, endVertex) : glm::vec4{};
        forEachExposedStratigraphicSpan(
            rock, neighbor,
            [&](const ExposedWallSpan& span) {
                appendRegionalSurfaceWallPacked(
                    destination, chunk, startVertex, endVertex, span.bottomLayer * surfaceVoxelHeightMeters,
                    span.topLayer * surfaceVoxelHeightMeters, packSampledCellTemperatureWord(rock),
                    span.packedMatteAlbedo, span.insideOverhangCavity,
                    continuousGrid != nullptr ? &geomorphWord : nullptr);
            },
            continuousGrid, firstVertex, secondVertex);
    };
    if (coarsePairLine) {
        for (int slot = 0; slot < cellsPerSide; slot += 2) {
            const auto slotIndex = static_cast<std::size_t>(slot);
            const auto& firstRock = rockCells[slotIndex];
            const auto& secondRock = rockCells[slotIndex + 1U];
            const auto& firstNeighbor = neighborCells[slotIndex];
            const auto& secondNeighbor = neighborCells[slotIndex + 1U];
            const bool pairCanCoalesce =
                maximumMergedCells >= 2 &&
                (continuousGrid == nullptr ||
                 continuousGrid->isWallEdgeLinearWithinTolerance(lineOrigin, lineTangent, slot, slot + 2)) &&
                firstRock.column == secondRock.column && firstNeighbor.column == secondNeighbor.column &&
                !firstRock.stratigraphy.active && !secondRock.stratigraphy.active &&
                packedSurfaceAlbedosCompatible(readSurfaceCellPackedAlbedo(firstRock),
                                               readSurfaceCellPackedAlbedo(secondRock)) &&
                isSurfaceCellContinuousLiquidWater(firstRock) == isSurfaceCellContinuousLiquidWater(firstNeighbor) &&
                isSurfaceCellContinuousLiquidWater(secondRock) == isSurfaceCellContinuousLiquidWater(secondNeighbor) &&
                sampledCellsOpticalAttributesMatch(firstRock, secondRock) &&
                std::abs(firstRock.surfaceTemperatureKelvin - secondRock.surfaceTemperatureKelvin) <=
                    maximumMergedWallTemperatureSpanKelvin;
            if (pairCanCoalesce) {
                SampledSurfaceCell averagedRock = firstRock;
                averagedRock.surfaceTemperatureKelvin =
                    0.5f * (firstRock.surfaceTemperatureKelvin + secondRock.surfaceTemperatureKelvin);
                mergeGeneralSegmentSpans(destination, chunk, lineOrigin, lineTangent, reverseEndpoints, slot, slot + 2,
                                         averagedRock, firstNeighbor, maximumMergedCells, strips, continuousGrid);
            } else {
                flushAll();
                emitUnmerged(slot, slot + 1, firstRock, firstNeighbor);
                emitUnmerged(slot + 1, slot + 2, secondRock, secondNeighbor);
            }
        }
        flushAll();
        return;
    }
    for (int slot = 0; slot < cellsPerSide; ++slot) {
        const auto slotIndex = static_cast<std::size_t>(slot);
        if (readSurfaceWallVertexStitchBits(coarseEdges, lineOrigin + slot * lineTangent) != 0U ||
            readSurfaceWallVertexStitchBits(coarseEdges, lineOrigin + (slot + 1) * lineTangent) != 0U) {
            flushAll();
            emitUnmerged(slot, slot + 1, rockCells[slotIndex], neighborCells[slotIndex]);
            continue;
        }
        mergeGeneralSegmentSpans(destination, chunk, lineOrigin, lineTangent, reverseEndpoints, slot, slot + 1,
                                 rockCells[slotIndex], neighborCells[slotIndex], maximumMergedCells, strips,
                                 continuousGrid);
    }
    flushAll();
}

} // namespace

void appendGreedyInteriorSurfaceWalls(std::vector<glm::vec4>& destination, glm::vec4 chunk,
                                      const SampledChunkCells& cells, double planetRadiusMeters,
                                      bool chunkHasSurfaceGaps, const SurfaceChunkContinuousGrid* continuousGrid) {
    const int maximumMergedCells = computeMaximumMergedWallCells(chunk.z, planetRadiusMeters);
    if (!chunkHasSurfaceGaps && !std::ranges::any_of(cells, [](const SampledSurfaceCell& cell) noexcept {
            return cell.stratigraphy.active;
        })) {
        appendGreedySimpleInteriorSurfaceWalls(destination, chunk, cells, maximumMergedCells, continuousGrid);
        return;
    }
    std::array<SampledSurfaceCell, cellsPerSurfaceChunkSide> firstSide{}, secondSide{};
    const auto emitBoth = [&](glm::ivec2 origin, glm::ivec2 tangent, bool firstReverse) {
        emitGeneralLineDirection(destination, chunk, origin, tangent, firstReverse, false, firstSide, secondSide,
                                 maximumMergedCells, continuousGrid);
        emitGeneralLineDirection(destination, chunk, origin, tangent, !firstReverse, false, secondSide, firstSide,
                                 maximumMergedCells, continuousGrid);
    };
    for (int index = 1; index < cellsPerSide; ++index) {
        for (int slot = 0; slot < cellsPerSide; ++slot) {
            const auto slotSize = static_cast<std::size_t>(slot);
            firstSide[slotSize] = cells[slotSize * cellsPerSurfaceChunkSide + static_cast<std::size_t>(index - 1)];
            secondSide[slotSize] = cells[slotSize * cellsPerSurfaceChunkSide + static_cast<std::size_t>(index)];
        }
        emitBoth({index, 0}, {0, 1}, true);
        for (int slot = 0; slot < cellsPerSide; ++slot) {
            const auto slotSize = static_cast<std::size_t>(slot);
            firstSide[slotSize] = cells[static_cast<std::size_t>(index - 1) * cellsPerSurfaceChunkSide + slotSize];
            secondSide[slotSize] = cells[static_cast<std::size_t>(index) * cellsPerSurfaceChunkSide + slotSize];
        }
        emitBoth({0, index}, {1, 0}, false);
    }
}

void appendGreedyBorderLineWalls(std::vector<glm::vec4>& destination, glm::vec4 chunk,
                                 const SurfaceBorderSideDescriptor& sideDescriptor, bool coarseNeighbor,
                                 const SampledChunkCells& cells,
                                 const std::array<SampledSurfaceCell, cellsPerSurfaceChunkSide>& neighborCells,
                                 double planetRadiusMeters, const SurfaceChunkContinuousGrid* continuousGrid) {
    const int maximumMergedCells = computeMaximumMergedWallCells(chunk.z, planetRadiusMeters);
    std::array<SampledSurfaceCell, cellsPerSurfaceChunkSide> insideCells{};
    for (int slot = 0, insideIndex = sideDescriptor.insideStartIndex; slot < cellsPerSide;
         ++slot, insideIndex += sideDescriptor.insideStride) {
        insideCells[static_cast<std::size_t>(slot)] = cells[static_cast<std::size_t>(insideIndex)];
    }
    emitGeneralLineDirection(destination, chunk, sideDescriptor.startVertex, sideDescriptor.tangentDirection, false,
                             coarseNeighbor, insideCells, neighborCells, maximumMergedCells, continuousGrid);
    emitGeneralLineDirection(destination, chunk, sideDescriptor.startVertex, sideDescriptor.tangentDirection, true,
                             coarseNeighbor, neighborCells, insideCells, maximumMergedCells, continuousGrid);
}

} // namespace derivean::render::world
