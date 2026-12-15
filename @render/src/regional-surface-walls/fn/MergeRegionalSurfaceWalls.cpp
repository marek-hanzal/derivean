#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"

#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "regional-surface-walls/fn/MergeSimpleSurfaceWalls.hpp"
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
constexpr std::size_t maximumSpansPerEdge = 4U;

struct ExposedWallSpan {
    std::int32_t bottomLayer = 0;
    std::int32_t topLayer = 0;
    bool insideOverhangCavity = false;
};

void mergeGeneralSegmentSpans(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 lineOrigin,
                              glm::ivec2 lineTangent, bool reverseEndpoints, int segmentStartSlot, int segmentEndSlot,
                              const SampledSurfaceCell& rockCell, const SampledSurfaceCell& neighborCell,
                              int maximumMergedCells, std::array<ActiveWallStrip, maximumSpansPerEdge>& strips) {
    std::array<ExposedWallSpan, maximumSpansPerEdge> spans{};
    std::size_t spanCount = 0U;
    if (rockCell.column != neighborCell.column) {
        forEachExposedSurfaceWall(rockCell.column, neighborCell.column,
                                  [&](std::int32_t bottomLayer, std::int32_t topLayer) {
                                      if (spanCount < maximumSpansPerEdge) {
                                          const bool cavity = hasSurfaceGap(neighborCell.column) &&
                                                              bottomLayer >= neighborCell.column.floorLayer &&
                                                              topLayer <= neighborCell.column.ceilingLayer;
                                          spans[spanCount++] = ExposedWallSpan{bottomLayer, topLayer, cavity};
                                      }
                                  });
    }
    if (spanCount == 0U) {
        for (auto& strip : strips) {
            flushActiveWallStrip(destination, chunk, lineOrigin, lineTangent, strip);
        }
        return;
    }

    const float packedAlbedo = readSurfaceCellPackedAlbedo(rockCell);
    const float temperatureKelvin = rockCell.surfaceTemperatureKelvin;
    const int segmentCellCount = segmentEndSlot - segmentStartSlot;
    std::array<bool, maximumSpansPerEdge> spanConsumed{};
    for (auto& strip : strips) {
        if (!strip.active) {
            continue;
        }
        bool extended = false;
        if (strip.endSlot == segmentStartSlot && (segmentEndSlot - strip.startSlot) <= maximumMergedCells &&
            packedSurfaceAlbedosCompatible(strip.packedMatteAlbedo, packedAlbedo)) {
            const float nextMinimum = std::min(strip.minimumTemperatureKelvin, temperatureKelvin);
            const float nextMaximum = std::max(strip.maximumTemperatureKelvin, temperatureKelvin);
            if (nextMaximum - nextMinimum <= maximumMergedWallTemperatureSpanKelvin) {
                for (std::size_t spanIndex = 0U; spanIndex < spanCount; ++spanIndex) {
                    if (!spanConsumed[spanIndex] && spans[spanIndex].bottomLayer == strip.bottomLayer &&
                        spans[spanIndex].topLayer == strip.topLayer &&
                        spans[spanIndex].insideOverhangCavity == strip.insideOverhangCavity) {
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
            flushActiveWallStrip(destination, chunk, lineOrigin, lineTangent, strip);
        }
    }
    for (std::size_t spanIndex = 0U; spanIndex < spanCount; ++spanIndex) {
        if (spanConsumed[spanIndex]) {
            continue;
        }
        for (auto& strip : strips) {
            if (!strip.active) {
                strip = ActiveWallStrip{
                    .active = true,
                    .reverseEndpoints = reverseEndpoints,
                    .insideOverhangCavity = spans[spanIndex].insideOverhangCavity,
                    .startSlot = segmentStartSlot,
                    .endSlot = segmentEndSlot,
                    .bottomLayer = spans[spanIndex].bottomLayer,
                    .topLayer = spans[spanIndex].topLayer,
                    .packedMatteAlbedo = packedAlbedo,
                    .minimumTemperatureKelvin = temperatureKelvin,
                    .maximumTemperatureKelvin = temperatureKelvin,
                    .temperatureSumKelvin = temperatureKelvin * static_cast<float>(segmentCellCount),
                    .mergedSegmentCount = segmentCellCount,
                };
                break;
            }
        }
    }
}

void emitGeneralLineDirection(std::vector<glm::vec4>& destination, glm::vec4 chunk, glm::ivec2 lineOrigin,
                              glm::ivec2 lineTangent, bool reverseEndpoints, bool coarsePairLine,
                              const std::array<SampledSurfaceCell, cellsPerSurfaceChunkSide>& rockCells,
                              const std::array<SampledSurfaceCell, cellsPerSurfaceChunkSide>& neighborCells,
                              int maximumMergedCells) {
    const auto coarseEdges = static_cast<unsigned>(chunk.w);
    std::array<ActiveWallStrip, maximumSpansPerEdge> strips{};
    const auto flushAll = [&] {
        for (auto& strip : strips) {
            flushActiveWallStrip(destination, chunk, lineOrigin, lineTangent, strip);
        }
    };
    const auto emitUnmerged = [&](int startSlot, int endSlot, const SampledSurfaceCell& rock,
                                  const SampledSurfaceCell& neighbor) {
        if (rock.column == neighbor.column) {
            return;
        }
        const glm::ivec2 firstVertex = lineOrigin + startSlot * lineTangent;
        const glm::ivec2 secondVertex = lineOrigin + endSlot * lineTangent;
        const glm::ivec2 startVertex = reverseEndpoints ? secondVertex : firstVertex;
        const glm::ivec2 endVertex = reverseEndpoints ? firstVertex : secondVertex;
        const float packedAlbedo = readSurfaceCellPackedAlbedo(rock);
        forEachExposedSurfaceWall(rock.column, neighbor.column, [&](std::int32_t bottomLayer, std::int32_t topLayer) {
            const bool cavity = hasSurfaceGap(neighbor.column) && bottomLayer >= neighbor.column.floorLayer &&
                                topLayer <= neighbor.column.ceilingLayer;
            appendRegionalSurfaceWallPacked(destination, chunk, startVertex, endVertex,
                                            bottomLayer * surfaceVoxelHeightMeters, topLayer * surfaceVoxelHeightMeters,
                                            rock.surfaceTemperatureKelvin, packedAlbedo, cavity);
        });
    };

    if (coarsePairLine) {
        for (int slot = 0; slot < cellsPerSide; slot += 2) {
            const auto slotIndex = static_cast<std::size_t>(slot);
            const auto& firstRock = rockCells[slotIndex];
            const auto& secondRock = rockCells[slotIndex + 1U];
            const auto& firstNeighbor = neighborCells[slotIndex];
            const auto& secondNeighbor = neighborCells[slotIndex + 1U];
            const bool pairCanCoalesce =
                maximumMergedCells >= 2 && firstRock.column == secondRock.column &&
                firstNeighbor.column == secondNeighbor.column &&
                packedSurfaceAlbedosCompatible(readSurfaceCellPackedAlbedo(firstRock),
                                               readSurfaceCellPackedAlbedo(secondRock)) &&
                std::abs(firstRock.surfaceTemperatureKelvin - secondRock.surfaceTemperatureKelvin) <=
                    maximumMergedWallTemperatureSpanKelvin;
            if (pairCanCoalesce) {
                SampledSurfaceCell averagedRock = firstRock;
                averagedRock.surfaceTemperatureKelvin =
                    0.5f * (firstRock.surfaceTemperatureKelvin + secondRock.surfaceTemperatureKelvin);
                mergeGeneralSegmentSpans(destination, chunk, lineOrigin, lineTangent, reverseEndpoints, slot, slot + 2,
                                         averagedRock, firstNeighbor, maximumMergedCells, strips);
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
        const glm::ivec2 firstVertex = lineOrigin + slot * lineTangent;
        const glm::ivec2 secondVertex = lineOrigin + (slot + 1) * lineTangent;
        if (readSurfaceWallVertexStitchBits(coarseEdges, firstVertex) != 0U ||
            readSurfaceWallVertexStitchBits(coarseEdges, secondVertex) != 0U) {
            flushAll();
            emitUnmerged(slot, slot + 1, rockCells[static_cast<std::size_t>(slot)],
                         neighborCells[static_cast<std::size_t>(slot)]);
            continue;
        }
        mergeGeneralSegmentSpans(destination, chunk, lineOrigin, lineTangent, reverseEndpoints, slot, slot + 1,
                                 rockCells[static_cast<std::size_t>(slot)],
                                 neighborCells[static_cast<std::size_t>(slot)], maximumMergedCells, strips);
    }
    flushAll();
}

} // namespace

void appendGreedyInteriorSurfaceWalls(std::vector<glm::vec4>& destination, glm::vec4 chunk,
                                      const SampledChunkCells& cells, double planetRadiusMeters,
                                      bool chunkHasSurfaceGaps) {
    const int maximumMergedCells = computeMaximumMergedWallCells(chunk.z, planetRadiusMeters);
    if (!chunkHasSurfaceGaps) {
        appendGreedySimpleInteriorSurfaceWalls(destination, chunk, cells, maximumMergedCells);
        return;
    }

    std::array<SampledSurfaceCell, cellsPerSurfaceChunkSide> firstSide{};
    std::array<SampledSurfaceCell, cellsPerSurfaceChunkSide> secondSide{};
    const auto emitBoth = [&](glm::ivec2 origin, glm::ivec2 tangent, bool firstReverse) {
        emitGeneralLineDirection(destination, chunk, origin, tangent, firstReverse, false, firstSide, secondSide,
                                 maximumMergedCells);
        emitGeneralLineDirection(destination, chunk, origin, tangent, !firstReverse, false, secondSide, firstSide,
                                 maximumMergedCells);
    };
    for (int east = 1; east < cellsPerSide; ++east) {
        for (int south = 0; south < cellsPerSide; ++south) {
            const auto rowBase = static_cast<std::size_t>(south) * cellsPerSurfaceChunkSide;
            firstSide[static_cast<std::size_t>(south)] = cells[rowBase + static_cast<std::size_t>(east - 1)];
            secondSide[static_cast<std::size_t>(south)] = cells[rowBase + static_cast<std::size_t>(east)];
        }
        emitBoth({east, 0}, {0, 1}, true);
    }
    for (int south = 1; south < cellsPerSide; ++south) {
        const auto northRow = static_cast<std::size_t>(south - 1) * cellsPerSurfaceChunkSide;
        const auto southRow = static_cast<std::size_t>(south) * cellsPerSurfaceChunkSide;
        for (int east = 0; east < cellsPerSide; ++east) {
            firstSide[static_cast<std::size_t>(east)] = cells[northRow + static_cast<std::size_t>(east)];
            secondSide[static_cast<std::size_t>(east)] = cells[southRow + static_cast<std::size_t>(east)];
        }
        emitBoth({0, south}, {1, 0}, false);
    }
}

void appendGreedyBorderLineWalls(std::vector<glm::vec4>& destination, glm::vec4 chunk,
                                 const SurfaceBorderSideDescriptor& sideDescriptor, bool coarseNeighbor,
                                 const SampledChunkCells& cells,
                                 const std::array<SampledSurfaceCell, cellsPerSurfaceChunkSide>& neighborCells,
                                 double planetRadiusMeters) {
    const int maximumMergedCells = computeMaximumMergedWallCells(chunk.z, planetRadiusMeters);
    std::array<SampledSurfaceCell, cellsPerSurfaceChunkSide> insideCells{};
    int insideIndex = sideDescriptor.insideStartIndex;
    for (int slot = 0; slot < cellsPerSide; ++slot, insideIndex += sideDescriptor.insideStride) {
        insideCells[static_cast<std::size_t>(slot)] = cells[static_cast<std::size_t>(insideIndex)];
    }
    emitGeneralLineDirection(destination, chunk, sideDescriptor.startVertex, sideDescriptor.tangentDirection, false,
                             coarseNeighbor, insideCells, neighborCells, maximumMergedCells);
    emitGeneralLineDirection(destination, chunk, sideDescriptor.startVertex, sideDescriptor.tangentDirection, true,
                             coarseNeighbor, neighborCells, insideCells, maximumMergedCells);
}

} // namespace derivean::render::world
