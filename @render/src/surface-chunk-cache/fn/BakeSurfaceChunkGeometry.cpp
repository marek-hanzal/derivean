#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "regional-surface-walls/fn/SplitRegionalSurfaceWalls.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);
constexpr float maximumSplitChunkMeters = static_cast<float>(smallestSurfaceChunkMeters);

void appendGapRecord(std::vector<glm::vec4>& gapWords, glm::vec4 chunk, std::size_t cellIndex,
                     const SampledSurfaceCell& cell) {
    const float packedCeilingAlbedo = cell.packedMatteAlbedo != 0.0f
                                          ? cell.packedMatteAlbedo
                                          : packSurfaceMatteAlbedoToSafeFloat(cell.matteAlbedoRgb);
    const float packedFloorAlbedo = cell.packedGapFloorAlbedo != 0.0f ? cell.packedGapFloorAlbedo : packedCeilingAlbedo;
    gapWords.push_back(chunk);
    gapWords.emplace_back(static_cast<float>(cell.column.floorLayer * surfaceVoxelHeightMeters),
                          static_cast<float>(cell.column.ceilingLayer * surfaceVoxelHeightMeters),
                          cell.surfaceTemperatureKelvin, static_cast<float>(cellIndex));
    gapWords.emplace_back(packedFloorAlbedo, packedCeilingAlbedo, 0.0f, 1.0f);
}

void pushColumnCornerElevations(std::vector<WallExternalCornerElevation>& destination, std::uint64_t cornerKey,
                                const SurfaceVoxelColumn& column) {
    destination.push_back({cornerKey, static_cast<float>(column.topLayer * surfaceVoxelHeightMeters)});
    if (hasSurfaceGap(column)) {
        destination.push_back({cornerKey, static_cast<float>(column.floorLayer * surfaceVoxelHeightMeters)});
        destination.push_back({cornerKey, static_cast<float>(column.ceilingLayer * surfaceVoxelHeightMeters)});
    }
}

[[nodiscard]] bool hasAnyTallSurfaceWall(const std::vector<glm::vec4>& wallWords) noexcept {
    const std::size_t wallCount = wallWords.size() / surfaceWallDrawWords;
    for (std::size_t wallIndex = 0U; wallIndex < wallCount; ++wallIndex) {
        const glm::vec4& corners = wallWords[wallIndex * surfaceWallDrawWords + 1U];
        if (corners.z - corners.x > surfaceVoxelHeightMeters) {
            return true;
        }
    }
    return false;
}

} // namespace

bool surfaceBorderSideIsOwned(unsigned edgeFlags, unsigned sideBit) noexcept {
    const unsigned finerEdges = edgeFlags >> 4U;
    const bool coarseNeighbor = (edgeFlags & sideBit) != 0U;
    const bool sameSizeOwner = sideBit == eastCoarseEdge || sideBit == southCoarseEdge;
    return (finerEdges & sideBit) == 0U && (coarseNeighbor || sameSizeOwner);
}

void updateEstimatedSurfaceChunkBytes(CachedSurfaceChunkGeometry& output) noexcept {
    const std::size_t vectorWords = output.mixedRoofWords.capacity() + output.heightfieldRoofWords.capacity() +
                                    output.gapWords.capacity() + output.wallWords.capacity() +
                                    output.waterSurfaceWords.capacity() + output.waterVoxelRoofWords.capacity() +
                                    output.waterWallWords.capacity();
    output.estimatedBytes = sizeof(CachedSurfaceChunkGeometry) + vectorWords * sizeof(glm::vec4);
}

void bakeUniformSurfaceChunk(CachedSurfaceChunkGeometry& output, glm::vec4 chunk, const SampledSurfaceCell& cell) {
    output.mixedRoofWords.clear();
    output.heightfieldRoofWords.clear();
    output.gapWords.clear();
    output.wallWords.clear();
    output.waterSurfaceWords.clear();
    output.waterVoxelRoofWords.clear();
    output.waterWallWords.clear();
    output.bakedWithNonBlockingFallback = false;
    const bool joinsFinerRoof = (static_cast<unsigned>(chunk.w) >> 4U) != 0U;
    output.roofKind = joinsFinerRoof ? SurfaceChunkRoofKind::Transition : SurfaceChunkRoofKind::Uniform;
    const float packedAlbedo = cell.packedMatteAlbedo != 0.0f ? cell.packedMatteAlbedo
                                                              : packSurfaceMatteAlbedoToSafeFloat(cell.matteAlbedoRgb);
    output.uniformRoofWords[0] = chunk;
    output.uniformRoofWords[1] = {static_cast<float>(surfaceVoxelColumnElevationMeters(cell.column)),
                                  cell.surfaceTemperatureKelvin, packedAlbedo, 0.0f};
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

void bakeSampledSurfaceChunk(CachedSurfaceChunkGeometry& output, glm::vec4 chunk, const SampledChunkCells& cells,
                             const std::array<SurfaceChunkBorderLine, 4U>& borderLines, double planetRadiusMeters,
                             std::span<const WallExternalCornerElevation> extraCornerElevations,
                             const SurfaceChunkContinuousGrid* continuousGrid) {
    output.mixedRoofWords.clear();
    output.heightfieldRoofWords.clear();
    output.gapWords.clear();
    output.wallWords.clear();
    output.waterSurfaceWords.clear();
    output.waterVoxelRoofWords.clear();
    output.waterWallWords.clear();

    const auto& firstCell = cells.front();
    const float firstPackedAlbedo = firstCell.packedMatteAlbedo != 0.0f
                                        ? firstCell.packedMatteAlbedo
                                        : packSurfaceMatteAlbedoToSafeFloat(firstCell.matteAlbedoRgb);
    const bool firstContinuousWater = isPackedSurfaceContinuousLiquidWaterMesh(firstPackedAlbedo);
    const float firstRoofElevation = static_cast<float>(surfaceVoxelColumnElevationMeters(firstCell.column));
    bool uniformTopLayer = true;
    bool uniformRoof = true;
    bool hasMixedContinuousWaterBoundary = false;
    for (std::size_t cellIndex = 0U; cellIndex < cells.size(); ++cellIndex) {
        const auto& cell = cells[cellIndex];
        if (hasSurfaceGap(cell.column)) {
            appendGapRecord(output.gapWords, chunk, cellIndex, cell);
        }
        const float packed = cell.packedMatteAlbedo != 0.0f ? cell.packedMatteAlbedo
                                                            : packSurfaceMatteAlbedoToSafeFloat(cell.matteAlbedoRgb);
        if (isPackedSurfaceContinuousLiquidWaterMesh(packed) != firstContinuousWater) {
            hasMixedContinuousWaterBoundary = true;
        }
        if (cell.column.topLayer != firstCell.column.topLayer) {
            uniformTopLayer = false;
            uniformRoof = false;
        } else if (uniformRoof &&
                   (std::abs(cell.surfaceTemperatureKelvin - firstCell.surfaceTemperatureKelvin) > 0.5f ||
                    packed != firstPackedAlbedo)) {
            uniformRoof = false;
        }
    }

    // Do not downgrade gentle sloped fine chunks to flat Uniform records when continuous corners (including the 1-cell
    // ghost halo on continuous liquid water) tilt away from the quantized plane; otherwise distance geomorphing or
    // central-difference border normals would break parity across shared edges.
    if (uniformRoof && continuousGrid != nullptr) {
        for (int row = -1; row <= cellsPerSide + 1 && uniformRoof; ++row) {
            const bool interiorRow = row >= 0 && row <= cellsPerSide;
            for (int column = -1; column <= cellsPerSide + 1; ++column) {
                const bool interiorColumn = column >= 0 && column <= cellsPerSide;
                const bool inspectCorner =
                    firstContinuousWater ? (interiorRow || interiorColumn) : (interiorRow && interiorColumn);
                if (!inspectCorner) {
                    continue;
                }
                if (std::abs(continuousGrid->readCornerElevationMeters({column, row}) - firstRoofElevation) > 0.001f) {
                    uniformRoof = false;
                    break;
                }
            }
        }
    }

    if (uniformRoof) {
        const bool joinsFinerRoof = (static_cast<unsigned>(chunk.w) >> 4U) != 0U;
        output.roofKind = joinsFinerRoof ? SurfaceChunkRoofKind::Transition : SurfaceChunkRoofKind::Uniform;
        output.uniformRoofWords[0] = chunk;
        output.uniformRoofWords[1] = {firstRoofElevation, firstCell.surfaceTemperatureKelvin, firstPackedAlbedo, 0.0f};
    } else {
        output.roofKind = SurfaceChunkRoofKind::Mixed;
        output.mixedRoofWords.reserve(mixedSurfaceChunkDrawWords);
        output.mixedRoofWords.push_back(chunk);
        const auto appendValues = [&](const auto& readValue) {
            for (std::size_t cellIndex = 0U; cellIndex < cells.size(); cellIndex += 4U) {
                output.mixedRoofWords.emplace_back(readValue(cells[cellIndex]), readValue(cells[cellIndex + 1U]),
                                                   readValue(cells[cellIndex + 2U]), readValue(cells[cellIndex + 3U]));
            }
        };
        appendValues([](const SampledSurfaceCell& cell) {
            return static_cast<float>(surfaceVoxelColumnElevationMeters(cell.column));
        });
        appendValues([](const SampledSurfaceCell& cell) {
            return cell.surfaceTemperatureKelvin;
        });
        appendValues([](const SampledSurfaceCell& cell) {
            return cell.packedMatteAlbedo != 0.0f ? cell.packedMatteAlbedo
                                                  : packSurfaceMatteAlbedoToSafeFloat(cell.matteAlbedoRgb);
        });
        const SurfaceChunkContinuousGrid synthesizedGrid =
            continuousGrid == nullptr
                ? synthesizeContinuousCornerGridFromCells(cells, chunk.z / static_cast<float>(cellsPerSide))
                : SurfaceChunkContinuousGrid{};
        const auto& cornerElevations =
            continuousGrid != nullptr ? continuousGrid->cornerElevationsMeters : synthesizedGrid.cornerElevationsMeters;
        for (std::size_t wordIndex = 0U; wordIndex < heightfieldPaddedElevationWords; ++wordIndex) {
            const std::size_t base = wordIndex * 4U;
            output.mixedRoofWords.emplace_back(cornerElevations[base], cornerElevations[base + 1U],
                                               cornerElevations[base + 2U], cornerElevations[base + 3U]);
        }
    }

    const bool hasAnyGap = !output.gapWords.empty();
    if (!uniformTopLayer || hasAnyGap || hasMixedContinuousWaterBoundary) {
        appendGreedyInteriorSurfaceWalls(output.wallWords, chunk, cells, planetRadiusMeters, hasAnyGap, continuousGrid);
    }
    for (std::size_t sideIndex = 0U; sideIndex < surfaceBorderSideDescriptors.size(); ++sideIndex) {
        if (borderLines[sideIndex].owned) {
            appendGreedyBorderLineWalls(output.wallWords, chunk, surfaceBorderSideDescriptors[sideIndex],
                                        borderLines[sideIndex].coarseNeighbor, cells,
                                        borderLines[sideIndex].neighborCells, planetRadiusMeters, continuousGrid);
        }
    }

    if (chunk.z <= maximumSplitChunkMeters && hasAnyTallSurfaceWall(output.wallWords)) {
        std::vector<WallExternalCornerElevation> externalCorners(extraCornerElevations.begin(),
                                                                 extraCornerElevations.end());
        const float spacingMeters = chunk.z / static_cast<float>(cellsPerSide);
        for (std::size_t sideIndex = 0U; sideIndex < surfaceBorderSideDescriptors.size(); ++sideIndex) {
            if (!borderLines[sideIndex].owned) {
                continue;
            }
            const auto& descriptor = surfaceBorderSideDescriptors[sideIndex];
            for (int slot = 0; slot <= cellsPerSide; ++slot) {
                const glm::ivec2 vertex = descriptor.startVertex + slot * descriptor.tangentDirection;
                const glm::vec2 meters = glm::vec2(chunk.x, chunk.y) + glm::vec2(vertex) * spacingMeters;
                const std::uint64_t key = computeWallCornerOrderKey(meters.x, meters.y);
                if (slot > 0) {
                    pushColumnCornerElevations(
                        externalCorners, key,
                        borderLines[sideIndex].neighborCells[static_cast<std::size_t>(slot - 1)].column);
                }
                if (slot < cellsPerSide) {
                    pushColumnCornerElevations(
                        externalCorners, key,
                        borderLines[sideIndex].neighborCells[static_cast<std::size_t>(slot)].column);
                }
            }
        }
        splitChunkSurfaceWalls(output.wallWords, externalCorners);
    }

    updateEstimatedSurfaceChunkBytes(output);
}

} // namespace derivean::render::world
