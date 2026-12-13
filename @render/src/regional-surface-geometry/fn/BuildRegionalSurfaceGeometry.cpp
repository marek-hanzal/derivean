#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/AppendRegionalSurfaceBatches.hpp"
#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "regional-surface-walls/fn/SplitRegionalSurfaceWalls.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-terrain-range/fn/TerrainHeightRange.hpp"
#include "world-terrain/schema/Terrain.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::render::world {

namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);

[[nodiscard]] glm::dvec3 chartDirection(const SurfaceExplorer& explorer, glm::dvec2 positionMeters,
                                        double radiusMeters) noexcept {
    const auto slope = positionMeters / radiusMeters;
    return glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
}

[[nodiscard]] float readPlanetaryCellTemperatureKelvin(const PlanetarySurfaceRelief& relief,
                                                       std::size_t cellIndex) noexcept {
    return cellIndex < relief.cellSurfaceTemperaturesKelvin.size() ? relief.cellSurfaceTemperaturesKelvin[cellIndex]
                                                                   : 0.0f;
}

void appendUniformRoof(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, const SampledSurfaceCell& cell) {
    const bool joinsFinerRoof = static_cast<unsigned>(chunk.w) >> 4U;
    auto& roofWords = joinsFinerRoof ? geometry.transitionRoofScratch : geometry.drawWords;
    roofWords.push_back(chunk);
    roofWords.emplace_back(surfaceVoxelColumnElevationMeters(cell.column), cell.surfaceTemperatureKelvin, 0.0f, 0.0f);
    if (joinsFinerRoof) {
        ++geometry.transitionChunkCount;
    } else {
        ++geometry.chunkCount;
    }
}

void appendGap(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, std::size_t index, const SampledSurfaceCell& cell) {
    geometry.gapScratch.push_back(chunk);
    geometry.gapScratch.emplace_back(cell.column.floorLayer * surfaceVoxelHeightMeters,
                                     cell.column.ceilingLayer * surfaceVoxelHeightMeters, cell.surfaceTemperatureKelvin,
                                     static_cast<float>(index));
}

void appendUniformChunk(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, const SampledSurfaceCell& cell) {
    appendUniformRoof(geometry, chunk, cell);
    if (hasSurfaceGap(cell.column)) {
        for (std::size_t index = 0; index < cellsPerSide * cellsPerSide; ++index) {
            appendGap(geometry, chunk, index, cell);
        }
    }
}

void appendRoof(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, const SampledChunkCells& cells) {
    const auto& first = cells.front();
    if (std::ranges::all_of(cells, [&](const SampledSurfaceCell& cell) {
            return cell.column.topLayer == first.column.topLayer &&
                   cell.surfaceTemperatureKelvin == first.surfaceTemperatureKelvin;
        })) {
        appendUniformRoof(geometry, chunk, first);
        return;
    }
    geometry.mixedRoofScratch.push_back(chunk);
    const auto appendValues = [&](const auto& readValue) {
        for (std::size_t index = 0U; index < cells.size(); index += 4U) {
            geometry.mixedRoofScratch.emplace_back(readValue(cells[index]), readValue(cells[index + 1U]),
                                                   readValue(cells[index + 2U]), readValue(cells[index + 3U]));
        }
    };
    appendValues([](const SampledSurfaceCell& cell) {
        return surfaceVoxelColumnElevationMeters(cell.column);
    });
    appendValues([](const SampledSurfaceCell& cell) {
        return cell.surfaceTemperatureKelvin;
    });
    ++geometry.mixedChunkCount;
}

template <typename ReadSurfaceCell>
void appendBorderWalls(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, const SampledChunkCells& cells,
                       const ReadSurfaceCell& readSurfaceCell) {
    const auto edgeFlags = static_cast<unsigned>(chunk.w);
    const auto finerEdges = edgeFlags >> 4U;
    const auto appendSide = [&](unsigned side, glm::ivec2 start, glm::ivec2 tangent, glm::ivec2 outward,
                                int insideIndex, int insideStride) {
        const bool coarseNeighbor = (edgeFlags & side) != 0;
        const bool sameSizeOwner = side == eastCoarseEdge || side == southCoarseEdge;
        // The fine side owns a 2:1 interface. Equal-sized tiles use east and south ownership.
        if ((finerEdges & side) != 0 || (!coarseNeighbor && !sameSizeOwner)) {
            return;
        }
        // One coarse column faces two fine columns. Resolve its center on its own lattice.
        const int width = coarseNeighbor ? 2 : 1;
        for (int offset = 0; offset < cellsPerSide; offset += width) {
            const auto corner = start + offset * tangent;
            const auto center = glm::dvec2(corner) + (0.5 * width) * glm::dvec2(tangent + outward);
            const auto neighbor = readSurfaceCell(center);
            for (int segment = 0; segment < width; ++segment) {
                const auto first = corner + segment * tangent;
                appendExposedSurfaceWalls(geometry.wallScratch, chunk, first, first + tangent, cells[insideIndex],
                                          neighbor);
                insideIndex += insideStride;
            }
        }
    };
    appendSide(westCoarseEdge, {0, 0}, {0, 1}, {-1, 0}, 0, cellsPerSide);
    appendSide(eastCoarseEdge, {cellsPerSide, cellsPerSide}, {0, -1}, {1, 0}, cellsPerSide * cellsPerSide - 1,
               -cellsPerSide);
    appendSide(northCoarseEdge, {cellsPerSide, 0}, {-1, 0}, {0, -1}, cellsPerSide - 1, -1);
    appendSide(southCoarseEdge, {0, cellsPerSide}, {1, 0}, {0, 1}, cellsPerSide * (cellsPerSide - 1), 1);
}

SurfaceChunkSampling planChunk(glm::vec4 chunk, const PlanetarySurfaceRelief& relief, const SurfaceExplorer& explorer,
                               double radiusMeters) {
    const double spacing = static_cast<double>(chunk.z) / cellsPerSide;
    const auto origin = glm::dvec2(chunk.x, chunk.y);
    const auto corner = [&](double east, double south) {
        const auto direction = chartDirection(explorer, origin + glm::dvec2{east, south}, radiusMeters);
        return ::derivean::world::Vector3Double{direction.x, direction.y, direction.z};
    };
    // The affine chart before normalization puts all samples in this spherical hull,
    // including the border centres on the 2:1 neighbour lattice.
    const double borderPad = 2.0 * spacing;
    const double farEdge = chunk.z + borderPad;
    const std::array corners{corner(-borderPad, -borderPad), corner(farEdge, -borderPad), corner(-borderPad, farEdge),
                             corner(farEdge, farEdge)};
    const auto locateCell = [&](::derivean::world::Vector3Double direction) {
        return ::derivean::world::locateSurfaceCell(*relief.grid, direction);
    };
    auto commonCell = relief.grid->totalCellCount;
    if (relief.terrain && relief.terrain->base.panelWidth == relief.grid->panelWidth) {
        if (const auto range = ::derivean::world::terrainHeightRange(*relief.terrain, corners, commonCell)) {
            const auto column = makeSurfaceVoxelColumn(range->minimumHeightMeters);
            if (column == makeSurfaceVoxelColumn(range->maximumHeightMeters)) {
                return {chunk, commonCell, column};
            }
        }
    } else {
        const auto first = locateCell(corners.front());
        if (first == locateCell(corners[1]) && first == locateCell(corners[2]) && first == locateCell(corners[3])) {
            commonCell = first;
            if (!relief.terrain) {
                return {chunk, first, relief.cellColumns.at(first)};
            }
        }
    }

    return {chunk, commonCell, {}};
}

void appendPlanetaryChunk(RegionalSurfaceGeometry& geometry, const SurfaceChunkSampling& sampling,
                          const PlanetarySurfaceRelief& relief, const SurfaceExplorer& explorer, double radiusMeters) {
    const auto& [chunk, commonCell, uniformColumn] = sampling;
    if (uniformColumn) {
        appendUniformChunk(geometry, chunk, {*uniformColumn, readPlanetaryCellTemperatureKelvin(relief, commonCell)});
        return;
    }
    const double spacing = static_cast<double>(chunk.z) / cellsPerSide;
    const auto origin = glm::dvec2(chunk.x, chunk.y);

    // One convex grid cell still fixes the temperature when the bed or rifts vary.
    // When the temperature field is absent, terrainColumn already performs the only lookup needed.
    const bool locateSample =
        commonCell == relief.grid->totalCellCount && (!relief.terrain || !relief.cellSurfaceTemperaturesKelvin.empty());
    const auto readSurfaceCell = [&](glm::dvec2 center) {
        const auto direction = chartDirection(explorer, origin + center * spacing, radiusMeters);
        const auto cellIndex =
            locateSample ? ::derivean::world::locateSurfaceCell(*relief.grid, {direction.x, direction.y, direction.z})
                         : commonCell;
        return SampledSurfaceCell{
            .column =
                relief.terrain ? readPlanetarySurfaceVoxelColumn(relief, direction) : relief.cellColumns.at(cellIndex),
            .surfaceTemperatureKelvin = readPlanetaryCellTemperatureKelvin(relief, cellIndex),
        };
    };
    SampledChunkCells cells{};
    for (std::size_t index = 0U; index < cells.size(); ++index) {
        const auto center = glm::dvec2{index % cellsPerSide, index / cellsPerSide} + 0.5;
        cells[index] = readSurfaceCell(center);
        if (hasSurfaceGap(cells[index].column)) {
            appendGap(geometry, chunk, index, cells[index]);
        }
    }
    appendRoof(geometry, chunk, cells);
    appendInteriorSurfaceWalls(geometry.wallScratch, chunk, cells);
    appendBorderWalls(geometry, chunk, cells, readSurfaceCell);
}

} // namespace

void buildRegionalSurfaceGeometry(RegionalSurfaceGeometry& geometry, PlanetSurfaceUniforms& uniforms,
                                  std::span<const glm::vec4> chunks, const SurfaceExplorer& explorer,
                                  double radiusMeters, const SurfaceRelief* relief) {
    clearRegionalSurfaceBatch(geometry);
    geometry.drawWords.reserve(chunks.size() * surfaceChunkDrawWords);

    const PlanetarySurfaceRelief* planetary =
        relief != nullptr && relief->planetaryCells && hasValidPlanetarySurfaceRelief(*relief->planetaryCells)
            ? &*relief->planetaryCells
            : nullptr;

    if (planetary == nullptr ||
        (!planetary->terrain && planetary->isUniformElevation && planetary->isUniformTemperature)) {
        const SampledSurfaceCell cell{
            .column = planetary != nullptr ? planetary->cellColumns.front()
                      : relief != nullptr  ? relief->reference
                                           : SurfaceVoxelColumn{},
            .surfaceTemperatureKelvin =
                planetary != nullptr ? readPlanetaryCellTemperatureKelvin(*planetary, 0U) : 0.0f,
        };
        for (const auto chunk : chunks) {
            appendUniformChunk(geometry, chunk, cell);
        }
    } else {
        appendRegionalSurfaceBatches(
            geometry, chunks, planetary->terrain != nullptr,
            [&](glm::vec4 chunk) {
                return planChunk(chunk, *planetary, explorer, radiusMeters);
            },
            [&](RegionalSurfaceGeometry& batch, const SurfaceChunkSampling& sampling) {
                appendPlanetaryChunk(batch, sampling, *planetary, explorer, radiusMeters);
            });
    }

    uniforms.regionalGeometry.w = appendRegionalSurfaceRecords(geometry.drawWords, geometry.transitionRoofScratch);
    uniforms.regionalGeometry.z = appendRegionalSurfaceRecords(geometry.drawWords, geometry.mixedRoofScratch);
    uniforms.gapOffset = appendRegionalSurfaceRecords(geometry.drawWords, geometry.gapScratch);
    splitRegionalSurfaceWalls(geometry);
    uniforms.regionalGeometry.x = appendRegionalSurfaceRecords(geometry.drawWords, geometry.wallScratch);
    geometry.gapCount = static_cast<std::uint32_t>(geometry.gapScratch.size() / surfaceGapDrawWords);
    geometry.wallCount = static_cast<std::uint32_t>(geometry.wallScratch.size() / surfaceWallDrawWords);
}

} // namespace derivean::render::world
