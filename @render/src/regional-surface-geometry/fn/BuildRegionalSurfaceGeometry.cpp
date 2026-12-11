#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>

namespace derivean::render::world {

namespace {

using namespace engine::surfaceExplorer;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);
using RoofCellValues = std::array<float, cellsPerSide * cellsPerSide>;

struct SampledSurfaceCell {
    float elevationMeters = 0.0f;
    float surfaceTemperatureKelvin = 0.0f;
};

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

void appendUniformRoof(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, float elevation,
                       float surfaceTemperatureKelvin) {
    const bool joinsFinerRoof = static_cast<unsigned>(chunk.w) >> 4U;
    auto& roofWords = joinsFinerRoof ? geometry.transitionRoofScratch : geometry.drawWords;
    roofWords.push_back(chunk);
    roofWords.emplace_back(elevation, surfaceTemperatureKelvin, 0.0f, 0.0f);
    if (joinsFinerRoof) {
        ++geometry.transitionChunkCount;
    } else {
        ++geometry.chunkCount;
    }
}

void appendRoof(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, const RoofCellValues& elevations,
                const RoofCellValues& temperatures) {
    const bool uniformElevation = std::ranges::all_of(elevations, [&](float value) {
        return value == elevations.front();
    });
    const bool uniformTemperature = std::ranges::all_of(temperatures, [&](float value) {
        return value == temperatures.front();
    });
    if (uniformElevation && uniformTemperature) {
        appendUniformRoof(geometry, chunk, elevations.front(), temperatures.front());
        return;
    }
    geometry.mixedRoofScratch.push_back(chunk);
    for (std::size_t index = 0U; index < elevations.size(); index += 4U) {
        geometry.mixedRoofScratch.emplace_back(elevations[index], elevations[index + 1U], elevations[index + 2U],
                                               elevations[index + 3U]);
    }
    for (std::size_t index = 0U; index < temperatures.size(); index += 4U) {
        geometry.mixedRoofScratch.emplace_back(temperatures[index], temperatures[index + 1U], temperatures[index + 2U],
                                               temperatures[index + 3U]);
    }
    ++geometry.mixedChunkCount;
}

void appendRiser(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, glm::ivec2 start, glm::ivec2 end,
                 SampledSurfaceCell inside, SampledSurfaceCell outside) {
    if (inside.elevationMeters == outside.elevationMeters) {
        return;
    }
    float wallTemperatureKelvin = inside.surfaceTemperatureKelvin;
    if (inside.elevationMeters < outside.elevationMeters) {
        std::swap(start, end);
        wallTemperatureKelvin = outside.surfaceTemperatureKelvin;
    }
    const auto [lower, upper] = std::minmax(inside.elevationMeters, outside.elevationMeters);
    appendRegionalSurfaceWall(geometry.wallScratch, chunk, start, end, lower, upper, wallTemperatureKelvin);
}

void appendInteriorRisers(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, const RoofCellValues& elevations,
                          const RoofCellValues& temperatures) {
    for (int south = 0; south < cellsPerSide; ++south) {
        for (int east = 0; east < cellsPerSide; ++east) {
            const std::size_t index = static_cast<std::size_t>(south) * static_cast<std::size_t>(cellsPerSide) +
                                      static_cast<std::size_t>(east);
            const SampledSurfaceCell current{elevations[index], temperatures[index]};
            if (east + 1 < cellsPerSide) {
                appendRiser(geometry, chunk, {east + 1, south + 1}, {east + 1, south}, current,
                            {elevations[index + 1U], temperatures[index + 1U]});
            }
            if (south + 1 < cellsPerSide) {
                appendRiser(geometry, chunk, {east, south + 1}, {east + 1, south + 1}, current,
                            {elevations[index + cellsPerSide], temperatures[index + cellsPerSide]});
            }
        }
    }
}

template <typename ReadSurfaceCell>
void appendBorderRisers(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, const RoofCellValues& elevations,
                        const RoofCellValues& temperatures, const ReadSurfaceCell& readSurfaceCell) {
    const auto edgeFlags = static_cast<unsigned>(chunk.w);
    const auto finerEdges = edgeFlags >> 4U;
    const auto appendSide = [&](unsigned side, glm::ivec2 start, glm::ivec2 tangent, glm::dvec2 outward,
                                int insideIndex, int insideStride) {
        const bool coarseNeighbor = (edgeFlags & side) != 0;
        const bool sameSizeOwner = side == eastCoarseEdge || side == southCoarseEdge;
        // The fine side owns a 2:1 interface. Equal-sized tiles use east and south ownership.
        if ((finerEdges & side) != 0 || (!coarseNeighbor && !sameSizeOwner)) {
            return;
        }
        for (int offset = 0; offset < cellsPerSide; ++offset) {
            const auto first = start + offset * tangent;
            const auto second = first + tangent;
            const auto outside = 0.5 * (glm::dvec2(first) + glm::dvec2(second)) + 0.25 * outward;
            const SampledSurfaceCell neighbor = readSurfaceCell(outside, coarseNeighbor ? 2.0 : 1.0);
            appendRiser(geometry, chunk, first, second, {elevations[insideIndex], temperatures[insideIndex]}, neighbor);
            insideIndex += insideStride;
        }
    };
    appendSide(westCoarseEdge, {0, 0}, {0, 1}, {-1.0, 0.0}, 0, cellsPerSide);
    appendSide(eastCoarseEdge, {cellsPerSide, cellsPerSide}, {0, -1}, {1.0, 0.0}, cellsPerSide * cellsPerSide - 1,
               -cellsPerSide);
    appendSide(northCoarseEdge, {cellsPerSide, 0}, {-1, 0}, {0.0, -1.0}, cellsPerSide - 1, -1);
    appendSide(southCoarseEdge, {0, cellsPerSide}, {1, 0}, {0.0, 1.0}, cellsPerSide * (cellsPerSide - 1), 1);
}

void appendPlanetaryChunk(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, const PlanetarySurfaceRelief& relief,
                          const SurfaceExplorer& explorer, double radiusMeters, std::uint32_t& hintTriangleIndex) {
    const double spacing = static_cast<double>(chunk.z) / cellsPerSide;
    const auto origin = glm::dvec2(chunk.x, chunk.y);
    const auto locateCell = [&](glm::dvec2 positionMeters) {
        const auto direction = chartDirection(explorer, positionMeters, radiusMeters);
        return simulation::sphere::locateDelaunayBarycentricWithHint(
                   *relief.grid, {direction.x, direction.y, direction.z}, hintTriangleIndex)
            .nearestCellIndex;
    };
    // Pad by two cell spacings to cover coarse 2:1 neighbor lookups along tile joins.
    const double borderPad = 2.0 * spacing;
    const std::uint32_t northWestCell = locateCell(origin + glm::dvec2{-borderPad, -borderPad});
    const std::uint32_t northEastCell = locateCell(origin + glm::dvec2{chunk.z + borderPad, -borderPad});
    const std::uint32_t southWestCell = locateCell(origin + glm::dvec2{-borderPad, chunk.z + borderPad});
    const std::uint32_t southEastCell = locateCell(origin + glm::dvec2{chunk.z + borderPad, chunk.z + borderPad});
    // Spherical Voronoi cells are convex on the sphere (great circles map to straight lines on the gnomonic chart).
    if (northWestCell == northEastCell && northWestCell == southWestCell && northWestCell == southEastCell) {
        appendUniformRoof(geometry, chunk,
                          static_cast<float>(surfaceVoxelColumnElevationMeters(relief.cellColumns[northWestCell])),
                          readPlanetaryCellTemperatureKelvin(relief, northWestCell));
        return;
    }

    const auto readSurfaceCell = [&](glm::dvec2 cellCoordinate, double scale) {
        const double neighborSpacing = scale * spacing;
        const auto meters = origin + cellCoordinate * spacing;
        const auto center = (glm::floor(meters / neighborSpacing) + 0.5) * neighborSpacing;
        const std::uint32_t cellIndex = locateCell(center);
        return SampledSurfaceCell{
            .elevationMeters = static_cast<float>(surfaceVoxelColumnElevationMeters(relief.cellColumns[cellIndex])),
            .surfaceTemperatureKelvin = readPlanetaryCellTemperatureKelvin(relief, cellIndex),
        };
    };
    RoofCellValues elevations{};
    RoofCellValues temperatures{};
    for (std::size_t index = 0U; index < elevations.size(); ++index) {
        const std::size_t columnIndex = index % cellsPerSide;
        const std::size_t rowIndex = index / cellsPerSide;
        const SampledSurfaceCell sampled =
            readSurfaceCell({static_cast<double>(columnIndex) + 0.5, static_cast<double>(rowIndex) + 0.5}, 1.0);
        elevations[index] = sampled.elevationMeters;
        temperatures[index] = sampled.surfaceTemperatureKelvin;
    }
    appendRoof(geometry, chunk, elevations, temperatures);
    appendInteriorRisers(geometry, chunk, elevations, temperatures);
    appendBorderRisers(geometry, chunk, elevations, temperatures, readSurfaceCell);
}

} // namespace

void buildRegionalSurfaceGeometry(RegionalSurfaceGeometry& geometry, PlanetSurfaceUniforms& uniforms,
                                  std::span<const glm::vec4> chunks, const SurfaceExplorer& explorer,
                                  double radiusMeters, const SurfaceRelief* relief) {
    geometry.drawWords.clear();
    geometry.transitionRoofScratch.clear();
    geometry.mixedRoofScratch.clear();
    geometry.wallScratch.clear();
    geometry.drawWords.reserve(chunks.size() * surfaceChunkDrawWords);
    geometry.chunkCount = geometry.transitionChunkCount = geometry.mixedChunkCount = geometry.wallCount = 0U;

    const PlanetarySurfaceRelief* planetary =
        relief != nullptr && relief->planetaryCells && hasValidPlanetarySurfaceRelief(*relief->planetaryCells)
            ? &*relief->planetaryCells
            : nullptr;

    if (planetary == nullptr || (planetary->isUniformElevation && planetary->isUniformTemperature)) {
        const float elevation =
            planetary != nullptr ? static_cast<float>(surfaceVoxelColumnElevationMeters(planetary->cellColumns.front()))
            : relief != nullptr  ? static_cast<float>(surfaceVoxelColumnElevationMeters(relief->reference))
                                 : 0.0f;
        const float surfaceTemperatureKelvin =
            planetary != nullptr ? readPlanetaryCellTemperatureKelvin(*planetary, 0U) : 0.0f;
        for (const auto chunk : chunks) {
            appendUniformRoof(geometry, chunk, elevation, surfaceTemperatureKelvin);
        }
    } else {
        std::uint32_t hintTriangleIndex = 0U;
        for (const auto chunk : chunks) {
            appendPlanetaryChunk(geometry, chunk, *planetary, explorer, radiusMeters, hintTriangleIndex);
        }
    }

    uniforms.regionalGeometry.w = static_cast<std::uint32_t>(geometry.drawWords.size());
    geometry.drawWords.insert(geometry.drawWords.end(), geometry.transitionRoofScratch.begin(),
                              geometry.transitionRoofScratch.end());
    uniforms.regionalGeometry.z = static_cast<std::uint32_t>(geometry.drawWords.size());
    geometry.drawWords.insert(geometry.drawWords.end(), geometry.mixedRoofScratch.begin(),
                              geometry.mixedRoofScratch.end());
    uniforms.regionalGeometry.x = static_cast<std::uint32_t>(geometry.drawWords.size());
    geometry.wallCount = static_cast<std::uint32_t>(geometry.wallScratch.size() / surfaceWallDrawWords);
    geometry.drawWords.insert(geometry.drawWords.end(), geometry.wallScratch.begin(), geometry.wallScratch.end());
}

} // namespace derivean::render::world
