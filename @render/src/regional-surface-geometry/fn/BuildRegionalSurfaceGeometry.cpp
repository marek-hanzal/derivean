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
using RoofElevations = std::array<float, cellsPerSide * cellsPerSide>;

[[nodiscard]] glm::dvec3 chartDirection(const SurfaceExplorer& explorer, glm::dvec2 positionMeters,
                                        double radiusMeters) noexcept {
    const auto slope = positionMeters / radiusMeters;
    return glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
}

void appendUniformRoof(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, float elevation) {
    const bool joinsFinerRoof = static_cast<unsigned>(chunk.w) >> 4U;
    auto& roofWords = joinsFinerRoof ? geometry.transitionRoofScratch : geometry.drawWords;
    roofWords.push_back(chunk);
    roofWords.emplace_back(elevation, 0.0f, 0.0f, 0.0f);
    if (joinsFinerRoof) {
        ++geometry.transitionChunkCount;
    } else {
        ++geometry.chunkCount;
    }
}

void appendRoof(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, const RoofElevations& elevations) {
    if (std::ranges::all_of(elevations, [&](float value) {
            return value == elevations.front();
        })) {
        appendUniformRoof(geometry, chunk, elevations.front());
        return;
    }
    geometry.mixedRoofScratch.push_back(chunk);
    for (std::size_t index = 0U; index < elevations.size(); index += 4U) {
        geometry.mixedRoofScratch.emplace_back(elevations[index], elevations[index + 1U], elevations[index + 2U],
                                               elevations[index + 3U]);
    }
    ++geometry.mixedChunkCount;
}

void appendRiser(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, glm::ivec2 start, glm::ivec2 end,
                 float insideElevation, float outsideElevation) {
    if (insideElevation == outsideElevation) {
        return;
    }
    if (insideElevation < outsideElevation) {
        std::swap(start, end);
    }
    const auto [lower, upper] = std::minmax(insideElevation, outsideElevation);
    appendRegionalSurfaceWall(geometry.wallScratch, chunk, start, end, lower, upper);
}

void appendInteriorRisers(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, const RoofElevations& elevations) {
    for (int south = 0; south < cellsPerSide; ++south) {
        for (int east = 0; east < cellsPerSide; ++east) {
            const std::size_t index = static_cast<std::size_t>(south) * static_cast<std::size_t>(cellsPerSide) +
                                      static_cast<std::size_t>(east);
            if (east + 1 < cellsPerSide) {
                appendRiser(geometry, chunk, {east + 1, south + 1}, {east + 1, south}, elevations[index],
                            elevations[index + 1U]);
            }
            if (south + 1 < cellsPerSide) {
                appendRiser(geometry, chunk, {east, south + 1}, {east + 1, south + 1}, elevations[index],
                            elevations[index + cellsPerSide]);
            }
        }
    }
}

template <typename ReadElevation>
void appendBorderRisers(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, const RoofElevations& elevations,
                        const ReadElevation& readElevation) {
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
            const float neighbor = readElevation(outside, coarseNeighbor ? 2.0 : 1.0);
            appendRiser(geometry, chunk, first, second, elevations[insideIndex], neighbor);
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
                          static_cast<float>(surfaceVoxelColumnElevationMeters(relief.cellColumns[northWestCell])));
        return;
    }

    const auto readElevation = [&](glm::dvec2 cellCoordinate, double scale) {
        const double neighborSpacing = scale * spacing;
        const auto meters = origin + cellCoordinate * spacing;
        const auto center = (glm::floor(meters / neighborSpacing) + 0.5) * neighborSpacing;
        const std::uint32_t cellIndex = locateCell(center);
        return static_cast<float>(surfaceVoxelColumnElevationMeters(relief.cellColumns[cellIndex]));
    };
    RoofElevations elevations{};
    for (std::size_t index = 0U; index < elevations.size(); ++index) {
        const std::size_t columnIndex = index % cellsPerSide;
        const std::size_t rowIndex = index / cellsPerSide;
        elevations[index] =
            readElevation({static_cast<double>(columnIndex) + 0.5, static_cast<double>(rowIndex) + 0.5}, 1.0);
    }
    appendRoof(geometry, chunk, elevations);
    appendInteriorRisers(geometry, chunk, elevations);
    appendBorderRisers(geometry, chunk, elevations, readElevation);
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

    if (planetary == nullptr || planetary->isUniformElevation) {
        const float elevation =
            planetary != nullptr ? static_cast<float>(surfaceVoxelColumnElevationMeters(planetary->cellColumns.front()))
            : relief != nullptr  ? static_cast<float>(surfaceVoxelColumnElevationMeters(relief->reference))
                                 : 0.0f;
        for (const auto chunk : chunks) {
            appendUniformRoof(geometry, chunk, elevation);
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
