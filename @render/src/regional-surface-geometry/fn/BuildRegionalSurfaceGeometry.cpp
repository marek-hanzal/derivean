#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "regional-lid-visibility/fn/ProjectRegionalLidBounds.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/schema/RegionalSurfaceCell.hpp"
#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "shear-fracture/constant/MaximumCoupledShearContacts.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::render::world {

namespace {

using namespace engine::surfaceExplorer;
using ::derivean::simulation::postImpact::postImpactPlanetRegionCount;
constexpr int cellsPerSide = static_cast<int>(cellsPerSurfaceChunkSide);
using RegionalCells = std::array<RegionalSurfaceCell, postImpactPlanetRegionCount>;
using RoofElevations = std::array<float, cellsPerSide * cellsPerSide>;

[[nodiscard]] RegionalCells describeRegions(const RegionalSurfaceRelief& relief, const SurfaceExplorer& explorer,
                                            double radiusMeters) {
    const auto& grid = ::derivean::simulation::postImpact::postImpactPlanetGrid();
    RegionalCells cells{};
    for (std::size_t region = 0; region < cells.size(); ++region) {
        const auto direction = grid.cellDirections[region];
        const glm::dvec3 worldDirection{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        cells[region] = {worldDirection,
                         {glm::dot(worldDirection, explorer.east) / radiusMeters,
                          glm::dot(worldDirection, explorer.south) / radiusMeters},
                         static_cast<float>(surfaceVoxelColumnElevationMeters(relief.columns[region]))};
    }
    return cells;
}

[[nodiscard]] glm::dvec3 chartDirection(const SurfaceExplorer& explorer, glm::dvec2 positionMeters,
                                        double radiusMeters) noexcept {
    const auto slope = positionMeters / radiusMeters;
    return surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y});
}

[[nodiscard]] std::span<const std::size_t> findNearbyRegions(std::span<std::size_t> selection,
                                                             const RegionalCells& regions, glm::dvec3 centerDirection,
                                                             double extentMeters) {
    const auto center = ::derivean::simulation::postImpact::locatePostImpactPlanetRegion(
        {centerDirection.x, centerDirection.y, centerDirection.z});
    std::size_t count = 0;
    for (std::size_t index = 0; index < regions.size(); ++index) {
        const auto offset = regions[index].worldDirection - regions[center].worldDirection;
        const auto gradient = regions[index].scoreGradientPerMeter - regions[center].scoreGradientPerMeter;
        const double maximumScore =
            glm::dot(offset, centerDirection) + extentMeters * (std::abs(gradient.x) + std::abs(gradient.y));
        // Preserve possible ties despite round-off in the projected bound.
        if (maximumScore >= -16.0 * std::numeric_limits<double>::epsilon()) {
            selection[count++] = index;
        }
    }
    return selection.first(count);
}

[[nodiscard]] std::size_t sampleRegion(const RegionalCells& regions, std::span<const std::size_t> candidates,
                                       glm::dvec3 worldDirection) {
    double nearestScore = -std::numeric_limits<double>::infinity();
    std::size_t selection = candidates.front();
    for (const auto index : candidates) {
        const auto& region = regions[index];
        // Match the simulation's tie-breaking even for a cell center exactly on a bisector.
        const double score = ::derivean::simulation::math::computeDotProduct(
            {region.worldDirection.x, region.worldDirection.y, region.worldDirection.z},
            {worldDirection.x, worldDirection.y, worldDirection.z});
        if (score > nearestScore) {
            nearestScore = score;
            selection = index;
        }
    }
    return selection;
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
    for (std::size_t index = 0; index < elevations.size(); index += 4U) {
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

void appendRegionalChunk(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, const RegionalCells& regions,
                         const SurfaceExplorer& explorer, double radiusMeters, const RegionalSurfaceRelief& relief,
                         std::span<const glm::dvec4> deformationBounds) {
    const double halfEdge = 0.5 * chunk.z;
    const double spacing = static_cast<double>(chunk.z) / cellsPerSide;
    const auto origin = glm::dvec2(chunk.x, chunk.y);
    std::array<std::size_t, postImpactPlanetRegionCount> candidateStorage{};
    // Include the neighboring cell centers used for exposed faces on tile boundaries.
    const auto candidates =
        findNearbyRegions(candidateStorage, regions,
                          chartDirection(explorer, origin + glm::dvec2(halfEdge), radiusMeters), halfEdge + spacing);
    const bool overlapsDeformation = std::ranges::any_of(deformationBounds, [&](const auto& bounds) {
        return origin.x - spacing <= bounds.z && origin.x + chunk.z + spacing >= bounds.x &&
               origin.y - spacing <= bounds.w && origin.y + chunk.z + spacing >= bounds.y;
    });
    const float firstElevation = regions[candidates.front()].elevationMeters;
    if (!overlapsDeformation && std::ranges::all_of(candidates, [&](auto index) {
            return regions[index].elevationMeters == firstElevation;
        })) {
        appendUniformRoof(geometry, chunk, firstElevation);
        return;
    }

    const auto readElevation = [&](glm::dvec2 cellCoordinate, double scale) {
        const double neighborSpacing = scale * spacing;
        const auto meters = origin + cellCoordinate * spacing;
        const auto center = (glm::floor(meters / neighborSpacing) + 0.5) * neighborSpacing;
        const auto direction = chartDirection(explorer, center, radiusMeters);
        const auto region = sampleRegion(regions, candidates, direction);
        return overlapsDeformation
                   ? static_cast<float>(readRegionalSurfaceElevationMeters(relief, region, direction, radiusMeters))
                   : regions[region].elevationMeters;
    };
    RoofElevations elevations{};
    for (std::size_t index = 0; index < elevations.size(); ++index) {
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
    const auto* elevations = relief && relief->regions ? &relief->regions->columns : nullptr;
    std::array<glm::dvec4, ::derivean::simulation::shearFracture::maximumCoupledShearContacts> boundsStorage{};
    std::size_t boundCount = 0;
    if (elevations) {
        for (const auto& deformation : relief->regions->lidDeformations) {
            if (const auto bounds = projectRegionalLidBounds(deformation, explorer, radiusMeters)) {
                boundsStorage[boundCount++] = *bounds;
            }
        }
    }
    const auto deformationBounds = std::span(boundsStorage).first(boundCount);
    if (!elevations || (deformationBounds.empty() && std::ranges::all_of(*elevations, [&](const auto& column) {
                            return column.topLayer == elevations->front().topLayer;
                        }))) {
        const float elevation = elevations ? static_cast<float>(surfaceVoxelColumnElevationMeters(elevations->front()))
                                : relief   ? static_cast<float>(surfaceVoxelColumnElevationMeters(relief->reference))
                                           : 0.0f;
        for (const auto chunk : chunks) {
            appendUniformRoof(geometry, chunk, elevation);
        }
    } else {
        const auto regions = describeRegions(*relief->regions, explorer, radiusMeters);
        for (const auto chunk : chunks) {
            appendRegionalChunk(geometry, chunk, regions, explorer, radiusMeters, *relief->regions, deformationBounds);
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
