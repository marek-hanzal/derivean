#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"

#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "regional-surface-geometry/schema/RegionalSurfaceCell.hpp"
#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <glm/geometric.hpp>

namespace derivean::render::world {

namespace {

using namespace engine::surfaceExplorer;
using ::derivean::simulation::postImpact::postImpactPlanetRegionCount;
using RegionalCells = std::array<RegionalSurfaceCell, postImpactPlanetRegionCount>;

[[nodiscard]] RegionalCells projectRegions(PlanetSurfaceUniforms& uniforms,
    const RegionalSurfaceRelief& relief, const SurfaceExplorer& explorer, double radiusMeters) {
    const auto& grid = ::derivean::simulation::postImpact::postImpactPlanetGrid();
    RegionalCells cells{};
    const auto direction = [&](std::size_t index) {
        const auto value = grid.cellDirections[index];
        return glm::dvec3{value.coordinateX, value.coordinateY, value.coordinateZ};
    };
    for (std::size_t region = 0; region < cells.size(); ++region) {
        auto& cell = cells[region];
        cell.elevationMeters = surfaceVoxelColumnElevationMeters(relief.columns[region]);
        cell.planeCount = grid.cellPolygonVertexCounts[region];
        const auto center = direction(region);
        for (std::size_t index = 0; index < cell.planeCount; ++index) {
            const auto neighbor = grid.cellNeighborIndices[region][index];
            const auto difference = direction(neighbor) - center;
            const auto normal = glm::dvec2{glm::dot(difference, explorer.east), glm::dot(difference, explorer.south)};
            const double offset = glm::dot(difference, explorer.up) * radiusMeters;
            cell.planes[index] = {normal, offset, neighbor};
            uniforms.regionalBoundaries[region * regionalSurfacePlanesPerCell + index] =
                {glm::vec2{normal}, static_cast<float>(offset), static_cast<float>(neighbor + 1U)};
        }
    }
    return cells;
}

[[nodiscard]] bool mayCoverChunk(const RegionalSurfaceCell& cell, glm::dvec2 center, double halfEdge) noexcept {
    for (std::size_t index = 0; index < cell.planeCount; ++index) {
        const auto& plane = cell.planes[index];
        const double nearest = glm::dot(plane.normal, center) + plane.offsetMeters -
            halfEdge * (std::abs(plane.normal.x) + std::abs(plane.normal.y));
        if (nearest > 0.0) return false;
    }
    return true;
}

[[nodiscard]] bool clipLine(glm::dvec2 origin, glm::dvec2 tangent, glm::dvec2 normal,
    double offsetMeters, double& begin, double& end) noexcept {
    const double slope = glm::dot(tangent, normal);
    const double distance = glm::dot(origin, normal) + offsetMeters;
    if (slope == 0.0) return distance <= 0.0;
    const double crossing = -distance / slope;
    if (slope > 0.0) end = std::min(end, crossing);
    else begin = std::max(begin, crossing);
    return end > begin;
}

void appendChunkWall(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, const RegionalSurfaceCell& cell,
    const RegionalSurfaceCell& neighbor, std::size_t planeIndex, double radiusMeters) {
    const auto& plane = cell.planes[planeIndex];
    const double lengthSquared = glm::dot(plane.normal, plane.normal);
    if (lengthSquared <= std::numeric_limits<double>::epsilon()) return;
    const auto origin = -plane.offsetMeters * plane.normal / lengthSquared;
    const auto tangent = glm::dvec2{-plane.normal.y, plane.normal.x} / std::sqrt(lengthSquared);
    double begin = -std::numeric_limits<double>::infinity();
    double end = std::numeric_limits<double>::infinity();
    if (!clipLine(origin, tangent, {-1.0, 0.0}, chunk.x, begin, end) ||
        !clipLine(origin, tangent, {0.0, -1.0}, chunk.y, begin, end) ||
        !clipLine(origin, tangent, {1.0, 0.0}, -static_cast<double>(chunk.x) - chunk.z, begin, end) ||
        !clipLine(origin, tangent, {0.0, 1.0}, -static_cast<double>(chunk.y) - chunk.z, begin, end)) return;
    for (std::size_t index = 0; index < cell.planeCount; ++index) {
        if (index == planeIndex) continue;
        const auto& other = cell.planes[index];
        if (!clipLine(origin, tangent, other.normal, other.offsetMeters, begin, end)) return;
    }
    auto start = origin + tangent * begin;
    auto finish = origin + tangent * end;
    const auto low = std::min(cell.elevationMeters, neighbor.elevationMeters);
    const auto high = std::max(cell.elevationMeters, neighbor.elevationMeters);
    // Orient the riser normal from the higher region toward the lower region.
    if (cell.elevationMeters > neighbor.elevationMeters) std::swap(start, finish);
    appendRegionalSurfaceWall(geometry.wallScratch, chunk, start, finish, {plane.normal, plane.offsetMeters},
        low, high, radiusMeters);
}

void appendChunk(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, double elevation, std::size_t clippedRegion = 0U) {
    geometry.drawWords.push_back(chunk);
    geometry.drawWords.emplace_back(static_cast<float>(elevation), static_cast<float>(clippedRegion), 0.0f, 0.0f);
    ++geometry.chunkCount;
}

} // namespace

void buildRegionalSurfaceGeometry(RegionalSurfaceGeometry& geometry, PlanetSurfaceUniforms& uniforms,
    std::span<const glm::vec4> chunks, const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief) {
    geometry.drawWords.clear();
    geometry.wallScratch.clear();
    geometry.drawWords.reserve(chunks.size() * surfaceChunkDrawWords);
    geometry.chunkCount = geometry.wallCount = 0U;
    if (!relief || !relief->regions) {
        const double elevation = relief ? surfaceVoxelColumnElevationMeters(relief->reference) : 0.0;
        for (const auto chunk : chunks) appendChunk(geometry, chunk, elevation);
        return;
    }
    const auto& regions = *relief->regions;
    const double uniformElevation = surfaceVoxelColumnElevationMeters(regions.columns.front());
    if (std::ranges::all_of(regions.columns, [&](const auto& column) {
            return surfaceVoxelColumnElevationMeters(column) == uniformElevation;
        })) {
        for (const auto chunk : chunks) appendChunk(geometry, chunk, uniformElevation);
        return;
    }
    const auto cells = projectRegions(uniforms, regions, explorer, radiusMeters);
    for (const auto chunk : chunks) {
        std::array<bool, postImpactPlanetRegionCount> candidates{};
        const double halfEdge = 0.5 * chunk.z;
        const auto center = glm::dvec2{chunk.x + halfEdge, chunk.y + halfEdge};
        const auto direction = explorer.up + explorer.east * (center.x / radiusMeters) + explorer.south * (center.y / radiusMeters);
        const double centerElevation = surfaceVoxelColumnElevationMeters(readRegionalSurfaceColumn(regions, direction));
        bool mixed = false;
        for (std::size_t region = 0; region < cells.size(); ++region) {
            candidates[region] = mayCoverChunk(cells[region], center, halfEdge);
            mixed |= candidates[region] && cells[region].elevationMeters != centerElevation;
        }
        if (!mixed) {
            appendChunk(geometry, chunk, centerElevation);
            continue;
        }
        for (std::size_t region = 0; region < cells.size(); ++region) {
            if (!candidates[region]) continue;
            const auto& cell = cells[region];
            appendChunk(geometry, chunk, cell.elevationMeters, region + 1U);
            for (std::size_t index = 0; index < cell.planeCount; ++index) {
                const auto neighbor = cell.planes[index].neighbor;
                if (neighbor <= region || !candidates[neighbor] || cells[neighbor].elevationMeters == cell.elevationMeters) continue;
                appendChunkWall(geometry, chunk, cell, cells[neighbor], index, radiusMeters);
            }
        }
    }
    uniforms.regionalGeometry.x = static_cast<std::uint32_t>(geometry.drawWords.size());
    geometry.wallCount = static_cast<std::uint32_t>(geometry.wallScratch.size() / surfaceWallDrawWords);
    geometry.drawWords.insert(geometry.drawWords.end(), geometry.wallScratch.begin(), geometry.wallScratch.end());
}

} // namespace derivean::render::world
