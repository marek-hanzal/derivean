// Cohesive regional surface chunk geometry builder (~326 lines): owns convex-triangle uniform chunk proving,
// per-cell Voronoi + dynamic surface-flow relief sampling, roof/gap/wall GPU record packing, and WorkQueue assembly.
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/AppendRegionalSurfaceBatches.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "regional-surface-walls/fn/SplitRegionalSurfaceWalls.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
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

[[nodiscard]] float resolveRenderedSurfaceTemperatureKelvin(const SurfaceMaterialSample& sample) noexcept {
    return std::max(sample.surfaceTemperatureKelvin, sample.volcanicVentTemperatureKelvin);
}

void appendUniformRoof(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, const SampledSurfaceCell& cell) {
    const bool joinsFinerRoof = (static_cast<unsigned>(chunk.w) >> 4U) != 0U;
    auto& roofWords = joinsFinerRoof ? geometry.transitionRoofScratch : geometry.drawWords;
    roofWords.push_back(chunk);
    roofWords.emplace_back(static_cast<float>(surfaceVoxelColumnElevationMeters(cell.column)),
                           cell.surfaceTemperatureKelvin, packSurfaceMatteAlbedoToSafeFloat(cell.matteAlbedoRgb), 0.0f);
    if (joinsFinerRoof) {
        ++geometry.transitionChunkCount;
    } else {
        ++geometry.chunkCount;
    }
}

void appendGap(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, std::size_t index, const SampledSurfaceCell& cell) {
    geometry.gapScratch.push_back(chunk);
    geometry.gapScratch.emplace_back(static_cast<float>(cell.column.floorLayer * surfaceVoxelHeightMeters),
                                     static_cast<float>(cell.column.ceilingLayer * surfaceVoxelHeightMeters),
                                     cell.surfaceTemperatureKelvin, static_cast<float>(index));
    geometry.gapScratch.emplace_back(cell.matteAlbedoRgb, 1.0f);
}

void appendUniformChunk(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, const SampledSurfaceCell& cell) {
    appendUniformRoof(geometry, chunk, cell);
    if (hasSurfaceGap(cell.column)) {
        constexpr std::size_t cellCount =
            static_cast<std::size_t>(cellsPerSide) * static_cast<std::size_t>(cellsPerSide);
        for (std::size_t index = 0U; index < cellCount; ++index) {
            appendGap(geometry, chunk, index, cell);
        }
    }
}

void appendRoof(RegionalSurfaceGeometry& geometry, glm::vec4 chunk, const SampledChunkCells& cells) {
    const auto& first = cells.front();
    const float firstPackedAlbedo = packSurfaceMatteAlbedoToSafeFloat(first.matteAlbedoRgb);
    if (std::ranges::all_of(cells, [&](const SampledSurfaceCell& cell) {
            return cell.column.topLayer == first.column.topLayer &&
                   std::abs(cell.surfaceTemperatureKelvin - first.surfaceTemperatureKelvin) <= 0.5f &&
                   packSurfaceMatteAlbedoToSafeFloat(cell.matteAlbedoRgb) == firstPackedAlbedo;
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
        return static_cast<float>(surfaceVoxelColumnElevationMeters(cell.column));
    });
    appendValues([](const SampledSurfaceCell& cell) {
        return cell.surfaceTemperatureKelvin;
    });
    appendValues([](const SampledSurfaceCell& cell) {
        return packSurfaceMatteAlbedoToSafeFloat(cell.matteAlbedoRgb);
    });
    ++geometry.mixedChunkCount;
}

template <typename ReadSurfaceCell>
void appendBorderWalls(std::vector<glm::vec4>& wallDestination, glm::vec4 chunk, const SampledChunkCells& cells,
                       const ReadSurfaceCell& readSurfaceCell) {
    const auto edgeFlags = static_cast<unsigned>(chunk.w);
    const auto finerEdges = edgeFlags >> 4U;
    const auto appendSide = [&](unsigned side, glm::ivec2 start, glm::ivec2 tangent, glm::ivec2 outward,
                                int insideIndex, int insideStride) {
        const bool coarseNeighbor = (edgeFlags & side) != 0U;
        const bool sameSizeOwner = side == eastCoarseEdge || side == southCoarseEdge;
        if ((finerEdges & side) != 0U || (!coarseNeighbor && !sameSizeOwner)) {
            return;
        }
        const int width = coarseNeighbor ? 2 : 1;
        for (int offset = 0; offset < cellsPerSide; offset += width) {
            const auto corner = start + offset * tangent;
            const auto center = glm::dvec2(corner) + (0.5 * width) * glm::dvec2(tangent + outward);
            const auto neighbor = readSurfaceCell(center);
            for (int segment = 0; segment < width; ++segment) {
                const auto first = corner + segment * tangent;
                appendExposedSurfaceWalls(wallDestination, chunk, first, first + tangent,
                                          cells[static_cast<std::size_t>(insideIndex)], neighbor);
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

SurfaceChunkSampling planChunk(glm::vec4 chunk, const SurfaceRelief& relief, const PlanetarySurfaceRelief& planetary,
                               const SurfaceExplorer& explorer, double radiusMeters) noexcept {
    const double spacing = static_cast<double>(chunk.z) / cellsPerSide;
    const auto origin = glm::dvec2(chunk.x, chunk.y);
    const double borderPaddingMeters = 2.0 * spacing;
    const double farEdge = static_cast<double>(chunk.z) + borderPaddingMeters;
    const std::array corners{
        chartDirection(explorer, origin + glm::dvec2{-borderPaddingMeters, -borderPaddingMeters}, radiusMeters),
        chartDirection(explorer, origin + glm::dvec2{farEdge, -borderPaddingMeters}, radiusMeters),
        chartDirection(explorer, origin + glm::dvec2{-borderPaddingMeters, farEdge}, radiusMeters),
        chartDirection(explorer, origin + glm::dvec2{farEdge, farEdge}, radiusMeters),
    };

    std::uint32_t hint = invalidDelaunayTriangleHint;
    double firstElevation = 0.0;
    const auto firstSample = samplePlanetarySurfaceWithHint(planetary, corners.front(), hint, &firstElevation);
    if (planetary.hasSurfaceGaps) {
        return {chunk, firstSample.triangleIndex, std::nullopt};
    }
    if (relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow) &&
        chartBoundsOverlapLocalSurfaceFlow(*relief.localFlow, explorer, radiusMeters,
                                           origin - glm::dvec2{borderPaddingMeters}, origin + glm::dvec2{farEdge})) {
        return {chunk, firstSample.triangleIndex, std::nullopt};
    }

    double minimumElevation = firstElevation;
    double maximumElevation = firstElevation;
    const float firstTemperature = resolveRenderedSurfaceTemperatureKelvin(firstSample);
    float minimumTemperature = firstTemperature;
    float maximumTemperature = firstTemperature;
    glm::vec3 minimumAlbedo = firstSample.matteAlbedoRgb;
    glm::vec3 maximumAlbedo = firstSample.matteAlbedoRgb;
    glm::vec3 albedoSum = firstSample.matteAlbedoRgb;
    float temperatureSum = firstTemperature;
    bool sameTriangleAndColumn = true;

    for (std::size_t cornerIndex = 1U; cornerIndex < corners.size(); ++cornerIndex) {
        double cornerElevation = 0.0;
        const auto sample = samplePlanetarySurfaceWithHint(planetary, corners[cornerIndex], hint, &cornerElevation);
        if (sample.triangleIndex != firstSample.triangleIndex || sample.column != firstSample.column) {
            sameTriangleAndColumn = false;
            break;
        }
        const float sampleTemperature = resolveRenderedSurfaceTemperatureKelvin(sample);
        minimumElevation = std::min(minimumElevation, cornerElevation);
        maximumElevation = std::max(maximumElevation, cornerElevation);
        minimumTemperature = std::min(minimumTemperature, sampleTemperature);
        maximumTemperature = std::max(maximumTemperature, sampleTemperature);
        minimumAlbedo = glm::min(minimumAlbedo, sample.matteAlbedoRgb);
        maximumAlbedo = glm::max(maximumAlbedo, sample.matteAlbedoRgb);
        albedoSum += sample.matteAlbedoRgb;
        temperatureSum += sampleTemperature;
    }

    if (sameTriangleAndColumn) {
        const double bandCenter = surfaceVoxelColumnElevationMeters(firstSample.column);
        const double safeHalfBand = 0.45 * surfaceVoxelHeightMeters;
        const glm::vec3 albedoSpan = maximumAlbedo - minimumAlbedo;
        const float maximumAlbedoSpan = std::max({albedoSpan.r, albedoSpan.g, albedoSpan.b});
        if (minimumElevation >= bandCenter - safeHalfBand && maximumElevation <= bandCenter + safeHalfBand &&
            (maximumTemperature - minimumTemperature) <= 1.5f && maximumAlbedoSpan <= 0.004f) {
            return {chunk, firstSample.triangleIndex,
                    SampledSurfaceCell{
                        .column = firstSample.column,
                        .surfaceTemperatureKelvin = 0.25f * temperatureSum,
                        .matteAlbedoRgb = 0.25f * albedoSum,
                    }};
        }
    }

    return {chunk, firstSample.triangleIndex, std::nullopt};
}

void appendPlanetaryChunk(RegionalSurfaceGeometry& geometry, const SurfaceChunkSampling& sampling,
                          const SurfaceRelief& relief, const PlanetarySurfaceRelief& planetary,
                          const SurfaceExplorer& explorer, double radiusMeters) {
    const auto& [chunk, hintSeed, uniformCell] = sampling;
    if (uniformCell) {
        appendUniformChunk(geometry, chunk, *uniformCell);
        return;
    }
    const double spacing = static_cast<double>(chunk.z) / cellsPerSide;
    const auto origin = glm::dvec2(chunk.x, chunk.y);
    const double borderPad = 2.0 * spacing;
    const bool touchesLocalFlow =
        relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow) &&
        chartBoundsOverlapLocalSurfaceFlow(*relief.localFlow, explorer, radiusMeters, origin - glm::dvec2{borderPad},
                                           origin + glm::dvec2{static_cast<double>(chunk.z) + borderPad});
    std::uint32_t hintTriangleIndex = hintSeed;
    const auto readSurfaceCell = [&](glm::dvec2 center) {
        const auto direction = chartDirection(explorer, origin + center * spacing, radiusMeters);
        const auto sample = touchesLocalFlow ? sampleSurfaceReliefWithHint(relief, direction, hintTriangleIndex)
                                             : samplePlanetarySurfaceWithHint(planetary, direction, hintTriangleIndex);
        return SampledSurfaceCell{
            .column = sample.column,
            .surfaceTemperatureKelvin =
                touchesLocalFlow ? sample.surfaceTemperatureKelvin : resolveRenderedSurfaceTemperatureKelvin(sample),
            .matteAlbedoRgb = sample.matteAlbedoRgb,
        };
    };

    SampledChunkCells cells{};
    constexpr std::size_t sideCells = static_cast<std::size_t>(cellsPerSide);
    for (std::size_t index = 0U; index < cells.size(); ++index) {
        const std::size_t column = index % sideCells;
        const std::size_t row = index / sideCells;
        const auto center = glm::dvec2{static_cast<double>(column), static_cast<double>(row)} + 0.5;
        cells[index] = readSurfaceCell(center);
        if (hasSurfaceGap(cells[index].column)) {
            appendGap(geometry, chunk, index, cells[index]);
        }
    }
    appendRoof(geometry, chunk, cells);
    auto& wallDestination = chunk.z <= 4.0f ? geometry.wallScratch : geometry.farWallScratch;
    appendInteriorSurfaceWalls(wallDestination, chunk, cells);
    appendBorderWalls(wallDestination, chunk, cells, readSurfaceCell);
}

} // namespace

void populateRegionalSurfaceGeometry(RegionalSurfaceGeometry& geometry, std::span<const glm::vec4> chunks,
                                     const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief,
                                     core::WorkQueue* workQueue, std::vector<RegionalSurfaceGeometry>* scratchBatches,
                                     std::vector<StaticSurfaceChunkSlice>* chunkSlicesOut) {
    clearRegionalSurfaceBatch(geometry);
    geometry.drawWords.reserve(chunks.size() * surfaceChunkDrawWords);

    const PlanetarySurfaceRelief* planetary =
        relief != nullptr && relief->planetaryCells && hasValidPlanetarySurfaceRelief(*relief->planetaryCells)
            ? &*relief->planetaryCells
            : nullptr;
    const bool hasActiveLocalFlow =
        relief != nullptr && relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow);

    if (planetary == nullptr || (!hasActiveLocalFlow && planetary->isUniformElevation &&
                                 planetary->isUniformTemperature && planetary->isUniformAlbedo)) {
        const SampledSurfaceCell cell{
            .column = planetary != nullptr ? planetary->cellColumns.front()
                      : relief != nullptr  ? relief->reference
                                           : SurfaceVoxelColumn{},
            .surfaceTemperatureKelvin =
                planetary != nullptr ? readPlanetaryCellTemperatureKelvin(*planetary, 0U) : 0.0f,
            .matteAlbedoRgb =
                planetary != nullptr ? readPlanetaryCellMatteAlbedoRgb(*planetary, 0U) : defaultMatteSurfaceAlbedoRgb,
        };
        if (chunkSlicesOut != nullptr) {
            chunkSlicesOut->clear();
            chunkSlicesOut->reserve(chunks.size());
        }
        for (const auto chunk : chunks) {
            const SurfaceChunkSampling uniformSampling{chunk, invalidDelaunayTriangleHint, cell};
            appendChunkRecordingSlice(
                geometry, uniformSampling,
                [&](RegionalSurfaceGeometry& target, const SurfaceChunkSampling& sampling) {
                    appendUniformChunk(target, sampling.chunk, *sampling.uniformCell);
                },
                chunkSlicesOut);
        }
        return;
    }

    std::vector<RegionalSurfaceGeometry> localScratch;
    auto& scratch = scratchBatches != nullptr ? *scratchBatches : localScratch;
    appendRegionalSurfaceBatches(
        geometry, chunks,
        [&](glm::vec4 chunk) {
            return planChunk(chunk, *relief, *planetary, explorer, radiusMeters);
        },
        [&](RegionalSurfaceGeometry& batch, const SurfaceChunkSampling& sampling) {
            appendPlanetaryChunk(batch, sampling, *relief, *planetary, explorer, radiusMeters);
        },
        workQueue, scratch, chunkSlicesOut);
}

void finalizeRegionalSurfaceGeometry(RegionalSurfaceGeometry& geometry, PlanetSurfaceUniforms& uniforms) {
    uniforms.regionalGeometry.w = appendRegionalSurfaceRecords(geometry.drawWords, geometry.transitionRoofScratch);
    uniforms.regionalGeometry.z = appendRegionalSurfaceRecords(geometry.drawWords, geometry.mixedRoofScratch);
    uniforms.gapOffset = appendRegionalSurfaceRecords(geometry.drawWords, geometry.gapScratch);
    splitRegionalSurfaceWalls(geometry);
    uniforms.regionalGeometry.x = appendRegionalSurfaceRecords(geometry.drawWords, geometry.wallScratch);
    static_cast<void>(appendRegionalSurfaceRecords(geometry.drawWords, geometry.farWallScratch));
    geometry.gapCount = static_cast<std::uint32_t>(geometry.gapScratch.size() / surfaceGapDrawWords);
    geometry.wallCount = static_cast<std::uint32_t>((geometry.wallScratch.size() + geometry.farWallScratch.size()) /
                                                    surfaceWallDrawWords);
}

void buildRegionalSurfaceGeometry(RegionalSurfaceGeometry& geometry, PlanetSurfaceUniforms& uniforms,
                                  std::span<const glm::vec4> chunks, const SurfaceExplorer& explorer,
                                  double radiusMeters, const SurfaceRelief* relief, core::WorkQueue* workQueue,
                                  std::vector<RegionalSurfaceGeometry>* scratchBatches) {
    populateRegionalSurfaceGeometry(geometry, chunks, explorer, radiusMeters, relief, workQueue, scratchBatches);
    finalizeRegionalSurfaceGeometry(geometry, uniforms);
}

} // namespace derivean::render::world
