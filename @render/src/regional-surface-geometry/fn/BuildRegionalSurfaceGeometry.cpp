#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/AppendRegionalSurfaceBatches.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "surface-chunk-cache/fn/BakePlanetarySurfaceChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <cstdint>
#include <vector>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;

void appendBakedChunkToRegionalBatch(RegionalSurfaceGeometry& geometry, const CachedSurfaceChunkGeometry& baked) {
    switch (baked.roofKind) {
    case SurfaceChunkRoofKind::Uniform:
        geometry.drawWords.push_back(baked.uniformRoofWords[0]);
        geometry.drawWords.push_back(baked.uniformRoofWords[1]);
        ++geometry.chunkCount;
        break;
    case SurfaceChunkRoofKind::Transition:
        geometry.transitionRoofScratch.push_back(baked.uniformRoofWords[0]);
        geometry.transitionRoofScratch.push_back(baked.uniformRoofWords[1]);
        ++geometry.transitionChunkCount;
        break;
    case SurfaceChunkRoofKind::Mixed:
        appendRegionalSurfaceRecords(geometry.mixedRoofScratch, baked.mixedRoofWords);
        ++geometry.mixedChunkCount;
        break;
    case SurfaceChunkRoofKind::Heightfield:
        appendRegionalSurfaceRecords(geometry.heightfieldRoofScratch, baked.heightfieldRoofWords);
        ++geometry.heightfieldChunkCount;
        break;
    }
    appendRegionalSurfaceRecords(geometry.gapScratch, baked.gapWords);
    appendRegionalSurfaceRecords(geometry.wallScratch, baked.wallWords);
    appendRegionalSurfaceRecords(geometry.waterSurfaceScratch, baked.waterSurfaceWords);
    appendRegionalSurfaceRecords(geometry.waterVoxelRoofScratch, baked.waterVoxelRoofWords);
    appendRegionalSurfaceRecords(geometry.waterWallScratch, baked.waterWallWords);
}

} // namespace

void populateRegionalSurfaceGeometry(RegionalSurfaceGeometry& geometry, std::span<const glm::vec4> chunks,
                                     const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief* relief,
                                     core::WorkQueue* workQueue, std::vector<RegionalSurfaceGeometry>* scratchBatches) {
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
        const glm::vec3 uniformAlbedo =
            planetary != nullptr ? readPlanetaryCellMatteAlbedoRgb(*planetary, 0U) : defaultMatteSurfaceAlbedoRgb;
        const SampledSurfaceCell uniformCell{
            .column = planetary != nullptr ? planetary->cellColumns.front()
                      : relief != nullptr  ? relief->reference
                                           : SurfaceVoxelColumn{},
            .surfaceTemperatureKelvin =
                planetary != nullptr ? readPlanetaryCellTemperatureKelvin(*planetary, 0U) : 0.0f,
            .matteAlbedoRgb = uniformAlbedo,
            .packedMatteAlbedo =
                packSurfaceMatteAlbedoToSafeFloat(uniformAlbedo, computeUniformPlanetaryLiquidWaterFraction(planetary),
                                                  computeUniformPlanetaryContinuousWaterMeshFlag(planetary)),
        };
        CachedSurfaceChunkGeometry baked{};
        for (const auto chunk : chunks) {
            bakeUniformSurfaceChunk(baked, chunk, uniformCell);
            appendBakedChunkToRegionalBatch(geometry, baked);
        }
        return;
    }

    std::vector<RegionalSurfaceGeometry> localScratch;
    auto& scratch = scratchBatches != nullptr ? *scratchBatches : localScratch;
    appendRegionalSurfaceBatches(
        geometry, chunks,
        [&](glm::vec4 chunk) {
            return planSurfaceChunkSampling(chunk, *relief, *planetary, explorer, radiusMeters, false);
        },
        [&](RegionalSurfaceGeometry& batch, const SurfaceChunkSampling& sampling) {
            CachedSurfaceChunkGeometry baked{};
            bakePlanetarySurfaceChunk(baked, sampling, *relief, *planetary, explorer, radiusMeters, false);
            appendBakedChunkToRegionalBatch(batch, baked);
        },
        workQueue, scratch);
}

void finalizeRegionalSurfaceGeometry(RegionalSurfaceGeometry& geometry, PlanetSurfaceUniforms& uniforms) {
    uniforms.regionalGeometry.w = appendRegionalSurfaceRecords(geometry.drawWords, geometry.transitionRoofScratch);
    uniforms.regionalGeometry.z = appendRegionalSurfaceRecords(geometry.drawWords, geometry.mixedRoofScratch);
    uniforms.heightfieldOffset = appendRegionalSurfaceRecords(geometry.drawWords, geometry.heightfieldRoofScratch);
    uniforms.gapOffset = appendRegionalSurfaceRecords(geometry.drawWords, geometry.gapScratch);
    uniforms.regionalGeometry.x = appendRegionalSurfaceRecords(geometry.drawWords, geometry.wallScratch);
    static_cast<void>(appendRegionalSurfaceRecords(geometry.drawWords, geometry.farWallScratch));
    static_cast<void>(appendRegionalSurfaceRecords(geometry.drawWords, geometry.waterSurfaceScratch));
    static_cast<void>(appendRegionalSurfaceRecords(geometry.drawWords, geometry.waterVoxelRoofScratch));
    static_cast<void>(appendRegionalSurfaceRecords(geometry.drawWords, geometry.waterWallScratch));
    geometry.gapCount = static_cast<std::uint32_t>(geometry.gapScratch.size() / surfaceGapDrawWords);
    geometry.wallCount = static_cast<std::uint32_t>((geometry.wallScratch.size() + geometry.farWallScratch.size()) /
                                                    surfaceWallDrawWords);
    geometry.waterSurfaceChunkCount =
        static_cast<std::uint32_t>(geometry.waterSurfaceScratch.size() / waterSurfaceChunkDrawWords);
    geometry.waterVoxelRoofChunkCount =
        static_cast<std::uint32_t>(geometry.waterVoxelRoofScratch.size() / waterVoxelRoofChunkDrawWords);
    geometry.waterWallCount = static_cast<std::uint32_t>(geometry.waterWallScratch.size() / waterWallDrawWords);
}

void buildRegionalSurfaceGeometry(RegionalSurfaceGeometry& geometry, PlanetSurfaceUniforms& uniforms,
                                  std::span<const glm::vec4> chunks, const SurfaceExplorer& explorer,
                                  double radiusMeters, const SurfaceRelief* relief, core::WorkQueue* workQueue,
                                  std::vector<RegionalSurfaceGeometry>* scratchBatches) {
    populateRegionalSurfaceGeometry(geometry, chunks, explorer, radiusMeters, relief, workQueue, scratchBatches);
    finalizeRegionalSurfaceGeometry(geometry, uniforms);
}

} // namespace derivean::render::world
