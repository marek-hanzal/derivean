#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"

#include "archetype-fluid/service/TileFluidRenderer.hpp"
#include "planet-surface/constant/SurfaceUploadBudgetConstants.hpp"
#include "planet-surface/fn/HashSurfaceChunkKeys.hpp"
#include "planet-surface/fn/PreparePlanetSurfaceFrame.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainRenderer.hpp"
#include "three-band-terrain/fn/PartitionThreeBandTiles.hpp"
#include "three-band-terrain/service/BreaklineMeshletRenderer.hpp"
#include "three-band-terrain/service/HorizonEnvelopeRenderer.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>

namespace derivean::render::world {
namespace {

[[nodiscard]] std::uint64_t computeThreeBandChartIdentityHash(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                              const engine::surfaceExplorer::SurfaceRelief* relief,
                                                              double radiusMeters,
                                                              std::uint64_t landingGeneration) noexcept {
    std::uint64_t hash = mixSurfaceChunkHash(landingGeneration);
    hash ^= mixSurfaceChunkHash(std::bit_cast<std::uint64_t>(radiusMeters) + hash);
    hash ^= mixSurfaceChunkHash(std::bit_cast<std::uint64_t>(explorer.up.x) + hash);
    hash ^= mixSurfaceChunkHash(std::bit_cast<std::uint64_t>(explorer.up.y) + hash);
    hash ^= mixSurfaceChunkHash(std::bit_cast<std::uint64_t>(explorer.up.z) + hash);
    hash ^= mixSurfaceChunkHash(std::bit_cast<std::uint64_t>(explorer.east.x) + hash);
    hash ^= mixSurfaceChunkHash(std::bit_cast<std::uint64_t>(explorer.east.y) + hash);
    hash ^= mixSurfaceChunkHash(std::bit_cast<std::uint64_t>(explorer.east.z) + hash);
    if (relief != nullptr) {
        hash ^= mixSurfaceChunkHash(relief->baseRevision + hash);
        if (relief->planetaryCells) {
            hash ^= mixSurfaceChunkHash(relief->planetaryCells->planetSeed + hash);
        }
    }
    return mixSurfaceChunkHash(hash);
}

[[nodiscard]] engine::surfaceExplorer::SurfaceChunk decodePackedSurfaceChunk(const glm::vec4& encodedChunk) noexcept {
    const unsigned encodedEdgeFlags = static_cast<unsigned>(std::lround(encodedChunk.w));
    return engine::surfaceExplorer::SurfaceChunk{
        .westMeters = static_cast<int>(std::lround(encodedChunk.x)),
        .northMeters = static_cast<int>(std::lround(encodedChunk.y)),
        .edgeMeters = static_cast<int>(std::lround(encodedChunk.z)),
        .coarseEdges = static_cast<std::uint8_t>(encodedEdgeFlags & 0x0FU),
        .fineEdges = static_cast<std::uint8_t>((encodedEdgeFlags >> 4U) & 0x0FU),
    };
}

} // namespace

bool uploadPlanetSurfaceFrameResources(const PlanetSurfaceUploadInputs& inputs, std::size_t& uploadedGeometryBytesOut,
                                       double* uploadedGpuMillisecondsOut) {
    uploadedGeometryBytesOut = 0U;
    if (uploadedGpuMillisecondsOut != nullptr) {
        *uploadedGpuMillisecondsOut = 0.0;
    }

    PlanetSurfaceGeometryState& geometryState = *inputs.geometryState;
    VolumetricTerrainRenderer& volumetricTerrainRenderer = *inputs.volumetricTerrainRenderer;
    BreaklineMeshletRenderer* const breaklineMeshletRenderer = inputs.breaklineMeshletRenderer;
    HorizonEnvelopeRenderer* const horizonEnvelopeRenderer = inputs.horizonEnvelopeRenderer;
    archetypeFluid::TileFluidRenderer* const tileFluidRenderer = inputs.tileFluidRenderer;
    DynamicSurfaceVoxelRenderer& dynamicVoxelRenderer = *inputs.dynamicVoxelRenderer;
    VolumetricPlumeRenderer& volumetricPlumeRenderer = *inputs.volumetricPlumeRenderer;

    double accumulatedGpuUploadMilliseconds = 0.0;
    const bool enforceProgressiveUploadBudget = inputs.allowProgressiveChunkStreaming;
    const auto computeBandAGpuUploadBudgetMilliseconds = [&]() noexcept {
        if (!enforceProgressiveUploadBudget) {
            return -1.0;
        }
        const double remainingBeforeGuaranteedTail = std::max(
            0.0, maximumProgressiveSurfaceGpuUploadMilliseconds - guaranteedProgressiveBandBGpuUploadMilliseconds -
                     guaranteedProgressiveFluidGpuUploadMilliseconds - accumulatedGpuUploadMilliseconds);
        return std::min(maximumProgressiveBandAGpuUploadMilliseconds, remainingBeforeGuaranteedTail);
    };
    const auto computeBandBGpuUploadBudgetMilliseconds = [&]() noexcept {
        if (!enforceProgressiveUploadBudget) {
            return -1.0;
        }
        const double remainingBeforeFluid =
            std::max(0.0, maximumProgressiveSurfaceGpuUploadMilliseconds -
                              guaranteedProgressiveFluidGpuUploadMilliseconds - accumulatedGpuUploadMilliseconds);
        return std::max(guaranteedProgressiveBandBGpuUploadMilliseconds, remainingBeforeFluid);
    };
    const auto computeFluidGpuUploadBudgetMilliseconds = [&]() noexcept {
        if (!enforceProgressiveUploadBudget) {
            return -1.0;
        }
        const double remainingTotal =
            std::max(0.0, maximumProgressiveSurfaceGpuUploadMilliseconds - accumulatedGpuUploadMilliseconds);
        return std::max(guaranteedProgressiveFluidGpuUploadMilliseconds, remainingTotal);
    };

    // 1. Update Band C first so the single-owner partitioner aligns Band B cleanly to Band C's active inner perimeter.
    if (horizonEnvelopeRenderer != nullptr &&
        !horizonEnvelopeRenderer->prepareAndUploadFrame(
            inputs.commandBuffer, geometryState.visibleChunks, *inputs.explorer, inputs.relief, inputs.radiusMeters,
            *inputs.surfaceUniforms, inputs.workQueue, inputs.allowProgressiveChunkStreaming, inputs.landingGeneration,
            computeBandAGpuUploadBudgetMilliseconds(), &accumulatedGpuUploadMilliseconds)) {
        return false;
    }

    // 2. Run ThreeBandTilePartitioner ONCE per frame on culled leaves with +/-20% band hysteresis.
    const bool horizonRingActive = horizonEnvelopeRenderer != nullptr && horizonEnvelopeRenderer->hasDrawableRing();
    const glm::dvec2 horizonRingCenterMeters =
        horizonRingActive ? horizonEnvelopeRenderer->activeRingCenterMeters() : inputs.explorer->chartMeters;
    const double horizonRingInnerHalfExtentMeters =
        horizonRingActive ? horizonEnvelopeRenderer->activeInnerHalfExtentMeters() : bandCAlignedInnerHalfExtentMeters;
    const std::uint64_t chartIdentityHash = computeThreeBandChartIdentityHash(
        *inputs.explorer, inputs.relief, inputs.radiusMeters, inputs.landingGeneration);
    partitionThreeBandTiles(geometryState.visibleChunks, inputs.explorer->chartMeters, horizonRingCenterMeters,
                            horizonRingInnerHalfExtentMeters, horizonRingActive, chartIdentityHash,
                            geometryState.threeBandPartitionState, geometryState.threeBandPartition);

    // 3. Upload Band A (volumetric 3D bricks) including near-field 360-degree shadow casters; restrict camera draws
    // and coveredStaticChunkKeys strictly to bandAOwnedKeys so shadow-only chunks never Z-fight with Band B.
    geometryState.bandACandidateChunks = geometryState.threeBandPartition.bandAChunks;
    if (inputs.stream != nullptr) {
        collectBandANearFieldShadowChunks(*inputs.stream, *inputs.explorer, geometryState.bandACandidateChunks);
    }
    if (!volumetricTerrainRenderer.prepareAndUploadFrame(
            inputs.commandBuffer, geometryState.bandACandidateChunks, *inputs.explorer, inputs.relief,
            inputs.radiusMeters, *inputs.surfaceUniforms, inputs.workQueue, inputs.allowProgressiveChunkStreaming,
            inputs.landingGeneration, computeBandAGpuUploadBudgetMilliseconds(), &accumulatedGpuUploadMilliseconds,
            &geometryState.threeBandPartition.bandAOwnedKeys, &geometryState.threeBandPartition.bandBOwnedKeys)) {
        if (horizonEnvelopeRenderer != nullptr) {
            horizonEnvelopeRenderer->finishSubmission(false);
        }
        return false;
    }

    // 4. Zero-hole progressive handoff: keep Band B active on newly promoted Band A tiles until Band A commits.
    buildBandBCandidatesWithZeroHoleHandoff(geometryState.threeBandPartition,
                                            volumetricTerrainRenderer.coveredStaticChunkKeys(),
                                            geometryState.bandBEffectiveChunks);
    const CoveredThreeBandStaticChunkSet emptyCoveredSet{};
    if (breaklineMeshletRenderer != nullptr &&
        !breaklineMeshletRenderer->prepareAndUploadFrame(
            inputs.commandBuffer, geometryState.bandBEffectiveChunks,
            volumetricTerrainRenderer.coveredStaticChunkKeys(),
            horizonEnvelopeRenderer != nullptr ? horizonEnvelopeRenderer->coveredStaticChunkKeys() : emptyCoveredSet,
            *inputs.explorer, inputs.relief, inputs.radiusMeters, inputs.workQueue,
            inputs.allowProgressiveChunkStreaming, inputs.landingGeneration, computeBandBGpuUploadBudgetMilliseconds(),
            &accumulatedGpuUploadMilliseconds)) {
        volumetricTerrainRenderer.finishSubmission(false);
        if (horizonEnvelopeRenderer != nullptr) {
            horizonEnvelopeRenderer->finishSubmission(false);
        }
        return false;
    }

    // 5. Upload per-tile FluidChannel (Band A + Band B only; Band C owns the distant >60 km horizon envelope).
    if (tileFluidRenderer != nullptr) {
        geometryState.fluidCandidateChunks.clear();
        geometryState.fluidCandidateChunks.reserve(geometryState.threeBandPartition.bandAChunks.size() +
                                                   geometryState.threeBandPartition.bandBChunks.size());
        for (const glm::vec4& encodedChunk : geometryState.threeBandPartition.bandAChunks) {
            geometryState.fluidCandidateChunks.push_back(decodePackedSurfaceChunk(encodedChunk));
        }
        for (const glm::vec4& encodedChunk : geometryState.threeBandPartition.bandBChunks) {
            geometryState.fluidCandidateChunks.push_back(decodePackedSurfaceChunk(encodedChunk));
        }
        geometryState.bandAOpaqueFluidExcludedBounds.clear();
        const auto& bandACoveredKeys = volumetricTerrainRenderer.coveredStaticChunkKeys();
        geometryState.bandAOpaqueFluidExcludedBounds.reserve(bandACoveredKeys.size());
        for (const SurfaceChunkBoundsKey& boundsKey : bandACoveredKeys) {
            geometryState.bandAOpaqueFluidExcludedBounds.emplace_back(boundsKey.westMeters, boundsKey.northMeters,
                                                                      boundsKey.edgeMeters);
        }
        geometryState.bandBOpaqueMoltenFluidExcludedBounds.clear();
        if (breaklineMeshletRenderer != nullptr) {
            const auto& bandBCoveredKeys = breaklineMeshletRenderer->coveredStaticChunkKeys();
            geometryState.bandBOpaqueMoltenFluidExcludedBounds.reserve(bandBCoveredKeys.size());
            for (const SurfaceChunkBoundsKey& boundsKey : bandBCoveredKeys) {
                geometryState.bandBOpaqueMoltenFluidExcludedBounds.emplace_back(
                    boundsKey.westMeters, boundsKey.northMeters, boundsKey.edgeMeters);
            }
        }
        const auto fluidUploadStarted = std::chrono::steady_clock::now();
        if (!tileFluidRenderer->prepareAndUploadFrame(
                inputs.commandBuffer, geometryState.fluidCandidateChunks, *inputs.explorer, inputs.relief,
                inputs.radiusMeters, inputs.workQueue, inputs.allowProgressiveChunkStreaming, inputs.landingGeneration,
                computeFluidGpuUploadBudgetMilliseconds(), geometryState.bandAOpaqueFluidExcludedBounds,
                geometryState.bandBOpaqueMoltenFluidExcludedBounds, inputs.oceanWaveFieldSnapshot)) {
            volumetricTerrainRenderer.finishSubmission(false);
            if (breaklineMeshletRenderer != nullptr) {
                breaklineMeshletRenderer->finishSubmission(false);
            }
            if (horizonEnvelopeRenderer != nullptr) {
                horizonEnvelopeRenderer->finishSubmission(false);
            }
            tileFluidRenderer->finishSubmission(false);
            return false;
        }
        if (tileFluidRenderer->lastUploadedGeometryBytes() > 0U) {
            accumulatedGpuUploadMilliseconds +=
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - fluidUploadStarted)
                    .count();
        }
    }

    const auto dynamicUploadStarted = std::chrono::steady_clock::now();
    if (!dynamicVoxelRenderer.uploadInstances(inputs.commandBuffer, *inputs.explorer, *inputs.explorerView,
                                              inputs.radiusMeters, inputs.drawOptions->dynamicVoxels) ||
        !volumetricPlumeRenderer.uploadInstances(inputs.commandBuffer, *inputs.explorer, *inputs.explorerView,
                                                 inputs.radiusMeters, inputs.drawOptions->volumetricPlumes)) {
        volumetricTerrainRenderer.finishSubmission(false);
        if (breaklineMeshletRenderer != nullptr) {
            breaklineMeshletRenderer->finishSubmission(false);
        }
        if (horizonEnvelopeRenderer != nullptr) {
            horizonEnvelopeRenderer->finishSubmission(false);
        }
        if (tileFluidRenderer != nullptr) {
            tileFluidRenderer->finishSubmission(false);
        }
        dynamicVoxelRenderer.finishSubmission(false);
        return false;
    }
    if (!inputs.drawOptions->dynamicVoxels.empty() || !inputs.drawOptions->volumetricPlumes.empty()) {
        accumulatedGpuUploadMilliseconds +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - dynamicUploadStarted).count();
    }
    if (uploadedGpuMillisecondsOut != nullptr) {
        *uploadedGpuMillisecondsOut = accumulatedGpuUploadMilliseconds;
    }
    uploadedGeometryBytesOut += volumetricTerrainRenderer.lastUploadedGeometryBytes();
    if (breaklineMeshletRenderer != nullptr) {
        uploadedGeometryBytesOut += breaklineMeshletRenderer->lastUploadedGeometryBytes();
    }
    if (horizonEnvelopeRenderer != nullptr) {
        uploadedGeometryBytesOut += horizonEnvelopeRenderer->lastUploadedGeometryBytes();
    }
    if (tileFluidRenderer != nullptr) {
        uploadedGeometryBytesOut += tileFluidRenderer->lastUploadedGeometryBytes();
    }
    return true;
}

} // namespace derivean::render::world
