#include "regional-surface-geometry/fn/UpdateStaticSurfaceChunkCache.hpp"

#include "regional-surface-geometry/fn/AppendRegionalSurfaceBatches.hpp"
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"

#include <bit>
#include <cmath>
#include <cstdint>

namespace derivean::render::world {
namespace {

constexpr std::size_t maximumCachedStaticChunks = 8192U;

[[nodiscard]] std::uint64_t encodeStaticChunkKey(glm::vec4 chunk) noexcept {
    // Mix exact IEEE-754 binary32 bits of (west, north, edge, flags) with SplitMix64 avalanche.
    const std::uint64_t lower = static_cast<std::uint64_t>(std::bit_cast<std::uint32_t>(chunk.x)) |
                                (static_cast<std::uint64_t>(std::bit_cast<std::uint32_t>(chunk.y)) << 32U);
    const std::uint64_t upper = static_cast<std::uint64_t>(std::bit_cast<std::uint32_t>(chunk.z)) |
                                (static_cast<std::uint64_t>(std::bit_cast<std::uint32_t>(chunk.w)) << 32U);
    std::uint64_t mixed = lower ^ (upper * 0x9e3779b97f4a7c15ULL + 0xbf58476d1ce4e5b9ULL);
    mixed = (mixed ^ (mixed >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94d049bb133111ebULL;
    return mixed ^ (mixed >> 31U);
}

void appendWordSlice(std::vector<glm::vec4>& destination, const std::vector<glm::vec4>& source, std::uint32_t offset,
                     std::uint32_t count) {
    if (count == 0U) {
        return;
    }
    const auto begin = source.begin() + static_cast<std::ptrdiff_t>(offset);
    destination.insert(destination.end(), begin, begin + static_cast<std::ptrdiff_t>(count));
}

} // namespace

void clearStaticSurfaceChunkCache(StaticSurfaceChunkCache& cache) noexcept {
    clearRegionalSurfaceBatch(cache.arena);
    cache.slices.clear();
    cache.sliceIndexByKey.clear();
    cache.cachedBaseRevision = 0U;
    cache.cachedHasRelief = false;
}

void assembleCachedStaticSurfaceChunks(StaticSurfaceChunkCache& cache, RegionalSurfaceGeometry& destination,
                                       RegionalSurfaceGeometry& missingBatchScratch,
                                       std::span<const glm::vec4> requestedChunks,
                                       const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                       const engine::surfaceExplorer::SurfaceRelief* relief, core::WorkQueue* workQueue,
                                       std::vector<RegionalSurfaceGeometry>& scratchBatches) {
    const std::uint64_t baseRevision = relief != nullptr ? relief->baseRevision : 0U;
    const bool hasRelief = relief != nullptr;
    const bool contextMatches = cache.cachedHasRelief == hasRelief && cache.cachedBaseRevision == baseRevision &&
                                cache.cachedExplorerUp == explorer.up && cache.cachedExplorerEast == explorer.east &&
                                cache.cachedRadiusMeters == radiusMeters;
    if (!contextMatches || cache.slices.size() > maximumCachedStaticChunks) {
        clearStaticSurfaceChunkCache(cache);
        cache.cachedHasRelief = hasRelief;
        cache.cachedBaseRevision = baseRevision;
        cache.cachedExplorerUp = explorer.up;
        cache.cachedExplorerEast = explorer.east;
        cache.cachedRadiusMeters = radiusMeters;
    }

    auto& missingChunks = cache.missingChunksScratch;
    missingChunks.clear();
    for (const glm::vec4 chunk : requestedChunks) {
        const std::uint64_t key = encodeStaticChunkKey(chunk);
        const auto iterator = cache.sliceIndexByKey.find(key);
        if (iterator == cache.sliceIndexByKey.end() || cache.slices[iterator->second].chunk != chunk) {
            missingChunks.push_back(chunk);
        }
    }

    if (!missingChunks.empty()) {
        if (cache.slices.size() + missingChunks.size() > maximumCachedStaticChunks) {
            clearStaticSurfaceChunkCache(cache);
            cache.cachedHasRelief = hasRelief;
            cache.cachedBaseRevision = baseRevision;
            cache.cachedExplorerUp = explorer.up;
            cache.cachedExplorerEast = explorer.east;
            cache.cachedRadiusMeters = radiusMeters;
            missingChunks.assign(requestedChunks.begin(), requestedChunks.end());
        }
        auto& missingSlices = cache.missingSlicesScratch;
        populateRegionalSurfaceGeometry(missingBatchScratch, missingChunks, explorer, radiusMeters, relief, workQueue,
                                        &scratchBatches, &missingSlices);
        for (auto slice : missingSlices) {
            offsetChunkSlice(slice, cache.arena);
            const auto sliceIndex = static_cast<std::uint32_t>(cache.slices.size());
            cache.slices.push_back(slice);
            cache.sliceIndexByKey[encodeStaticChunkKey(slice.chunk)] = sliceIndex;
        }
        appendRegionalSurfaceBatch(cache.arena, missingBatchScratch);
    }

    auto& resolvedIndices = cache.resolvedSliceIndicesScratch;
    resolvedIndices.clear();
    resolvedIndices.reserve(requestedChunks.size());

    std::size_t totalUniformWords = 0U;
    std::size_t totalTransitionWords = 0U;
    std::size_t totalMixedWords = 0U;
    std::size_t totalGapWords = 0U;
    std::size_t totalNearWallWords = 0U;
    std::size_t totalFarWallWords = 0U;
    for (const glm::vec4 chunk : requestedChunks) {
        const auto iterator = cache.sliceIndexByKey.find(encodeStaticChunkKey(chunk));
        if (iterator == cache.sliceIndexByKey.end() || cache.slices[iterator->second].chunk != chunk) {
            continue;
        }
        resolvedIndices.push_back(iterator->second);
        const auto& slice = cache.slices[iterator->second];
        totalUniformWords += slice.uniformRoofWordCount;
        totalTransitionWords += slice.transitionRoofWordCount;
        totalMixedWords += slice.mixedRoofWordCount;
        totalGapWords += slice.gapWordCount;
        totalNearWallWords += slice.nearWallWordCount;
        totalFarWallWords += slice.farWallWordCount;
    }

    clearRegionalSurfaceBatch(destination);
    destination.drawWords.reserve(totalUniformWords + totalTransitionWords + totalMixedWords + totalGapWords +
                                  totalNearWallWords + totalFarWallWords);
    destination.transitionRoofScratch.reserve(totalTransitionWords);
    destination.mixedRoofScratch.reserve(totalMixedWords);
    destination.gapScratch.reserve(totalGapWords);
    destination.wallScratch.reserve(totalNearWallWords);
    destination.farWallScratch.reserve(totalFarWallWords);

    for (const std::uint32_t sliceIndex : resolvedIndices) {
        const auto& slice = cache.slices[sliceIndex];
        appendWordSlice(destination.drawWords, cache.arena.drawWords, slice.uniformRoofOffset,
                        slice.uniformRoofWordCount);
        appendWordSlice(destination.transitionRoofScratch, cache.arena.transitionRoofScratch,
                        slice.transitionRoofOffset, slice.transitionRoofWordCount);
        appendWordSlice(destination.mixedRoofScratch, cache.arena.mixedRoofScratch, slice.mixedRoofOffset,
                        slice.mixedRoofWordCount);
        appendWordSlice(destination.gapScratch, cache.arena.gapScratch, slice.gapOffset, slice.gapWordCount);
        appendWordSlice(destination.wallScratch, cache.arena.wallScratch, slice.nearWallOffset,
                        slice.nearWallWordCount);
        appendWordSlice(destination.farWallScratch, cache.arena.farWallScratch, slice.farWallOffset,
                        slice.farWallWordCount);
        destination.chunkCount += slice.uniformChunkCount;
        destination.transitionChunkCount += slice.transitionChunkCount;
        destination.mixedChunkCount += slice.mixedChunkCount;
    }
}

} // namespace derivean::render::world
