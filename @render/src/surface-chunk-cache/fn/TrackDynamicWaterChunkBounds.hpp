#pragma once

#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheMaps.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::render::world {

void refreshDynamicChunkBaseWaterBounds(CachedDynamicChunkBase& baseInOut, std::uint32_t gridSideCells) noexcept;

void collectStaleDynamicChunkBakeIndices(
    std::span<const SurfaceChunkCacheKey> activeKeys, std::span<const CachedDynamicChunkBase* const> activeBases,
    SurfaceChunkGeometryMap& dynamicBakedEntries, const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
    std::uint64_t frameCounter, bool hasDynamicBaked, std::uint64_t lastDynamicPatchRevision,
    std::vector<std::size_t>& missingIndicesOut, std::vector<bool>& missingActiveFluidFlagsOut);

} // namespace derivean::render::world
