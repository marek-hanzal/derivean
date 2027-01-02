#pragma once

#include "planet-surface/schema/DynamicFlowAnchorIdentity.hpp"
#include "planet-surface/schema/SurfaceChunkCacheIdentity.hpp"
#include "surface-clipmap/constant/SurfaceClipmapSettings.hpp"
#include "surface-clipmap/schema/SurfaceClipmapRingState.hpp"
#include "surface-clipmap/schema/SurfaceClipmapUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

struct SurfaceClipmapTrackingState {
    SurfaceChunkCacheIdentity baseIdentity{};
    bool hasBaseIdentity = false;
    DynamicFlowAnchorIdentity flowAnchorIdentity{};
    bool hasFlowAnchorIdentity = false;
    bool hadActiveFlow = false;
    std::uint64_t lastFlowPatchRevision = 0U;
    bool hadActiveLiveBolides = false;
    std::uint64_t lastLiveBolideLedgerRevision = 0U;
    std::uint64_t lastLiveBolideThermalRevision = 0U;
    bool hadActiveLiveSeismicEdits = false;
    std::uint64_t lastLiveSeismicLedgerRevision = 0U;
    std::uint64_t lastLiveSeismicThermalRevision = 0U;
    double lastBakedAmbientSkinTemperatureKelvin = 0.0;
    glm::dvec3 lastFlowCenterDirectionUnit{0.0};
    double lastFlowHalfExtentMeters = 0.0;
    double lastFlowCellSpacingMeters = 0.0;
    bool hasLastFlowFootprint = false;
    bool staggeredRingResetActive = false;
};

struct SurfaceClipmapUpdateResult {
    SurfaceClipmapUniforms uniforms{};
    std::array<SurfaceClipmapDirtyRectangle, surfaceClipmapRingCount> dirtyRectangles{};
    std::uint32_t dirtyRectangleCount = 0U;
    std::uint32_t dirtyRingMask = 0U;
    std::uint32_t highestDirtyRing = 0U;
    std::size_t updatedTexelCount = 0U;
};

// Plans incremental toroidal ring updates for the 4-ring SurfaceLightingClipmap (Losasso & Hoppe 2004).
// Returns dirtyRingMask for GPU compute terrain baking directly from the shared ColumnContextClipmap.
[[nodiscard]] SurfaceClipmapUpdateResult updateSurfaceClipmapRings(
    std::array<SurfaceClipmapRingState, surfaceClipmapRingCount>& rings, SurfaceClipmapTrackingState& tracking,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief, std::uint32_t dirtyColumnContextRingMask = 0U,
    bool hasAnyHighEmissionCells = false, bool allowStaggeredReanchorReset = false);

} // namespace derivean::render::world
