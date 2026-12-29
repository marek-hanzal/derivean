#pragma once

#include "surface-chunk-stream/schema/SurfaceChunk.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceFlowFluidKind.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::archetypeFluid {

// Per-tile revision key decoupled from coarseEdgesMask: all 17x17 tile vertices depend strictly on chart bounds and
// authoritative planetary/overlay revisions, while 2:1 seam stitching is selected zero-cost from static index variants.
struct ArchetypeFluidTileKey {
    std::int32_t westMeters = 0;
    std::int32_t northMeters = 0;
    std::int32_t edgeMeters = 0;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t liveOverlayRevision = 0U;

    [[nodiscard]] bool operator==(const ArchetypeFluidTileKey&) const noexcept = default;
};

struct ArchetypeFluidTileKeyHash {
    [[nodiscard]] std::size_t operator()(const ArchetypeFluidTileKey& key) const noexcept {
        std::uint64_t hash = 0x9E3779B97F4A7C15ULL;
        const auto mixWord = [&](std::uint64_t value) noexcept {
            hash ^= value + 0x9E3779B97F4A7C15ULL + (hash << 6U) + (hash >> 2U);
        };
        mixWord(static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.westMeters)));
        mixWord(static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.northMeters)));
        mixWord(static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.edgeMeters)));
        mixWord(key.sourceMatterRevision);
        mixWord(key.liveOverlayRevision);
        return static_cast<std::size_t>(hash);
    }
};

// Lightweight spatial bounds key for O(1) neighbor lookups during zero-hole coverage resolution and seam stitching.
struct ArchetypeFluidBoundsKey {
    std::int32_t westMeters = 0;
    std::int32_t northMeters = 0;
    std::int32_t edgeMeters = 0;

    [[nodiscard]] bool operator==(const ArchetypeFluidBoundsKey&) const noexcept = default;
};

struct ArchetypeFluidBoundsKeyHash {
    [[nodiscard]] std::size_t operator()(const ArchetypeFluidBoundsKey& key) const noexcept {
        std::uint64_t hash = 0x9E3779B97F4A7C15ULL;
        const auto mixWord = [&](std::uint64_t value) noexcept {
            hash ^= value + 0x9E3779B97F4A7C15ULL + (hash << 6U) + (hash >> 2U);
        };
        mixWord(static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.westMeters)));
        mixWord(static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.northMeters)));
        mixWord(static_cast<std::uint64_t>(static_cast<std::uint32_t>(key.edgeMeters)));
        return static_cast<std::size_t>(hash);
    }
};

// Chart basis and planetary run identity used to invalidate cached tile meshes cleanly across reanchors or planets.
struct ArchetypeFluidFrameIdentity {
    bool initialized = false;
    glm::dvec3 eastAxis{1.0, 0.0, 0.0};
    glm::dvec3 upAxis{0.0, 1.0, 0.0};
    glm::dvec3 southAxis{0.0, 0.0, 1.0};
    double planetRadiusMeters = 0.0;
    std::uint64_t landingGeneration = 0U;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t liveOverlayRevision = 0U;

    [[nodiscard]] bool operator==(const ArchetypeFluidFrameIdentity&) const noexcept = default;
};

[[nodiscard]] inline std::uint64_t computeLiveOverlayRevision(
    const engine::surfaceExplorer::SurfaceRelief& relief) noexcept {
    // Key off baseRevision + active crust-mutating overlays; exclude ticking Water SWE patchRevision so live GPU
    // JONSWAP waves animate continuously without invalidating the entire cached ocean tile pyramid every tick.
    std::uint64_t revisionHash = relief.baseRevision;
    const auto mixWord = [&](std::uint64_t value) noexcept {
        revisionHash ^= value + 0x9E3779B97F4A7C15ULL + (revisionHash << 6U) + (revisionHash >> 2U);
    };
    if (relief.localFlow && !relief.localFlow->ambientOnly &&
        relief.localFlow->fluidKind != engine::surfaceExplorer::SurfaceFlowFluidKind::Water) {
        mixWord(relief.localFlow->patchRevision);
    }
    if (relief.liveBolideCraters) {
        mixWord(relief.liveBolideCraters->ledgerRevision);
        mixWord(relief.liveBolideCraters->thermalBucketRevision);
    }
    if (relief.liveSeismicEdits) {
        mixWord(relief.liveSeismicEdits->ledgerRevision);
        mixWord(relief.liveSeismicEdits->thermalBucketRevision);
    }
    return revisionHash;
}

[[nodiscard]] inline ArchetypeFluidFrameIdentity makeArchetypeFluidFrameIdentity(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, std::uint64_t landingGeneration) noexcept {
    return ArchetypeFluidFrameIdentity{
        .initialized = true,
        .eastAxis = explorer.east,
        .upAxis = explorer.up,
        .southAxis = explorer.south,
        .planetRadiusMeters = planetRadiusMeters,
        .landingGeneration = landingGeneration,
        .sourceRunIdentity = relief.sourceRunIdentity,
        .sourceMatterRevision = relief.sourceMatterRevision,
        .liveOverlayRevision = computeLiveOverlayRevision(relief),
    };
}

[[nodiscard]] inline ArchetypeFluidTileKey makeArchetypeFluidTileKey(const engine::surfaceExplorer::SurfaceChunk& chunk,
                                                                     std::uint64_t sourceMatterRevision,
                                                                     std::uint64_t liveOverlayRevision) noexcept {
    return ArchetypeFluidTileKey{
        .westMeters = static_cast<std::int32_t>(chunk.westMeters),
        .northMeters = static_cast<std::int32_t>(chunk.northMeters),
        .edgeMeters = static_cast<std::int32_t>(chunk.edgeMeters),
        .sourceMatterRevision = sourceMatterRevision,
        .liveOverlayRevision = liveOverlayRevision,
    };
}

} // namespace derivean::render::archetypeFluid
