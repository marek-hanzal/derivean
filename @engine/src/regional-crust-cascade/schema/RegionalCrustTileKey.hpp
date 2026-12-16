#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::engine::regionalCrustCascade {

enum class RegionalCrustTileStage : std::uint8_t {
    StageAMacro = 0U,
    StageBMicro = 1U,
    StageCOutcrop = 2U,
};

// Deterministic world-fixed cube-sphere tile key (zero camera-route dependence).
struct RegionalCrustTileKey {
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t sourceCrustalSurfaceRevision = 0U;
    std::uint8_t faceIndex = 0U;
    RegionalCrustTileStage stage = RegionalCrustTileStage::StageAMacro;
    std::uint32_t tileX = 0U;
    std::uint32_t tileY = 0U;

    bool operator==(const RegionalCrustTileKey&) const = default;
};

struct RegionalCrustTileKeyHash {
    [[nodiscard]] std::size_t operator()(const RegionalCrustTileKey& key) const noexcept {
        const auto mixBits = [](std::uint64_t value) noexcept {
            value += 0x9E3779B97F4A7C15ULL;
            value = (value ^ (value >> 30U)) * 0xBF58476D1CE4E5B9ULL;
            value = (value ^ (value >> 27U)) * 0x94D049BB133111EBULL;
            return value ^ (value >> 31U);
        };
        std::uint64_t hash = mixBits(key.sourceRunIdentity);
        hash ^= mixBits(key.sourceMatterRevision + hash);
        hash ^= mixBits(key.sourceCrustalSurfaceRevision + hash);
        const std::uint64_t packedGrid =
            (static_cast<std::uint64_t>(key.stage) << 56U) | (static_cast<std::uint64_t>(key.faceIndex) << 48U) |
            (static_cast<std::uint64_t>(key.tileX) << 24U) | static_cast<std::uint64_t>(key.tileY);
        return static_cast<std::size_t>(mixBits(packedGrid ^ hash));
    }
};

struct RegionalCascadeSamplingOptions {
    // Radial distance from the current local chart anchor in meters (used strictly for visual far-horizon LOD).
    double anchorDistanceMeters = 0.0;
    // Authoritative physics queries (Explorer, Jolt, FluidBed, POIs, near chunks) always evaluate finest Stage C truth.
    bool forceAuthoritativeStageB = true;
    // Set strictly for visual chunk/clipmap sampling during supersonic flight (>150 m/s) while the background
    // pre-warmer resolves forward tiles, avoiding main-thread frame stalls on uncached peripheral corner tiles.
    bool allowNonBlockingVisualFallback = false;
    // Enables Stage C outcrop evaluation inside [0, 480] m for visual sampling (false above 1,500 m altitude).
    bool allowStageCVisualDetail = true;
};

} // namespace derivean::engine::regionalCrustCascade
