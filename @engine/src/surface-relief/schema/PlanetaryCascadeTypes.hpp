#pragma once

#include "surface-relief/fn/EvaluateUnifiedCrustalPoint.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

// Lightweight sampling hint retained for explorer, bolide, and chunk callers without procedural cascade overrides.
struct RegionalCascadeSamplingOptions {
    double anchorDistanceMeters = 0.0;
    bool forceAuthoritativeStageB = false;
    bool allowNonBlockingVisualFallback = false;
    bool allowStageCVisualDetail = false;
};

} // namespace derivean::engine::regionalCrustCascade

namespace derivean::engine::surfaceExplorer {

enum class PlanetaryCascadeEvaluationMode : std::uint8_t {
    BaseOnly = 0U,
    StageBOnly = 1U,
    StageAOnly = 2U,
    StageBToStageA = 3U,
    StageAToBase = 4U,
    StageCOnly = 5U,
    StageCToStageB = 6U,
};

struct DualStagePlanetaryPointEvaluation {
    UnifiedCrustalPointEvaluation primary{}, secondary{};
    bool hasDistinctSecondary = false;
};

inline constexpr std::uint64_t regionalCascadePresenceHashSeed = 14695981039346656037ULL;

struct PlanetaryCascadeTileFootprint {
    struct Entry {
        std::uint64_t packedTileKey = 0U;
        bool present = false;
    };

    std::vector<Entry> entries;
    bool observedInconsistentPresence = false;

    void finalize(std::vector<std::uint64_t>& touchedKeysOut, std::uint64_t& presenceHashOut,
                  bool& anyMissingOut) const {
        touchedKeysOut.clear();
        presenceHashOut = regionalCascadePresenceHashSeed;
        anyMissingOut = false;
    }

    [[nodiscard]] std::uint64_t computePresenceHash() const noexcept {
        return regionalCascadePresenceHashSeed;
    }
};

} // namespace derivean::engine::surfaceExplorer
