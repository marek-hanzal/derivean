#pragma once

#include "TestParallelExecutor.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"

#include <optional>

namespace derivean::simulation::test {

// Shared immutable checkpoint at 649 Julian years (strictly before the 650 yr melt release
// and 722.9 yr first lid fracture) for the default seeded pressure-dependent planet.
[[nodiscard]] inline const std::optional<postImpact::PostImpactPlanetSession>& sharedDefaultSeedSessionAt649Years() {
    static const std::optional<postImpact::PostImpactPlanetSession> cachedSession = [] {
        constexpr double julianYearSeconds = 365.25 * 86400.0;
        auto session = postImpact::buildPostImpactPlanetSession(true, postImpact::referenceImpactThermalSeed,
                                                                postImpact::PostImpactPhaseLaw::PressureDependent);
        if (!session) {
            return std::optional<postImpact::PostImpactPlanetSession>{};
        }
        if (!postImpact::samplePostImpactPlanetCooling(*session, 649.0 * julianYearSeconds,
                                                       makeTestParallelExecutor())) {
            return std::optional<postImpact::PostImpactPlanetSession>{};
        }
        return session;
    }();
    return cachedSession;
}

// Shared immutable checkpoint at 700 Julian years (strictly before the 722.9 yr first lid fracture).
[[nodiscard]] inline const std::optional<postImpact::PostImpactPlanetSession>& sharedDefaultSeedSessionAt700Years() {
    static const std::optional<postImpact::PostImpactPlanetSession> cachedSession = [] {
        constexpr double julianYearSeconds = 365.25 * 86400.0;
        const auto& base = sharedDefaultSeedSessionAt649Years();
        if (!base) {
            return std::optional<postImpact::PostImpactPlanetSession>{};
        }
        auto session = *base;
        if (!postImpact::samplePostImpactPlanetCooling(session, 700.0 * julianYearSeconds,
                                                       makeTestParallelExecutor())) {
            return std::optional<postImpact::PostImpactPlanetSession>{};
        }
        return std::optional<postImpact::PostImpactPlanetSession>{std::move(session)};
    }();
    return cachedSession;
}

// Shared immutable checkpoint at 1,000 Julian years along with its measured cooling readout.
struct SharedPostImpactCheckpoint {
    postImpact::PostImpactPlanetSession session;
    postImpact::PostImpactPlanetCooling cooling;
};

[[nodiscard]] inline const std::optional<SharedPostImpactCheckpoint>& sharedDefaultSeedCheckpointAt1000Years() {
    static const std::optional<SharedPostImpactCheckpoint> cachedCheckpoint = [] {
        constexpr double julianYearSeconds = 365.25 * 86400.0;
        const auto& base = sharedDefaultSeedSessionAt700Years();
        if (!base) {
            return std::optional<SharedPostImpactCheckpoint>{};
        }
        auto session = *base;
        auto cooling =
            postImpact::samplePostImpactPlanetCooling(session, 1000.0 * julianYearSeconds, makeTestParallelExecutor());
        if (!cooling) {
            return std::optional<SharedPostImpactCheckpoint>{};
        }
        return std::optional<SharedPostImpactCheckpoint>{
            SharedPostImpactCheckpoint{std::move(session), std::move(*cooling)}};
    }();
    return cachedCheckpoint;
}

} // namespace derivean::simulation::test
