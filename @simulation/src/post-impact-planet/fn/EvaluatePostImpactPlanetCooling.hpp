#pragma once

#include "parallel-execution/schema/ParallelExecutor.hpp"
#include "post-impact-planet-initial-state/constant/PostImpactThermalSeed.hpp"
#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "post-impact-planet/schema/PostImpactPlanetSession.hpp"
#include "post-impact-pressure-phase/schema/PostImpactPhaseLaw.hpp"
#include "time/type/SimulationClock.hpp"

#include <optional>
#include <stop_token>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactPlanetSession> buildPostImpactPlanetSession(
    bool includeSunlight = true, std::optional<std::uint64_t> impactSeed = referenceImpactThermalSeed,
    PostImpactPhaseLaw phaseLaw = PostImpactPhaseLaw::PressureDependent);

[[nodiscard]] std::optional<PostImpactPlanetCooling> samplePostImpactPlanetCooling(
    PostImpactPlanetSession& session, const time::SimulationClock& elapsedClock, ParallelExecutor executor = {},
    std::stop_token stop = {});

[[nodiscard]] std::optional<PostImpactPlanetCooling> samplePostImpactPlanetCooling(PostImpactPlanetSession& session,
                                                                                   double elapsedSeconds,
                                                                                   ParallelExecutor executor = {},
                                                                                   std::stop_token stop = {});

[[nodiscard]] std::optional<PostImpactPlanetCooling> evaluatePostImpactPlanetCooling(
    double elapsedSeconds, bool includeSunlight = true,
    std::optional<std::uint64_t> impactSeed = referenceImpactThermalSeed, ParallelExecutor executor = {},
    std::stop_token stop = {});

} // namespace derivean::simulation::postImpact
