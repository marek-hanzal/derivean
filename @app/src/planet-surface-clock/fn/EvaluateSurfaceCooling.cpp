#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"

#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::application {

std::optional<simulation::postImpact::PostImpactPlanetCooling> sampleSurfaceCooling(
    SurfaceCoolingSession& session, SurfaceCoolingRequest request, std::stop_token stop,
    simulation::ParallelExecutor executor) {
    using namespace simulation::postImpact;
    using namespace simulation::time;
    if (!isFiniteSimulationClock(request.clock) || compareSimulationClocks(request.clock, {}) < 0 ||
        stop.stop_requested()) {
        return std::nullopt;
    }
    if (request.meltCoolingPlan && (!isFiniteSimulationClock(request.meltCoolingPlan->startClock) ||
                                    compareSimulationClocks(request.meltCoolingPlan->startClock, {}) < 0)) {
        return std::nullopt;
    }
    // Keep the authoritative split clock for non-negativity, melt-event deadlines, and backward-seek detection.
    // Only the coarse geological thermal solver receives a scalar age projection.
    const double geologicalAgeSeconds = std::max(0.0, toApproximateTotalSeconds(request.clock));
    if (!std::isfinite(geologicalAgeSeconds)) {
        return std::nullopt;
    }
    const bool movedBackward =
        session.latestRequestedClock && compareSimulationClocks(request.clock, *session.latestRequestedClock) < 0;
    const bool worldRunChanged =
        session.worldRunIdentifier && *session.worldRunIdentifier != request.worldRunIdentifier;
    if (movedBackward || worldRunChanged || !session.planet ||
        session.planet->origin.impactSeed != request.impactSeed ||
        session.planet->meltCoolingPlan != request.meltCoolingPlan) {
        session = {};
        session.planet = buildPostImpactPlanetSession(true, request.impactSeed);
        if (!session.planet) {
            return std::nullopt;
        }
        session.planet->meltCoolingPlan = request.meltCoolingPlan;
    }
    const bool reusableSample =
        session.latestRequestedClock && session.readings &&
        (request.meltCoolingPlan ? areSimulationClocksEqual(request.clock, *session.latestRequestedClock)
                                 : geologicalAgeSeconds == session.latestSampledGeologicalAgeSeconds);
    if (reusableSample) {
        session.latestRequestedClock = request.clock;
        session.worldRunIdentifier = request.worldRunIdentifier;
        return session.readings;
    }
    session.latestRequestedClock = request.clock;
    session.worldRunIdentifier = request.worldRunIdentifier;
    session.latestSampledGeologicalAgeSeconds = geologicalAgeSeconds;
    session.readings = samplePostImpactPlanetCooling(*session.planet, request.clock, executor, stop);
    return session.readings;
}

std::optional<simulation::postImpact::PostImpactPlanetCooling> evaluateSurfaceCooling(SurfaceCoolingRequest request) {
    SurfaceCoolingSession session;
    return sampleSurfaceCooling(session, request);
}

} // namespace derivean::application
