#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"

#include "time/fn/SimulationClockOperations.hpp"

#include <cmath>

namespace derivean::application {

std::optional<simulation::postImpact::PostImpactPlanetCooling> sampleSurfaceCooling(
    SurfaceCoolingSession& session, SurfaceCoolingRequest request, std::stop_token stop,
    simulation::ParallelExecutor executor) {
    using namespace simulation::postImpact;
    // Keep the split clock with the request and result. Only the thermal solver uses a scalar age.
    const double ageSeconds = simulation::time::toTotalSeconds(request.clock);
    if (!std::isfinite(ageSeconds) || ageSeconds < 0.0 || stop.stop_requested()) {
        return std::nullopt;
    }
    if (ageSeconds < session.latestRequestedSeconds || !session.planet ||
        session.planet->origin.impactSeed != request.impactSeed ||
        session.planet->meltCoolingPlan != request.meltCoolingPlan) {
        session = {};
        session.planet = buildPostImpactPlanetSession(true, request.impactSeed);
        if (!session.planet) {
            return std::nullopt;
        }
        session.planet->meltCoolingPlan = request.meltCoolingPlan;
    }
    if (ageSeconds == session.latestRequestedSeconds && session.readings) {
        return session.readings;
    }
    session.latestRequestedSeconds = ageSeconds;
    session.readings = samplePostImpactPlanetCooling(*session.planet, ageSeconds, executor, stop);
    return session.readings;
}

std::optional<simulation::postImpact::PostImpactPlanetCooling> evaluateSurfaceCooling(SurfaceCoolingRequest request) {
    SurfaceCoolingSession session;
    return sampleSurfaceCooling(session, request);
}

} // namespace derivean::application
