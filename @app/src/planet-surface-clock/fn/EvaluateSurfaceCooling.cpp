#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"

#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::application {

std::optional<simulation::secularThermal::SecularThermalPlanetState> prepareSurfaceCooling(
    const SurfaceCoolingSession& source, SurfaceCoolingSession& destination, SurfaceCoolingRequest request,
    std::stop_token stop) {
    using namespace simulation::secularThermal;
    using namespace simulation::time;
    if (!isFiniteSimulationClock(request.clock) || compareSimulationClocks(request.clock, {}) < 0 ||
        stop.stop_requested()) {
        return std::nullopt;
    }
    // Keep the authoritative split clock for non-negativity and backward-seek detection.
    // Only the coarse geological thermal solver receives a scalar age projection.
    const double geologicalAgeSeconds = std::max(0.0, toApproximateTotalSeconds(request.clock));
    if (!std::isfinite(geologicalAgeSeconds)) {
        return std::nullopt;
    }
    // A failed solve, cancellation or backward rebuild must leave both the
    // canonical state and its last observation intact.
    auto session = source;
    const bool movedBackward =
        session.latestRequestedClock && compareSimulationClocks(request.clock, *session.latestRequestedClock) < 0;
    const bool worldRunChanged =
        session.worldRunIdentifier && *session.worldRunIdentifier != request.worldRunIdentifier;
    const bool needsReinitialize = movedBackward || worldRunChanged || !session.canonicalState ||
                                   session.canonicalState->configuration.impactSeed != request.impactSeed ||
                                   session.canonicalState->configuration.subdivisionLevel != request.subdivisionLevel ||
                                   geologicalAgeSeconds < session.canonicalState->elapsedSeconds;
    if (needsReinitialize) {
        session = {};
        SecularThermalConfiguration configuration{};
        configuration.impactSeed = request.impactSeed;
        configuration.subdivisionLevel = request.subdivisionLevel;
        SecularThermalPlanetState initialized = initializeSecularThermalPlanet(configuration);
        if (!initialized.lastAdvanceSucceeded) {
            return std::nullopt;
        }
        session.canonicalState = std::move(initialized);
        session.worldRunIdentifier = request.worldRunIdentifier;
    }

    const bool reusableSample = session.latestRequestedClock && session.sampledState &&
                                geologicalAgeSeconds == session.latestSampledGeologicalAgeSeconds;
    if (reusableSample) {
        session.latestRequestedClock = request.clock;
        session.worldRunIdentifier = request.worldRunIdentifier;
        auto result = session.sampledState;
        destination = std::move(session);
        return result;
    }

    SecularThermalPlanetState sampledState{};
    // Batches continue on a private copy. Cancellation drops the entire
    // request. Neither continuation nor sampling submits a tick.
    constexpr std::size_t stepsPerBatch = 32;
    SimulationProgress progress;
    do {
        progress = wakeSecularThermalPlanet(*session.canonicalState, {request.clock, stepsPerBatch}, stop);
    } while (progress == SimulationProgress::Pending);
    if (progress != SimulationProgress::CaughtUp ||
        !sampleSecularThermalPlanetAtTarget(*session.canonicalState, geologicalAgeSeconds, sampledState, stop)) {
        return std::nullopt;
    }

    session.latestRequestedClock = request.clock;
    session.worldRunIdentifier = request.worldRunIdentifier;
    session.latestSampledGeologicalAgeSeconds = geologicalAgeSeconds;
    session.sampledState = sampledState;
    destination = std::move(session);
    return sampledState;
}

} // namespace derivean::application
