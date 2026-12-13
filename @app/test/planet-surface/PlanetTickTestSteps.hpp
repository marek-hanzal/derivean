#pragma once

#include "SurfaceTestGrid.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-surface-input/fn/PlayerClock.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "planet-surface/fn/PublishPlanetSurfaceFrame.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <thread>

namespace derivean::application::test {

inline auto playerTestGrid(double radiusMeters = 6'828'000.0) {
    return buildSurfaceTestGrid(radiusMeters);
}

inline void prepareTickMap(PlanetSurfaceSessionState& session) {
    session.surfaceMap = buildPlanetSessionMap(session.planetState, session.nextSurfaceMapRevision++,
                                               session.worldRunIdentifier, session.snapshotRevision)
                             .value();
}

inline bool surfaceObserverMatchesGrid(const PlanetSurfaceSessionState& session) {
    // Reconstruct the camera from the geocentric and apparent Moon at the occupied landing site.
    const auto& center = session.planetState.astronomy.moon.earthCenteredPositionMeters;
    const auto moon = readPlanetSurfaceSky(session).moon;
    const double observedMeters = std::hypot(center.coordinateX - moon.distanceMeters * moon.directionUnit.coordinateX,
                                             center.coordinateY - moon.distanceMeters * moon.directionUnit.coordinateY,
                                             center.coordinateZ - moon.distanceMeters * moon.directionUnit.coordinateZ);
    const auto radiusMeters = session.planetState.grid->planetRadiusMeters;
    const auto groundMeters = engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(
        session.explorer, radiusMeters, session.terrain.get());
    const double expectedMeters = radiusMeters + groundMeters + session.explorer.altitudeMeters +
                                  engine::surfaceExplorer::eyeHeightMeters;
    // Allow roundoff from subtracting lunar distances in double precision.
    constexpr double toleranceMeters = 1.0e-6;
    if (std::abs(observedMeters - expectedMeters) <= toleranceMeters) {
        return true;
    }
    std::fprintf(stderr, "[planet-ticks] Observer %.12f m, expected %.12f m within %.1e m\n", observedMeters,
                 expectedMeters, toleranceMeters);
    return false;
}

inline bool drainPlanet(PlanetSurfaceSessionState& session) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(30);
    while (session.computing && std::chrono::steady_clock::now() < deadline) {
        if (!session.planetWorker->pendingStepProgressFraction()) {
            return false;
        }
        pollPlanetStep(session);
        if (session.computing) {
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
    }
    return !session.computing && !session.failed && !session.planetWorker->pendingStepProgressFraction();
}

// Service pending pulses at the same source timestamp without introducing any further simulated time or input.
inline bool drainDuePulses(PlanetSurfaceSessionState& session, std::uint64_t nowNanoseconds) {
    while (session.computing) {
        const auto previous = session.liveOriginNanoseconds;
        if (!drainPlanet(session)) {
            return false;
        }
        advanceLivePlanetClock(session, nowNanoseconds);
        if (session.computing && session.liveOriginNanoseconds <= previous) {
            return false;
        }
    }
    return !session.failed;
}

inline bool collectPlayerStep(PlanetSurfaceSessionState& session) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(3);
    while (session.playerWorker->pending() && std::chrono::steady_clock::now() < deadline) {
        pollPlayerMotion(session);
        std::this_thread::yield();
    }
    return !session.playerWorker->pending();
}

inline bool runPlayerStep(PlanetSurfaceSessionState& session) {
    advancePlayerClock(session);
    return collectPlayerStep(session);
}

} // namespace derivean::application::test
