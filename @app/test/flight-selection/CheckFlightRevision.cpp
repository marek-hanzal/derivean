#include "FlightMapControls.hpp"
#include "FlightSelectionControls.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>
#include <future>
#include <stdexcept>

namespace derivean::application::test {
namespace {
using engine::test::require;

PlanetControl::Frame approach(PlanetControl& planet, std::uint64_t seed) {
    planet.start({seed, 0, 14'415'511'680'000'000, 0, 0.01}).value();
    flightMap::awaitStep(planet, 0);
    flightMap::submit(planet);
    planet.pick(0.5, 0.5).value();
    planet.enterLocalTerrain().value();
    flightMap::submit(planet);
    planet.toggleMap().value();
    planet.setView({.longitudeRadians = 2.498091544796509, .latitudeRadians = 0.6435011087932844}).value();
    flightMap::submit(planet);
    planet.pick(0.5, 0.5).value();
    flightMap::submit(planet);
    require(planet.publish(flightMap::prepareArrival(planet)).has_value(), "Missing initial flight");
    planet.moveFlight({.outward = -1, .elapsedSeconds = 1}).value();
    flightMap::until("Initial eye did not settle", [&] {
        planet.pumpLocalTerrain();
        return planet.localTerrain()->phase == LocalTerrainPhase::ready;
    });
    const auto before = flightMap::submit(planet);
    const auto& camera = *before->localTerrain->flight;
    const auto first =
        world::readSurfaceRay(before->status.snapshot->sample->matter, camera.eyeMeters, camera.forward).value();
    require(!first.crossings.empty() && first.crossings.front().entering &&
                std::abs(first.crossings.front().distanceMeters - 0.5) < 1e-8,
            "The eye must start 0.5 m outside the surface");
    return before;
}

void checkRetreatingSurface() {
    std::future<void> ready;
    bool firstBuild = true;
    PlanetControl planet(render::prepareFlightTerrain, [&](const auto& source, const auto* previous,
                                                           std::stop_token stop) {
        if (source.revision.time.step == 5 && firstBuild) {
            firstBuild = false;
            require(ready.wait_for(std::chrono::seconds(10)) == std::future_status::ready, "Retreat release timed out");
            throw std::runtime_error("Retreat coverage failed");
        }
        return engine::terrainDetail::buildCoverage(source, previous, stop);
    });
    std::promise<void> release;
    ready = release.get_future();
    const auto before = approach(planet, 42);
    const auto& camera = *before->localTerrain->flight;
    planet.advance(5).value();
    flightMap::awaitStep(planet, 5);
    const auto current = planet.read().snapshot;
    const auto first = world::readSurfaceRay(current->sample->matter, camera.eyeMeters, camera.forward).value();
    require(!first.crossings.empty() && first.crossings.front().entering && first.crossings.front().distanceMeters > 1,
            "The surface must recede by over 0.5 m");
    // Fly 0.75 m toward the new surface, 0.25 m through the old one.
    planet.moveFlight({.outward = -1, .elapsedSeconds = 0.75}).value();
    const auto held = flightMap::submit(planet);
    const auto& waiting = *held->localTerrain;
    require(planet.flightActive() && before->localTerrain->requestedRevision == 1 &&
                before->localTerrain->phase == LocalTerrainPhase::ready && waiting.requestedRevision == 6 &&
                waiting.phase == LocalTerrainPhase::pending && held->status.snapshot == current &&
                !waiting.flightTerrain && !waiting.terrain && planet.prepare().value() == held,
            "Old coverage was reported ready or displayed around the new eye");
    release.set_value();
    flightMap::until("The stale image hid the coverage failure", [&] {
        return flightMap::submit(planet)->localTerrain->phase == LocalTerrainPhase::failed;
    });
    const auto failed = planet.localTerrain();
    require(failed->requestedRevision == 6 && failed->error == "Retreat coverage failed" && !failed->flightTerrain &&
                failed->flight == waiting.flight && !planet.needsRedraw(),
            "Coverage failure changed the approved eye or lost its current error");
    planet.resizeViewport(1600, 900, 1);
    flightMap::until("The receded surface never appeared", [&] {
        const auto frame = flightMap::submit(planet);
        return frame->status.snapshot == current && frame->localTerrain->phase == LocalTerrainPhase::ready;
    });
    const auto displacement =
        world::subtractVectors(planet.presented()->localTerrain->flight->eyeMeters, camera.eyeMeters);
    require(std::abs(world::computeVectorLength(displacement) - 0.75) < 1e-8,
            "Waiting for the new surface lost the flight motion");
}
} // namespace

void checkFlightRevision() {
    checkRetreatingSurface();
    for (const bool onMap : {false, true}) {
        PlanetControl planet;
        const auto before = approach(planet, 43);
        const auto& camera = *before->localTerrain->flight;
        if (onMap) {
            // Queue an ascent without submitting it. The next revision clears this higher eye.
            planet.moveFlight({.outward = 1, .elapsedSeconds = 2}).value();
        }
        planet.advance(5).value();
        flightMap::awaitStep(planet, 5);
        const auto current = planet.read().snapshot;
        const auto reverse =
            world::readSurfaceRay(current->sample->matter, camera.eyeMeters, world::scaleVector(camera.forward, -1))
                .value();
        require(!reverse.crossings.empty() && !reverse.crossings.front().entering,
                "The advancing surface must enclose the stationary eye after 50 s");
        if (onMap) {
            planet.pumpLocalTerrain();
            require(planet.flightActive(), "The higher eye must remain clear");
            planet.toggleMap().value();
            require(flightMap::submit(planet)->mapObserver->originMeters == camera.eyeMeters,
                    "Tab must restore the submitted eye, not the queued ascent");
            planet.toggleMap().value();
        }
        flightMap::until("The advancing surface never appeared", [&] {
            return flightMap::submit(planet)->status.snapshot == current;
        });
        require(!planet.localTerrainActive() && !planet.mapActive() && planet.presented()->projection &&
                    planet.read().snapshot == current && !planet.flightError().empty(),
                onMap ? "Tab returned to a buried eye" : "The new physical revision published a buried eye");
    }
}
} // namespace derivean::application::test
