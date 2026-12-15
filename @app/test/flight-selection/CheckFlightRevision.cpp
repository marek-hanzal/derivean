#include "FlightMapControls.hpp"
#include "FlightSelectionControls.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>

namespace derivean::application::test {
void checkFlightRevision() {
    using engine::test::require;
    for (const bool onMap : {false, true}) {
        PlanetControl planet;
        planet.start({43, 0, 14'415'511'680'000'000, 0, 0.01}).value();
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
        const auto before = flightMap::submit(planet);
        const auto& camera = *before->localTerrain->flight;
        const auto first =
            world::readSurfaceRay(before->status.snapshot->sample->matter, camera.eyeMeters, camera.forward).value();
        require(!first.crossings.empty() && first.crossings.front().entering &&
                    std::abs(first.crossings.front().distanceMeters - 0.5) < 1e-8,
                "The eye must start 0.5 m outside the surface");
        if (onMap) {
            planet.toggleMap().value();
            flightMap::submit(planet);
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
            planet.toggleMap().value();
        }
        flightMap::until("The advancing surface never appeared", [&] {
            return flightMap::submit(planet)->status.snapshot == current;
        });
        require(!planet.localTerrainActive() && !planet.mapActive() && planet.presented()->projection &&
                    planet.read().snapshot == current,
                onMap ? "Tab returned to a buried eye" : "The new physical revision published a buried eye");
    }
}
} // namespace derivean::application::test
