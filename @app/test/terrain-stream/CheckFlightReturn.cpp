#include "terrain-stream/CheckFlightReturn.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "flight-selection/FlightMapControls.hpp"
#include "terrain-stream/CheckFlightLight.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"

namespace derivean::application::test {
void checkFlightReturn() {
    using engine::test::require;
    PlanetControl planet;
    const auto initial = flightMap::departure(planet);
    auto camera = engine::camera::flightState(*initial->flight);
    const auto move = [&](const engine::camera::FlightMotion& motion) {
        camera = engine::camera::moveFlight(camera, initial->snapshot->reference.centerOfMassMeters, motion).value();
        planet.moveFlight(motion).value();
    };
    const auto show = [&] {
        const auto frame = flightMap::submit(planet)->localTerrain;
        require(frame->flight && engine::camera::flightState(*frame->flight) == camera &&
                    frame->snapshot == initial->snapshot && frame->flightTerrain &&
                    frame->flightTerrain->revision == frame->flight->revision &&
                    frame->flightTerrain->native == frame->appearance && frame->error.empty(),
                "a delayed terrain product changed the displayed camera or its sample");
        checkFlightLight(*frame);
        return frame;
    };
    move({.outward = 1, .elapsedSeconds = 0.0625});
    show();
    move({.outward = -1, .elapsedSeconds = 0.0625});
    move({.speedDoublings = -10});
    planet.resizeViewport(548, 708, 1);
    flightMap::until("missing native window on return", [&] {
        const auto frame = show();
        require(frame->flight->viewport == engine::camera::FlightViewport{0, 56, 548, 524} &&
                    frame->flight->speedMetersPerSecond == 1,
                "late coverage restored an old viewport or speed");
        return frame->phase == LocalTerrainPhase::ready && frame->terrain && frame->appearance;
    });
    planet.pick(0.5, 0.5).value();
    const auto returned = show();
    require(returned->reading && returned->selection && returned->selection->voxel == initial->selection->voxel,
            "the returned camera could not inspect the original voxel");
}
} // namespace derivean::application::test
