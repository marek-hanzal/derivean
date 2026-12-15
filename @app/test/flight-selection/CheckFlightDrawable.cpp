#include "FlightMapControls.hpp"
#include "FlightSelectionControls.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-ray/fn/ReadSurfaceTraceRay.hpp"
#include "voxel-render/constant/FlightBudget.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <chrono>
#include <numbers>
#include <thread>

namespace derivean::application::test {
namespace {
void checkFirstFlightFromMap(PlanetControl& planet) {
    using engine::test::require;
    planet.leaveLocalTerrain();
    // A slightly offset +X face of the 200-volume control is broad and tilted relative to radial up
    // while clearing the y = 0 icosahedral edge.
    planet.setView({.longitudeRadians = 0.01}).value();
    flightMap::submit(planet);
    planet.pick(0.5, 0.5).value();
    planet.enterLocalTerrain().value();
    const auto departure = flightMap::submit(planet);
    require(departure->localTerrain && departure->localTerrain->projection, "Expected an orthographic departure");
    planet.toggleMap().value();
    flightMap::submit(planet);
    planet.pick(0.5, 0.5).value();
    flightMap::submit(planet);
    const auto arrival = flightMap::prepareArrival(planet);
    require(planet.publish(arrival) && planet.flightActive(), "Fly here did not start a flight");
    const auto& view = arrival->localTerrain->flight.value();
    require(view.preferLocalHorizon && view.horizon && view.speedMetersPerSecond == 12,
            "Fly here from an orthographic map lost player speed or the local horizon");
    const auto trace =
        world::readSurfaceTraceRay(arrival->status.snapshot->sample->matter, view.eyeMeters, view.forward).value();
    const auto normal = trace.crossings.at(0).outwardUnitNormal.value();
    require(world::computeDotProduct(normal, view.outward) < 0.99, "Expected a tilted map destination");
    planet.moveFlight({.turnRightRadians = std::numbers::pi / 4}).value();
    const auto turned = planet.localTerrain()->flight.value();
    engine::test::compare(world::computeDotProduct(turned.right, normal), 0, "Fly here heading [cosine]", 2e-15);
}
} // namespace

void checkFlightDrawable() {
    using namespace std::chrono_literals;
    using engine::test::require;
    PlanetControl planet;
    planet.start({42, 0, 16, 0}).value();
    const auto settle = [&] {
        const auto limit = std::chrono::steady_clock::now() + 30s;
        for (;;) {
            const auto frame = planet.prepare().value();
            require(frame->status.phase != engine::planetRun::Phase::failed, frame->status.error);
            if (frame->status.phase == engine::planetRun::Phase::paused && frame->status.snapshot &&
                (!frame->localTerrain || frame->localTerrain->phase == LocalTerrainPhase::ready)) {
                return frame;
            }
            require(std::chrono::steady_clock::now() < limit, "The resized flight did not settle");
            std::this_thread::sleep_for(1ms);
        }
    };
    planet.resizeViewport(1440, 900, 1);
    require(planet.publish(settle()).has_value(), "Missing globe");
    planet.pick(0.5, 0.5).value();
    planet.enterFlight().value();
    require(planet.publish(settle()).has_value(), "Missing native flight");
    planet.pick(0.5, 0.5).value();
    auto initial = settle();
    require(planet.publish(initial) && initial->selection && initial->localTerrain->selection, "Missing initial pick");

    const auto targeted = initial->localTerrain->flight.value();
    require(!targeted.preferLocalHorizon && !targeted.horizon && targeted.speedMetersPerSecond == 1,
            "Targeted flight inherited the player camera");
    for (const auto width : {6144U, 7680U}) {
        const unsigned height = width == 6144 ? 3680 : 4320;
        require(!render::fitsFlightAttachments(width, height, render::flightBudgetBytes),
                "The full drawable must exceed the attachment budget");
        planet.resizeViewport(width, height, 2);
        const auto pending = settle();
        require(planet.presented() == initial.get() && planet.presented()->localTerrain->appearance,
                "Preparation replaced the old native presentation");
        const auto& local = pending->localTerrain;
        require(local && local->flight &&
                    local->flight->viewport == engine::camera::FlightViewport{0, 0, width, height} &&
                    local->flightTerrain && !local->flightTerrain->native && local->flightTerrain->pages.empty() &&
                    !local->flightTerrain->regions.empty() && !local->appearance && !local->terrain &&
                    !local->selection && !local->reading && !pending->selection,
                "The oversized drawable retained a native attachment or marker");
        require(!planet.requestSurfaceFlight() && !planet.surfaceFlight() && planet.presented() == initial.get(),
                "The crosshair accepted a resized viewport before its first submission");
        require(planet.publish(pending) && planet.presented() == pending.get() && planet.localTerrain() == local &&
                    planet.prepare().value() == pending && !planet.needsRedraw(),
                "The published exterior lost the displayed frame identity");
        require(local->fullFlight && !local->fullFlight->fullFlight && local->fullFlight->terrain &&
                    local->fullFlight->snapshot == local->snapshot && local->fullFlight->flight == local->flight,
                "The full native product no longer matches the submitted exterior");
        const auto reading = readScreen(*local, 0.5, 0.5);
        const auto physical = readScreen(*local->fullFlight, 0.5, 0.5);
        for (const auto* field : {"collision", "support", "matter"}) {
            require(reading.at(field) == physical.at(field), "The fitted frame changed a physical observation");
        }
        require(reading.at("matter").at("status") == "hit" && reading.at("collision").at("status") == "hit" &&
                    reading.at("selection").at("status") == "unavailable" && !reading.contains("voxel") &&
                    !planet.pick(0.5, 0.5) && !planet.pickPixel(width / 2., height / 2.),
                "The exterior lost its raw measurements or selected an invisible voxel");
        if (width == 6144) {
            planet.requestSurfaceFlight().value();
            flightMap::until("The over-budget native target did not settle", [&] {
                planet.pumpLocalTerrain();
                return planet.surfaceFlight()->arrival || !planet.surfaceFlight()->source;
            });
            require(!planet.surfaceFlight()->error.empty() && planet.presented() == pending.get() &&
                        planet.localTerrain()->flight == local->flight,
                    "An exterior-only image authorized a native arrival");
        }
        planet.toggleMap().value();
        require(planet.publish(settle()) && planet.presented()->mapObserver, "Missing map from the exterior");
        planet.toggleMap().value();
        const auto returned = settle();
        require(planet.publish(returned) && !returned->localTerrain->flightTerrain->native &&
                    returned->localTerrain->flight == local->flight,
                "Map return changed the fitted camera");
        planet.resizeViewport(1440, 900, 1);
        const auto restored = settle();
        require(planet.publish(restored) && restored->localTerrain->appearance && restored->localTerrain->terrain &&
                    restored->localTerrain->flight == initial->localTerrain->flight && planet.pick(0.5, 0.5),
                "Shrinking the drawable did not restore native detail");
        initial = settle();
        require(planet.publish(initial) && initial->selection, "Restored pick did not reach the image");
    }
    checkFirstFlightFromMap(planet);
}
} // namespace derivean::application::test
