#include "FlightMapControls.hpp"
#include "FlightSelectionControls.hpp"
#include "planet/service/PlanetControl.hpp"
#include "voxel-render/constant/FlightBudget.hpp"
#include <chrono>
#include <thread>

namespace derivean::application::test {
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

    for (const auto width : {6144U, 7680U}) {
        const unsigned height = width == 6144 ? 3680 : 4320;
        require(!render::fitsFlightAttachments(width, height, render::flightBudgetBytes),
                "The full drawable must exceed the attachment budget");
        planet.resizeViewport(width, height, 2);
        const auto pending = settle();
        require(planet.presented() == initial.get() && planet.presented()->localTerrain->appearance,
                "Preparation replaced the old native presentation");
        const auto& local = pending->localTerrain;
        require(local && local->flight && local->flightTerrain && !local->flightTerrain->native &&
                    local->flightTerrain->pages.empty() && !local->flightTerrain->regions.empty() &&
                    !local->appearance && !local->terrain && !local->selection && !local->reading &&
                    !pending->selection,
                "The oversized drawable retained a native attachment or marker");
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
            // The input layout can change before the old image is replaced.
            planet.resizeViewport(1440, 900, 1);
            planet.requestSurfaceFlight().value();
            const auto departure = planet.localTerrain();
            require(departure && departure->flight &&
                        departure->flight->viewport == initial->localTerrain->flight->viewport &&
                        departure->flightTerrain == local->flightTerrain &&
                        departure->fullFlight == local->fullFlight && !departure->appearance &&
                        planet.presented() == pending.get(),
                    "A resize revealed unpublished native geometry while holding the crosshair departure");
            planet.resizeViewport(width, height, 2);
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
}
} // namespace derivean::application::test
