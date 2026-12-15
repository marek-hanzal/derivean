#include "flight-terrain/FlightControls.hpp"
#include "planet/fn/LocalTerrainRay.hpp"
#include "planet/service/PlanetControl.hpp"
#include "terrain-stream/WaitUntil.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numbers>

namespace derivean::application::test::flightTerrain {
namespace {
void checkUnprovenStep(GraphicsDevice& graphics, const LocalTerrainFrame& frame) {
    // After five 10 s steps S01 and the optical sample agree, but neither occupied volume owns this ray.
    constexpr unsigned sampleColumn = 1580;
    constexpr unsigned sampleRow = 860;
    namespace grid = engine::voxelGrid;
    const auto& view = *frame.flight;
    const auto ray = checked(engine::camera::pixelRay(view, sampleColumn, sampleRow));
    const auto reading = readLocalTerrainRay(frame, ray);
    require(reading.collision.contact && !reading.selection.contact && reading.matter &&
                !reading.matter->crossings.empty(),
            "missing junction rejected step");
    const auto index = reading.collision.contact->voxel;
    const auto first = reading.matter->crossings.front().point;
    bool found = false;
    for (const auto& region : frame.terrain->regions) {
        const auto& geometry = *region.product->geometry;
        const auto* cell = grid::findVoxel(geometry, index);
        if (!cell) {
            continue;
        }
        const auto optical = checked(render::projectVoxelMaterial(geometry, *cell, *frame.terrain->source.material));
        const auto volumes = grid::volumeContributions(geometry, *cell);
        require(optical && optical->sourcePoint == first && volumes.size() == 2 &&
                    std::ranges::none_of(volumes,
                                         [&](const auto& source) {
                                             return source.point == first;
                                         }),
                "a rejected step owns the source");
        found = true;
    }
    require(found, "missing junction native cell");
    const auto image = renderImage(graphics, view, *frame.flightTerrain, frame.lighting);
    auto exterior = *frame.flightTerrain;
    exterior.native.reset();
    exterior.pages.clear();
    const auto reference = renderImage(graphics, view, exterior, frame.lighting);
    const auto column = view.viewport.leftPixels + sampleColumn;
    const auto row = view.viewport.topPixels + sampleRow;
    const auto expected = pixel(reference, column, row);
    const auto visible = pixel(image, column, row);
    require(visible != Color{}, "empty nadir sample");
    requireSameColor(visible, expected, 0, "nadir fallback is not the committed surface");
}

void sampleFocus(GraphicsDevice& graphics, const LocalTerrainFrame& frame, const char* name) {
    const auto& view = *frame.flight;
    const auto& terrain = *frame.flightTerrain;
    const auto& viewport = view.viewport;
    require(viewport.widthPixels == 2880 && viewport.heightPixels == 1448 && terrain.native,
            "missing native focus view");
    const auto width = viewport.leftPixels + viewport.widthPixels;
    const auto height = viewport.topPixels + viewport.heightPixels;
    const auto draw = [&] {
        return readGpuImage(graphics, width, height, {0, 0, 0, 1}, [&](auto* commands, auto* target) {
            return render::drawFlightTerrain(graphics, commands, target, width, height, view, terrain, frame.lighting);
        });
    };
    const auto initial = draw();
    requireSameImage(initial, draw());
    const auto depths = nativeDepths(graphics, view);
    unsigned raw = 0, selected = 0;
    for (unsigned row = 20; row < viewport.heightPixels; row += 40) {
        for (unsigned column = 20; column < viewport.widthPixels; column += 40) {
            const auto ray = checked(engine::camera::pixelRay(view, column, row));
            const auto reading = readLocalTerrainRay(frame, ray);
            require(reading.matter.has_value(), "focus ray has no physical state");
            if (!reading.collision.contact) {
                // A clipped Jolt miss says nothing about display pages outside the collision window.
                require(!reading.selection.contact && reading.selection.status == reading.collision.status &&
                            reading.selection.status == engine::voxelCollision::CollisionStatus::unavailable,
                        "a clipped raw miss was published as a native hit or a clear camera ray");
                continue;
            }
            ++raw;
            const auto depth = depths[row * viewport.widthPixels + column];
            const double distance = depth ? (view.nearMeters * view.farMeters /
                                                 (depth * (view.farMeters - view.nearMeters) + view.nearMeters) -
                                             view.nearMeters) /
                                                world::computeDotProduct(ray.direction, view.forward)
                                          : 0;
            const auto& pick = reading.selection.contact;
            require(pick.has_value() == (depth != 0), "focus pick and GPU disagree on native visibility");
            if (pick) {
                ++selected;
                // Jolt and the rasterizer interpolate independently in binary32 within a few metres.
                requireNear(distance, pick->distanceMeters, 1e-4, "focus pick versus GPU depth (m)");
            }
        }
    }
    require(raw > 0, "missing focus contact");
    std::printf("[flight-terrain] focus %s | raw %u selected %u\n", name, raw, selected);
}
} // namespace

void checkFlightFocus(GraphicsDevice& graphics) {
    PlanetControl planet;
    constexpr std::uint64_t targetStep = 5;
    planet.start({42, 1, 14'415'511'680'000'000, targetStep}).value();
    // Bound each physical commit separately from the terrain publications.
    for (std::uint64_t step = 0; step <= targetStep; ++step) {
        engine::test::waitUntil("missing focus step", [&] {
            const auto status = planet.read();
            require(status.phase != engine::planetRun::Phase::failed, status.error);
            return status.snapshot && status.snapshot->sample->time.step >= step &&
                   (step < targetStep || status.phase == engine::planetRun::Phase::paused);
        });
    }
    const auto snapshot = planet.read().snapshot;
    require(snapshot && snapshot->sample->time.step == targetStep && snapshot->sample->time.elapsedSeconds == 50,
            "unexpected focus boundary");
    planet.resizeViewport(2880, 1800, 2);
    const auto submit = [&] {
        const auto frame = planet.prepare().value();
        const auto published = planet.publish(frame);
        require(published.has_value() && planet.presented() == frame.get() &&
                    planet.presentedFrameNumber() == published,
                "focus publication failed");
        return frame->localTerrain;
    };
    submit();
    const auto enter = [&](double latitudeRadians, double longitudeRadians) {
        auto globe = planet.view();
        globe.latitudeRadians = latitudeRadians;
        globe.longitudeRadians = longitudeRadians;
        globe.daylight = false;
        planet.setView(globe).value();
        submit();
        planet.pick(.5, .5).value();
        planet.enterFlight().value();
    };
    const auto publishedTerrain = [&] {
        engine::test::waitUntil("native focus publication timed out", [&] {
            planet.pumpLocalTerrain();
            const auto frame = planet.localTerrain();
            require(frame && frame->error.empty(), frame ? frame->error : "missing local terrain");
            return frame->phase == LocalTerrainPhase::ready;
        });
        const auto frame = submit();
        require(frame && frame->snapshot == snapshot && frame->flight && frame->terrain && frame->flightTerrain &&
                    frame->flightTerrain->native,
                "incomplete focus publication");
        return frame;
    };
    const auto visit = [&](const char* name) {
        const auto frame = publishedTerrain();
        sampleFocus(graphics, *frame, name);
        return frame->flight->pitchRadians;
    };
    enter(0, 0);
    const auto initial = visit("entry");
    planet.moveFlight({.forward = 1, .elapsedSeconds = .125}).value();
    visit("forward");
    planet.moveFlight({.lookUpRadians = -initial}).value();
    visit("horizon");
    planet.moveFlight({.lookUpRadians = -std::numbers::pi / 2}).value();
    visit("nadir");

    planet.leaveLocalTerrain();
    submit();
    // The equatorial native window lies inside a single volume at 50 s. Visit the junction on the same snapshot.
    enter(-0.28896137508587427, 2.5739479698352499);
    planet.moveFlight({.lookUpRadians = -std::numbers::pi / 2}).value();
    checkUnprovenStep(graphics, *publishedTerrain());
}
} // namespace derivean::application::test::flightTerrain
