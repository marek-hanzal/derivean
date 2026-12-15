#include "flight-terrain/FlightControls.hpp"
#include "planet/fn/LocalTerrainRay.hpp"
#include "planet/service/PlanetControl.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>
#include <cstdio>
#include <numbers>
#include <string_view>

namespace derivean::application::test::flightTerrain {
namespace {
void waitForPublication(auto ready) {
    const auto limit = SDL_GetTicks() + 30000;
    while (!ready()) {
        require(SDL_GetTicks() < limit, "native focus publication timed out");
        SDL_Delay(1);
    }
}

void checkUnprovenStep(GraphicsDevice& graphics, const LocalTerrainFrame& frame, const Image& image) {
    // At 5/16 the projected equatorial ray hits a different tetrahedron than either local contributor.
    namespace grid = engine::voxelGrid;
    const auto& view = *frame.flight;
    const auto ray = checked(engine::camera::pixelRay(view, 1420, 20));
    const auto reading = readLocalTerrainRay(frame, ray);
    require(reading.collision.contact && !reading.selection.contact && reading.matter &&
                !reading.matter->crossings.empty(),
            "missing equatorial rejected step");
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
        require(optical && volumes.size() == 2 &&
                    std::ranges::none_of(volumes,
                                         [&](const auto& source) {
                                             return source.point == first;
                                         }),
                "a rejected step owns the source");
        std::printf("[flight-terrain] nadir (1420,20) source %u optical %u occupied %u,%u\n", first,
                    optical->sourcePoint, volumes[0].point, volumes[1].point);
        found = true;
    }
    require(found, "missing equatorial native cell");
    auto exterior = *frame.flightTerrain;
    exterior.native.reset();
    exterior.pages.clear();
    const auto reference = renderImage(graphics, view, exterior, frame.lighting);
    const auto column = view.viewport.leftPixels + 1420;
    const auto row = view.viewport.topPixels + 20;
    const auto expected = pixel(reference, column, row);
    const auto visible = pixel(image, column, row);
    std::printf("[flight-terrain] nadir (1420,20) S01 %d %d %d visible %d %d %d\n", expected[0], expected[1],
                expected[2], visible[0], visible[1], visible[2]);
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
    const auto renderFocus = [&](double& recorded) {
        return readGpuImage(graphics, width, height, {0, 0, 0, 1}, [&](auto* commands, auto* target) {
            const auto start = std::chrono::steady_clock::now();
            const auto result =
                render::drawFlightTerrain(graphics, commands, target, width, height, view, terrain, frame.lighting);
            recorded = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
            return result;
        });
    };
    double cold = 0, warm = 0;
    const auto initial = renderFocus(cold);
    const auto start = std::chrono::steady_clock::now();
    const auto image = renderFocus(warm);
    const auto elapsed = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    requireSameImage(initial, image);
    const auto depths = nativeDepths(graphics, view);
    unsigned raw = 0, selected = 0, matched = 0, conflicts = 0;
    double worst = 0;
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
            selected += pick.has_value();
            const double error = std::abs(distance - (pick ? pick->distanceMeters : 0.));
            // Jolt and rasterization use independent binary32 interpolation in a few-metre neighbourhood.
            if (pick && depth && error <= 1e-4) {
                ++matched;
                worst = std::max(worst, error);
            } else {
                conflicts += pick.has_value() || depth;
                if (conflicts <= 4) {
                    std::printf("[flight-terrain] %s (%u,%u) source %u raw %.8f selected %.8f native %.8f m\n", name,
                                column, row,
                                reading.matter->crossings.empty() ? 0 : reading.matter->crossings.front().point,
                                reading.collision.contact->distanceMeters, pick ? pick->distanceMeters : 0., distance);
                }
            }
        }
    }
    std::printf("[flight-terrain] focus %s | raw %u selected %u matched %u conflicts %u worst %.8f m | cold %.3f "
                "repeat %.3f readback %.3f ms\n",
                name, raw, selected, matched, conflicts, worst, cold, warm, elapsed);
    if (std::string_view(name) == "nadir") {
        checkUnprovenStep(graphics, frame, image);
    }
    require(raw && matched == selected && !conflicts, "focus pick and GPU depth disagree");
}
} // namespace

void checkFlightFocus(GraphicsDevice& graphics) {
    PlanetControl planet;
    planet.start({42, 1, 16, 5}).value();
    waitForPublication([&] {
        return planet.read().phase == engine::planetRun::Phase::paused;
    });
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
    auto globe = planet.view();
    globe.latitudeRadians = 0;
    globe.longitudeRadians = 0;
    globe.daylight = false;
    planet.setView(globe).value();
    submit();
    planet.pick(.5, .5).value();
    planet.enterFlight().value();
    const auto visit = [&](const char* name) {
        waitForPublication([&] {
            planet.pumpLocalTerrain();
            return planet.localTerrain()->phase == LocalTerrainPhase::ready;
        });
        const auto frame = submit();
        require(frame && frame->flight && frame->flightTerrain, "incomplete focus publication");
        sampleFocus(graphics, *frame, name);
        return frame->flight->pitchRadians;
    };
    const auto initial = visit("entry");
    planet.moveFlight({.forward = 1, .elapsedSeconds = .125}).value();
    visit("forward");
    planet.moveFlight({.lookUpRadians = -initial}).value();
    visit("horizon");
    planet.moveFlight({.lookUpRadians = -std::numbers::pi / 2}).value();
    visit("nadir");
}
} // namespace derivean::application::test::flightTerrain
