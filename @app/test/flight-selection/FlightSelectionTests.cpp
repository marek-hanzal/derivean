#include "CheckPresentedFlightPick.hpp"
#include "FlightMapControls.hpp"
#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "mcp/fn/DescribeLocalTerrain.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include "surface-ray/fn/ReadSurfaceTraceRay.hpp"
#include "terrain-detail/TerrainControls.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "voxel-view/fn/FlightSafety.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test {
namespace {
using engine::test::compare;
using engine::test::require;
using engine::test::terrainChecks::addBox;
using engine::test::terrainChecks::checked;
using engine::test::terrainChecks::ControlPoints;

void checkFlightAim() {
    PlanetControl planet;
    planet.start({42, 0, 16, 0}).value();
    flightMap::awaitStep(planet, 0);
    // The +X sight in the 200-volume control intersects a broad plane tilted about 22 degrees.
    planet.setView({.longitudeRadians = 0}).value();
    flightMap::submit(planet);
    planet.pick(0.5, 0.5).value();
    const auto selected = planet.view().selection.value().positionMeters;
    planet.enterFlight().value();
    const auto targeted = planet.localTerrain()->flight.value();
    compare(targeted.speedMetersPerSecond, 1, "targeted entry speed [m/s]");
    const auto anchor = world::addVectors(targeted.eyeMeters, world::scaleVector(targeted.forward, 1.5));
    compare(world::computeVectorLength(world::subtractVectors(anchor, selected)), 0, "selection aim [m]", 1e-7);
    const auto matter = planet.read().snapshot->sample->matter;
    const auto trace = checked(world::readSurfaceTraceRay(matter, targeted.eyeMeters, targeted.forward));
    const auto normal = trace.crossings.at(0).outwardUnitNormal.value();
    require(world::computeDotProduct(normal, targeted.outward) < 0.99, "The control needs a tilted plane");
    planet.leaveLocalTerrain();

    planet.enterFlight(FlightAim::horizon).value();
    const auto player = planet.localTerrain()->flight.value();
    compare(player.speedMetersPerSecond, 12, "player entry speed [m/s]");
    require(player.eyeMeters == targeted.eyeMeters && player.outward == targeted.outward,
            "Looking ahead changed the cleared eye or radial axis");
    // The vanishing line of the physical plane must stay on the same row for the full turn.
    for (unsigned step = 0; step <= 8; ++step) {
        if (step) {
            planet.moveFlight({.turnRightRadians = std::numbers::pi / 4}).value();
        }
        const auto view = planet.localTerrain()->flight.value();
        const double row = (1 - std::tan(0.035) / view.tangentHalfVertical) / 2;
        require(row > 0 && row < 0.5, "The local horizontal is outside the upper half of the view");
        for (double column : {0., 0.5, 1.}) {
            const auto ray = checked(engine::camera::cameraRay(view, column, row));
            compare(world::computeDotProduct(ray.direction, normal), 0, "surface horizon [cosine]", 2e-15);
        }
    }
    const auto submitted = flightMap::submit(planet)->localTerrain->flight.value();
    planet.toggleMap().value();
    require(flightMap::submit(planet)->mapObserver->direction == submitted.forward, "Map lost the surface heading");
    planet.toggleMap().value();
    require(planet.localTerrain()->flight == submitted, "Map return changed the surface horizon");

    // Both an oblique crosshair and a vertical one must retain the plane and the displayed heading.
    for (double look : {-0.5, -std::numbers::pi}) {
        planet.moveFlight({.lookUpRadians = look}).value();
        const auto departure = planet.localTerrain()->flight.value();
        const auto ray = checked(engine::camera::cameraRay(departure, 0.5, 0.5));
        const auto target = checked(
            engine::voxelView::findFlightTarget(*planet.read().snapshot, ray, engine::camera::flightState(departure)));
        const auto arrival = checked(engine::camera::projectFlight(target.flight, target.revision, departure.viewport));
        require(arrival.horizon && arrival.horizon->normal == normal, "Crosshair lost the local horizon");
        compare(world::computeVectorLength(world::subtractVectors(arrival.right, departure.right)), 0,
                "crosshair heading [unit chord]", 2e-15);
        compare(world::computeVectorLength(world::subtractVectors(arrival.forward, ray.direction)), 0,
                "crosshair aim [unit chord]", 2e-15);
    }
}

void checkDistantSelection() {
    ControlPoints points;
    addBox(points, {-1, 450, 6370999}, {1, 451, 6371002});
    addBox(points, {-1, 512, 6370999}, {1, 513, 6371002});
    const auto snapshot = snapshotFor(std::move(points), 1);
    constexpr SDL_Rect screen{0, 0, 3456, 2168};
    const auto check = [&](LocalTerrainControl& terrain, bool native) {
        const double eyeY = 450. - (native ? 300. : 450.);
        const engine::camera::FlightState pose{{0.0625, eyeY, 6371001.0625}, {1, 0, 0}, {0, 0, 1}, 0, 1024};
        const auto frame = submit(terrain, snapshot, screen, pose, native);
        for (double offsetPixels : {0., -1.5, 2.5}) {
            const double horizontal = 0.5 + offsetPixels / screen.w;
            const auto ray = checked(engine::camera::cameraRay(*frame->flight, horizontal, 0.5));
            const double distance = (450. - ray.originMeters.coordinateY) / ray.direction.coordinateY;
            const auto data = readScreen(*frame, horizontal, 0.5);
            require(data.at("matter").at("status") == "hit", "S01 missed the first wall");
            compare(data.at("matter").at("distanceMeters"), distance, "S01 distance (m)", 1e-10);
            if (!native) {
                require(data.at("selection").at("status") == "unavailable" &&
                            data.at("collision").at("status") == "unavailable" && !data.contains("voxel") &&
                            !terrain.pick(frame, ray),
                        "the distant S01 wall reported a native contact");
                continue;
            }
            auto extended = ray;
            extended.maximumDistanceMeters = 500;
            const auto comparison = engine::voxelView::pick(extended, frame->terrain->collision.get()).matter;
            require(comparison.contact.has_value(), "500 m control missed the first wall");
            compare(comparison.contact->distanceMeters, distance, "500 m ray (m)", 1e-10);
            require(data.at("selection").at("status") == "hit" && terrain.pick(frame, ray).has_value(),
                    std::format("Missed visible wall at {} m for {} pixel offset", distance, offsetPixels));
            compare(data.at("collision").at("distanceMeters"), distance, "native distance from near plane (m)", 1e-10);
            require(data.at("selection").at("voxelCoordinates")[1] == "3600", "selected the wrong native wall");
        }
        const auto empty = readScreen(*frame, 0.99, 0.5);
        require(empty.at("collision").at("status") == "unavailable" &&
                    empty.at("selection").at("status") == "unavailable",
                "a ray leaving coverage reported a clear path");
    };
    for (bool nativeFirst : {true, false}) {
        LocalTerrainControl terrain;
        terrain.enter({{0, 450, 6371001}, {0, 0, 1}, {}}, screen, true).value();
        check(terrain, nativeFirst);
        check(terrain, !nativeFirst);
    }
}

void checkBoundary(double sign, double foreground, bool inside, bool detached, double rearStartMeters = 2) {
    // Match the reversed-depth layer controls in flight-terrain/FlightForeground.cpp.
    ControlPoints points;
    const auto slab = [&](double lower, double upper) {
        addBox(points, {-1, sign > 0 ? lower : -upper, 6370999}, {1, sign > 0 ? upper : -lower, 6371002});
    };
    if (detached) {
        slab(foreground, foreground + 0.03125);
        slab(rearStartMeters, 3);
    } else {
        slab(inside ? 0 : 1.953125, inside ? 2.078125 : 3);
    }
    const double origin = detached ? (inside ? foreground + 0.00390625 : 0) : 1;
    LocalTerrainControl terrain;
    constexpr SDL_Rect screen{0, 0, 1089, 725};
    terrain.enter({{0, sign, 6371001}, {0, 0, 1}, {}}, screen, true).value();
    const auto frame = submit(terrain, snapshotFor(std::move(points), 1), screen, sign * origin, sign);
    const auto result = checkPixel(terrain, frame, !detached);
    const auto& crossings = result.matter->crossings;
    require(!crossings.empty() && readScreen(*frame, 0.5, 0.5).contains("reading"), "missing screen reading");
    const double first = detached ? foreground + (inside ? 0.03125 : 0) : inside ? 2.078125 : 1.953125;
    const double native = !detached && inside ? 2.125 : 2;
    compare(crossings.front().distanceMeters, first - origin - 0.015625, "first physical boundary (m)", 1e-10);
    compare(result.collision.contact->distanceMeters, native - origin - 0.015625, "Jolt boundary (m)", 1e-10);
    if (detached && inside) {
        require(crossings.size() == 3 && !crossings.front().entering && crossings[1].entering,
                "the front exit must precede the rear entry");
        compare(crossings[1].distanceMeters, rearStartMeters - origin - 0.015625, "second physical entry (m)", 1e-10);
    }
}

void clearHiddenSelection() {
    // The rear slab is visible at the side. Moving the pick behind the sheet must clear the earlier indicator.
    ControlPoints points;
    addBox(points, {-0.25, 1, 6370999}, {0.25, 1.03125, 6371002});
    addBox(points, {-1, 2, 6370999}, {1, 3, 6371002});
    const auto snapshot = snapshotFor(std::move(points), 1);
    LocalTerrainControl terrain;
    constexpr SDL_Rect screen{0, 0, 1089, 725};
    terrain.enter({{0, 1, 6371001}, {0, 0, 1}, {}}, screen, true).value();
    const auto frame = submit(terrain, snapshot, screen, 0);
    const auto sideRay = checked(engine::camera::pixelRay(*frame->flight, 747, 362));
    terrain.pick(frame, sideRay).value();
    const auto side = submit(terrain, snapshot, screen, 0);
    require(side->selection && side->selection->voxel.coordinateY == 16 && side->reading, "missing visible side pick");
    const auto centerRay = checked(engine::camera::pixelRay(*side->flight, 544, 362));
    require(!terrain.pick(side, centerRay), "selected the center of the occluded slab");
    const auto center = submit(terrain, snapshot, screen, 0);
    const auto inspector = describeLocalTerrain(*center);
    require(!center->selection && !center->reading && !inspector.contains("selection") &&
                !inspector.contains("reading"),
            "an occluded click retained the previous selection or inspector reading");
}

void checkUnambiguousDetail(bool silhouette) {
    ControlPoints points;
    if (silhouette) {
        // The last cell is occupied across 3/4 of its width. Its native silhouette is visible against vacuum.
        addBox(points, {-1, 1, 6370999}, {0.09375, 2, 6371002});
    } else {
        // The near cell ends 0.046875 m beyond the real exit, within one diagonal of the next entry.
        addBox(points, {-1, 0, 6370999}, {1, 1.828125, 6371002});
        addBox(points, {-1, 2.03125, 6370999}, {1, 3, 6371002});
    }
    const auto snapshot = snapshotFor(std::move(points), 1);
    LocalTerrainControl terrain;
    constexpr SDL_Rect screen{0, 0, 1089, 725};
    terrain.enter({{0, 1, 6371001}, {0, 0, 1}, {}}, screen, true).value();
    const auto frame = submit(terrain, snapshot, screen, silhouette ? 0 : 1);
    const unsigned column = silhouette ? 572 : 544;
    const auto ray = checked(engine::camera::pixelRay(*frame->flight, column, 362));
    const auto data = readScreen(*frame, (column + 0.5) / screen.w, 0.5);
    require(data.at("matter").at("status") == (silhouette ? "miss" : "hit"), "unexpected physical control");
    require(data.at("selection").at("status") == "hit" && terrain.pick(frame, ray).has_value(),
            silhouette ? "lost the native silhouette against vacuum" : "lost the first exit in a narrow gap");
    require(data.at("selection").at("voxelCoordinates")[1] == (silhouette ? "8" : "14"),
            "wrong visible wall at a narrow gap or silhouette");
}
} // namespace
} // namespace derivean::application::test

int main() {
    using namespace derivean::application::test;
    try {
        checkFlightAim();
        checkFlightPages();
        checkFlightRevision();
        checkPresentedFlightPick();
        checkFlightDrawable();
        checkFlightGrazing();
        checkFlightSource();
        checkFlightMapReturn();
        checkFlightMapArrival();
        checkDistantSelection();
        clearHiddenSelection();
        for (const double sign : {1., -1.}) {
            checkBoundary(sign, 1.875, true, true, 2.03125);
            checkBoundary(sign, 1., false, true);
            checkBoundary(sign, 1.875, false, true);
            checkBoundary(sign, 1.875, true, true);
            checkBoundary(sign, 0, false, false);
            checkBoundary(sign, 0, true, false);
        }
        checkUnambiguousDetail(false);
        checkUnambiguousDetail(true);
        std::puts("Flight selection passed");
        return 0;
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "Flight selection failed: %s\n", failure.what());
        return 1;
    }
}
