#include "CheckFlightMapReturn.hpp"
#include "CheckPresentedFlightPick.hpp"
#include "FlightSelectionControls.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "mcp/fn/DescribeLocalTerrain.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "terrain-detail/TerrainControls.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include <cstdio>

namespace derivean::application::test {
namespace {
using engine::test::compare;
using engine::test::require;
using engine::test::terrainChecks::addBox;
using engine::test::terrainChecks::checked;
using engine::test::terrainChecks::ControlPoints;

void checkDistantSelection() {
    ControlPoints points;
    addBox(points, {-1, 450, 6370999}, {1, 451, 6371002});
    addBox(points, {-1, 512, 6370999}, {1, 513, 6371002});
    const auto snapshot = snapshotFor(std::move(points), 1);
    LocalTerrainControl terrain;
    constexpr SDL_Rect screen{0, 0, 3456, 2168};
    terrain.enter({{0, 450, 6371001}, {0, 0, 1}, {}}, screen, true).value();
    for (double eyeY : {150., 0.}) {
        const auto frame = submit(terrain, snapshot, screen, eyeY);
        for (double offsetPixels : {0., -1.5, 2.5}) {
            const double horizontal = 0.5 + offsetPixels / screen.w;
            const auto ray = checked(engine::camera::cameraRay(*frame->flight, horizontal, 0.5));
            const double distance = (450. - ray.originMeters.coordinateY) / ray.direction.coordinateY;
            const auto data = readScreen(*frame, horizontal, 0.5);
            auto extended = ray;
            extended.maximumDistanceMeters = 500;
            const auto comparison = engine::voxelView::pick(extended, frame->terrain->collision.get()).matter;
            require(comparison.contact.has_value(), "500 m control missed the first wall");
            compare(comparison.contact->distanceMeters, distance, "500 m ray (m)", 1e-10);
            compare(data.at("matter").at("distanceMeters"), distance, "S01 distance (m)", 1e-10);
            require(data.at("selection").at("status") == "hit" && terrain.pick(frame, ray).has_value(),
                    std::format("Missed visible wall at {} m for {} pixel offset", distance, offsetPixels));
            compare(data.at("collision").at("distanceMeters"), distance, "native distance from near plane (m)", 1e-10);
            require(data.at("selection").at("voxelCoordinates")[1] == "3600", "selected the wrong native wall");
        }
        const auto empty = readScreen(*frame, 0.99, 0.5);
        require(empty.at("collision").at("status") == "unavailable" &&
                    empty.at("selection").at("status") == "unavailable",
                "a ray leaving coverage reported a clear path");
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
    const auto ray = checked(engine::camera::pixelRay(*frame->flight, 544, 362));
    const auto data = readScreen(*frame, 0.5, 0.5);
    const double first = detached ? foreground + (inside ? 0.03125 : 0) : inside ? 2.078125 : 1.953125;
    const double native = !detached && inside ? 2.125 : 2;
    compare(data.at("matter").at("distanceMeters"), first - origin - 0.015625, "first physical boundary (m)", 1e-10);
    compare(data.at("collision").at("distanceMeters"), native - origin - 0.015625, "Jolt boundary (m)", 1e-10);
    if (detached && inside) {
        const auto physical =
            checked(world::readSurfaceRay(frame->snapshot->sample->matter, ray.originMeters, ray.direction));
        require(physical.crossings.size() == 3 && !physical.crossings.front().entering &&
                    physical.crossings[1].entering,
                "the front exit must precede the rear entry");
        compare(physical.crossings[1].distanceMeters, rearStartMeters - origin - 0.015625, "second physical entry (m)",
                1e-10);
    }
    const bool picked = terrain.pick(frame, ray).has_value();
    const bool selected = data.at("selection").at("status") == "hit";
    const auto submitted = submit(terrain, frame->snapshot, screen, sign * origin, sign);
    const auto inspector = describeLocalTerrain(*submitted);
    require(submitted->selection.has_value() == picked && submitted->reading.has_value() == picked &&
                inspector.contains("selection") == picked && inspector.contains("reading") == picked,
            "The inspector or its local selection still showed a hidden wall");
    if (picked) {
        compare(submitted->reading->positionMeters.coordinateY, sign * first, "displayed physical anchor Y (m)", 1e-10);
    }
    std::printf("eye Y %g m, sign %g, S01 %g m, native %g m, visible %d, picked %d, MCP %d\n", sign * origin, sign,
                first, native, !detached, picked, selected);
    std::fflush(stdout);
    require(picked == !detached && selected == picked && data.contains("voxel") == picked && data.contains("reading"),
            std::format("Physical {} m, native {} m, sign {}, inside {}, detached {}, pick {}, readback {}", first,
                        native, sign, inside, detached, picked, selected));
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
    try {
        derivean::application::test::checkPresentedFlightPick();
        derivean::application::test::checkFlightDrawable();
        derivean::application::test::checkFlightPages();
        derivean::application::test::checkFlightGrazing();
        derivean::application::test::checkFlightSource();
        derivean::application::test::checkFlightMapResize();
        derivean::application::test::checkFlightMapCoverage();
        derivean::application::test::checkFlightMapReturn();
        derivean::application::test::checkDistantSelection();
        derivean::application::test::clearHiddenSelection();
        for (const double sign : {1., -1.}) {
            derivean::application::test::checkBoundary(sign, 1.875, true, true, 2.03125);
            derivean::application::test::checkBoundary(sign, 1., false, true);
            derivean::application::test::checkBoundary(sign, 1.875, false, true);
            derivean::application::test::checkBoundary(sign, 1.875, true, true);
            derivean::application::test::checkBoundary(sign, 0, false, false);
            derivean::application::test::checkBoundary(sign, 0, true, false);
        }
        derivean::application::test::checkUnambiguousDetail(false);
        derivean::application::test::checkUnambiguousDetail(true);
        std::puts("Flight selection passed");
        return 0;
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "Flight selection failed: %s\n", failure.what());
        return 1;
    }
}
