#include "flight-terrain/FlightWalls.hpp"
#include "planet/fn/LocalTerrainInterface.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>

namespace derivean::application::test::flightTerrain {
namespace {
void checkOppositeWall(GraphicsDevice& graphics) {
    // The entry at X=-2.734375 rounds out to X=-2.75, behind the near plane.
    // The same tetrahedron has a staircase on the exit plane 24X+7Z=0.
    const world::MaterialVolume support{{Vector3Double{-2.734375, -25, 9.375}, Vector3Double{-2.734375, 25, 9.375},
                                         Vector3Double{1.75, 0, -6}, Vector3Double{-2.734375, 0, -20}}};
    const auto source = makeSource({engine::test::voxelControl::uniformMatter(support, 0)}, 1, 1800);
    const auto coverage = checked(buildCoverage(source));
    const auto frame = nativeFrame(source, {{-23, -1, -5}, {3, 2, 17}});
    const auto terrain = prepare(coverage, &frame);
    const render::VoxelLighting illumination{200000, {0, 0, 1}, 10000};
    for (const bool enteringSlope : {true, false}) {
        // Both rays hit the same +Z wall in (0,0,-3) at (0.025,0.0625,-0.25).
        const Vector3Double eye =
            enteringSlope ? Vector3Double{0.425, 0.0625, 0.05} : Vector3Double{-2.753125, 0.0625, 1.83359375};
        const auto view = checked(
            engine::camera::projectFlight({eye, {0, enteringSlope ? 1. : -1., 0}, {0, 0, 1}, -std::asin(0.6), 1},
                                          source.revision, {0, 0, 1089, 725}));
        const auto ray = checked(engine::camera::pixelRay(view, 544, 362));
        const auto physical = checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction));
        require(physical.crossings.size() == 2 && physical.crossings[0].entering && !physical.crossings[1].entering &&
                    physical.crossings[0].point == physical.crossings[1].point,
                "expected both sides of one tetrahedron");
        const auto& first = physical.crossings.front();
        const auto& exit = physical.crossings.back();
        const auto end =
            world::addVectors(ray.originMeters, world::scaleVector(ray.direction, enteringSlope ? 0.64 : 3.65));
        const auto wall = frame.collision->castRay(
            ray.originMeters, end, engine::voxelCollision::CollisionSurface::matterBoundary, [](const auto& contact) {
                return contact.face == grid::VoxelFace::positiveZ;
            });
        require(wall.contact && wall.contact->voxel == grid::VoxelIndex{0, 0, -3} && first.point == 0,
                "missing same-owner +Z wall");
        const auto distance = wall.contact->distanceMeters;
        requireNear(distance, enteringSlope ? 0.484375 : 3.45703125, 1e-6, "opposite native wall (m)");
        require(distance > first.distanceMeters && distance < exit.distanceMeters, "wall outside S01 span");
        if (!enteringSlope) {
            requireNear(first.distanceMeters, 0.0078125, 1e-10, "clipped voxel entry, first S01 (m)");
            requireNear(exit.distanceMeters, distance + 0.046 / 0.6, 1e-6, "oblique S01 exit (m)");
        }
        const auto exterior = renderImage(graphics, view, *prepare(coverage), illumination);
        const auto combined = renderImage(graphics, view, *terrain, illumination);
        const auto native = readNativeDistance(graphics, view, 544, 362);
        const auto expected = pixel(exterior, 544, 362);
        const auto actual = pixel(combined, 544, 362);
        if (enteringSlope) {
            require(native > 0 && wallErrorPixels(view, ray, native, &Vector3Double::coordinateZ, -0.25) < 1. / 256,
                    "lost legitimate sloped entrance");
        } else {
            require(native == 0 && expected == actual, "a rear step replaced the first face of the same volume");
        }
        checkSelection(frame, view, coverage, enteringSlope);
    }
}

void verifyCandidate(GraphicsDevice& graphics, double slope) {
    // All four oblique rays intersect the same native -Y face before the hot detached sheet.
    // The axial control skips the lateral hot block, then intersects a legitimate colder step.
    const bool axial = slope == 0;
    ControlPoints hot, cold;
    if (axial) {
        addBox(hot, {-1, 1.5, 6370999}, {0.09375, 1.625, 6371002});
        addBox(cold, {-1, 1.953125, 6370999}, {1, 3, 6371002});
    } else {
        addBox(hot, {0.0078125, 2.03125, 6370999}, {1, 2.046875, 6371002});
        addBox(cold, {-1, 2.0546875, 6370999}, {1, 3, 6371002});
    }
    const double scale = std::hypot(1., slope);
    const Vector3Double eye{axial ? 0.109375 : -0.015625 - slope * 0.125, axial ? 1. : 1.875, 6371001.0625};
    const auto wall =
        wallView(layers(hot, cold), foregroundWindow(), {eye, {1 / scale, -slope / scale, 0}, {0, 0, 1}, 0, 1024},
                 {eye.coordinateX + slope * (2.125 - eye.coordinateY), 2.125, eye.coordinateZ});
    require(wall.crossings.size() == (axial ? 2 : 4), "missing candidate surface");
    const grid::VoxelIndex expected = axial ? grid::VoxelIndex{0, 12, 50968008} : grid::VoxelIndex{-1, 16, 50968008};
    require(wall.contact.voxel == expected && wall.contact.face == grid::VoxelFace::negativeY,
            "unexpected first raw contact");
    const auto first = wall.contact.distanceMeters;
    requireNear(first, (axial ? 0.5 : 0.125 * scale) - wall.view.nearMeters, 1e-6, "first raw contact (m)");
    requireNear(wall.crossings.front().distanceMeters - first, axial ? 0.453125 : 0.03125 * scale, 1e-6,
                "first crossing displacement (m)");
    if (!axial) {
        requireNear(wall.crossings[1].distanceMeters - first, 0.046875 * scale, 1e-6, "exit displacement (m)");
    }
    const auto [coarse, raw, actual] = sampleWall(graphics, wall, {200000, {0, -1, 0}, 10000, 0, true});
    const auto native = readNativeDistance(graphics, wall.view, 544, 362);
    if (axial) {
        requireNear(native, 0.984375, 1e-6, "visible contact following rejected first wall (m)");
        require(actual != coarse && actual != raw, "missing the visible second native wall");
    } else {
        requireSameColor(actual, coarse, 0, "hidden oblique native wall leaked through the sheet");
        require(native == 0, "rejected native depth still written");
    }
    checkSelection(wall.frame, wall.view, wall.coverage, axial);
}
} // namespace

void checkDelayedEntry(GraphicsDevice& graphics) {
    // Match the camera's seven independent Jolt rays on both sides of the old axial cutoff.
    ControlPoints points;
    addBox(points, {-0.5, -0.5, 8}, {0.5, 0.062, 13});
    const auto source = makeSource(points, 1, 1800);
    const auto coverage = checked(buildCoverage(source));
    const auto frame = nativeFrame(source, {{-2, -2, 72}, {3, 2, 100}});
    const auto view = checked(engine::camera::projectFlight({{0, 3.062, 0}, {-1, 0, 0}, {0, 1, 0}, 0, 1},
                                                            source.revision, {0, 0, 1089, 725}));
    const auto detailed = prepare(coverage, &frame);
    const render::VoxelLighting illumination{200000, {0, 1, 0}, 10000, 0, true};
    const auto exterior = renderImage(graphics, view, *prepare(coverage), illumination);
    const auto native =
        renderImage(graphics, view, *checked(render::prepareFlightTerrain(coverage, {}, &frame)), illumination);
    const auto standaloneDepth = nativeDepths(graphics, view);
    const auto actual = renderImage(graphics, view, *detailed, illumination);
    const auto combinedDepth = nativeDepths(graphics, view);
    for (const unsigned row : {518, 522, 535, 540, 545, 550, 555}) {
        constexpr unsigned column = 543;
        const auto ray = checked(engine::camera::pixelRay(view, column, row));
        const auto physical = checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction));
        const auto end = world::addVectors(ray.originMeters, world::scaleVector(ray.direction, 14));
        const auto hit = frame.collision->castRay(ray.originMeters, end);
        require(physical.crossings.size() == 2 && hit.contact && hit.contact->voxel.coordinateY == -1 &&
                    hit.contact->face == grid::VoxelFace::positiveY,
                "missing quantized grazing entry");
        const auto& first = physical.crossings.front();
        const auto distance = hit.contact->distanceMeters;
        require(distance > first.distanceMeters && distance < physical.crossings[1].distanceMeters && first.entering &&
                    ownsFlightInterface(*detailed, ray, *hit.contact, first),
                "grazing entry needs the same verified owner");
        const auto coarse = pixel(exterior, column, row);
        const auto reference = pixel(native, column, row);
        const auto visible = pixel(actual, column, row);
        require(coarse != reference, "grazing control needs receiver contrast");
        const auto index = row * view.viewport.widthPixels + column;
        require(standaloneDepth[index] > 0 && standaloneDepth[index] == combinedDepth[index] && visible == reference,
                "legitimate grazing entry replaced by S01");
        const auto distanceMeters = wallDistance(view, ray, combinedDepth[index]);
        require(distanceMeters > 0 &&
                    wallErrorPixels(view, ray, distanceMeters, &Vector3Double::coordinateY, 0) < 1. / 256,
                "delayed native entry missed its wall");
    }
}

void checkCandidates(GraphicsDevice& graphics) {
    for (const double slope : {0., 4., 5., 6., 7.}) {
        verifyCandidate(graphics, slope);
    }
    checkOppositeWall(graphics);
}
} // namespace derivean::application::test::flightTerrain
