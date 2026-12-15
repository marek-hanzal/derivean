#include "CheckVoxelControls.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "flight-clearance/fn/FlightClearance.hpp"
#include "terrain-stream/StreamControls.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-view/fn/FlightSafety.hpp"
#include <cstdio>
#include <limits>
#include <numbers>
#include <utility>

namespace derivean::engine::test::voxelControl {
namespace {
using planetChecks::checked;
using terrainChecks::addBox;
using voxelCollision::CollisionStatus;
using world::Vector3Double;
constexpr double site = 6'371'000;
constexpr double speed = camera::maximumFlightSpeedMetersPerSecond;

void checkArc() {
    // At radius 5 the chord meets (2.5,2.5) and misses (3,4). The quarter circle does the opposite.
    const camera::FlightState start{{5, 0, 0}, {0, 0, -1}, {1, 0, 0}, 0, speed};
    const camera::FlightMotion quarter{.forward = 1, .elapsedSeconds = 2.5 * std::numbers::pi / speed};
    ControlPoints points;
    addBox(points, {2.375, 2.375, -0.125}, {2.625, 2.625, 0.125});
    const auto clear = streamSnapshot(terrainChecks::makeSource(points, 1), 520);
    const auto around = checked(voxelView::moveFlight(start, *clear, quarter, nullptr));
    require(around.status == CollisionStatus::clear && around.flight == checked(camera::moveFlight(start, {}, quarter)),
            "chord through matter blocked the clear arc");
    addBox(points, {2.875, 3.875, -0.125}, {3.125, 4.125, 0.125});
    const auto blocked = streamSnapshot(terrainChecks::makeSource(points, 2), 520);
    const auto stopped = checked(voxelView::moveFlight(start, *blocked, quarter, nullptr));
    require(stopped.status != CollisionStatus::clear && stopped.flight.eyeMeters.coordinateX > 3.125,
            "a clear chord admitted a blocked arc");
}

void checkDescent(const planetRun::Snapshot& snapshot, const terrainStream::TerrainFrame& terrain) {
    // MCP flySeconds [0, 0, -8] would cross the centre, but reaches an exposed wall after just 0.375 m.
    const camera::FlightState start{{site + 1, 0.25, 0}, {0, 1, 0}, {1, 0, 0}, 0, speed};
    const camera::FlightMotion descent{.outward = -1, .elapsedSeconds = 8};
    const auto stopped = voxelView::moveFlight(start, snapshot, descent, &terrain);
    if (!stopped) {
        throw std::runtime_error(std::format("radial descent at {} m/s for 8 s rejected before wall: {}",
                                             start.speedMetersPerSecond, stopped.error()));
    }
    const double clearance = stopped->flight.eyeMeters.coordinateX - (site + 0.625);
    std::printf("S10f | radial descent %.0f m/s for 8 s | stopped %.9f m before native wall\n",
                stopped->flight.speedMetersPerSecond, clearance);
    require(stopped->status == CollisionStatus::hit && clearance >= 0.03125 && clearance < 0.05,
            "a rejected trip through the centre prevented a legal approach to the wall");
    const camera::FlightMotion combined{
        .turnRightRadians = 0.25, .speedDoublings = 20, .outward = -1, .elapsedSeconds = 8};
    auto slower = start;
    slower.speedMetersPerSecond = 1;
    const auto turned = checked(voxelView::moveFlight(slower, snapshot, combined, &terrain));
    require(turned.status == CollisionStatus::hit && turned.flight.eyeMeters == stopped->flight.eyeMeters &&
                turned.flight.right != start.right && turned.flight.speedMetersPerSecond == speed,
            "stopping at a wall lost the turn or speed change");
    auto clear = start;
    clear.eyeMeters.coordinateY = 2;
    require(!voxelView::moveFlight(clear, snapshot, descent, &terrain),
            "an unobstructed line through the centre became a legal flight");
    require(!voxelView::moveFlight(start, snapshot, {.outward = -1, .elapsedSeconds = 2048}, &terrain),
            "a wall excused travel outside the flight coordinate range");

    auto nadir = start;
    nadir.pitchRadians = -std::numbers::pi / 2;
    camera::FlightMotion aligned{.forward = 1, .outward = -1, .elapsedSeconds = 2048};
    require(!voxelView::moveFlight(nadir, snapshot, aligned, &terrain),
            "aligned descent at 1048576 m/s for 2048 s accepted 2147483648 m despite the 1073741824 m limit");
    for (double seconds : {8., 1024.}) {
        aligned.elapsedSeconds = seconds;
        const auto legal = checked(voxelView::moveFlight(nadir, snapshot, aligned, &terrain));
        require(legal.status == CollisionStatus::hit && legal.flight.eyeMeters == stopped->flight.eyeMeters,
                std::format("aligned controls changed the stop on a supported {} s descent", seconds));
    }
    aligned.elapsedSeconds = std::numeric_limits<double>::infinity();
    require(!voxelView::moveFlight(nadir, snapshot, aligned, &terrain), "a wall excused an infinite duration");
    require(!camera::moveFlight(start, {}, {.forward = 1, .right = 1, .elapsedSeconds = 1280}),
            "a diagonal arc of 1342177280 m exceeded the 1073741824 m limit");
    require(camera::moveFlight(start, {}, {.outward = 0.25, .elapsedSeconds = 2048}).has_value(),
            "a quarter-speed climb of 536870912 m was within the 1073741824 m limit");
}

void checkPassage(const planetRun::Snapshot& snapshot, const terrainStream::TerrainFrame& terrain) {
    const auto fly = [&](double side, double sign, const terrainStream::TerrainFrame* frame) {
        const camera::FlightState start{{site - sign, side, 0}, {0, 1, 0}, {1, 0, 0}, 0, speed};
        const camera::FlightMotion motion{.outward = sign, .elapsedSeconds = 2 / speed};
        return checked(voxelView::moveFlight(start, snapshot, motion, frame));
    };
    for (double sign : {-1., 1.}) {
        const auto wall = fly(0.25, sign, &terrain);
        const double face = sign > 0 ? site : site + 0.625;
        const double distance = (face - wall.flight.eyeMeters.coordinateX) * sign;
        require(wall.status == CollisionStatus::hit && distance >= 0.03125 && distance < 0.05,
                std::format("2 m sweep through 0.125 m wall, sign {} stopped {} m from first face", sign, distance));
        const auto opening = fly(0.0625, sign, &terrain);
        require(opening.status == CollisionStatus::clear && (opening.flight.eyeMeters.coordinateX - site) * sign > 0.99,
                "one native voxel of open space must pass the camera");
    }
    require(fly(0.0625, 1, nullptr).status == CollisionStatus::unavailable,
            "a missing native aperture was interpreted as empty");
    require(fly(1.5, 1, nullptr).status == CollisionStatus::clear, "distant S01 vacuum required local Jolt");
    require(fly(0.75, 1, &terrain).status == CollisionStatus::hit, "flight crossed a subvoxel S01 sheet");
    // The projected wall protrudes to Y=0.125. The S01 side starts at 0.171875 m.
    require(fly(0.109375, 1, &terrain).status == CollisionStatus::hit,
            "the eye clipped a native lip despite a clear physical center ray");
    // A 5 mm step approaches the middle of a native edge. The sphere reaches neither adjacent face interior.
    const camera::FlightState nearLip{{site - 0.030, 0.109375, 0.0625}, {0, 1, 0}, {1, 0, 0}};
    const camera::FlightMotion creep{.outward = 1, .elapsedSeconds = 0.005};
    const auto slow = checked(voxelView::moveFlight(nearLip, snapshot, creep, &terrain));
    const auto edgeDistance =
        std::hypot(slow.flight.eyeMeters.coordinateX - site, 0.125 - slow.flight.eyeMeters.coordinateY);
    require(slow.status == CollisionStatus::hit && edgeDistance >= 0.03125,
            std::format("after 5 mm step toward native edge, clearance {} m, required 0.03125 m", edgeDistance));
    // Both endpoints are 31.333 mm from that edge. The midpoint is only 31.113 mm away.
    const camera::FlightState grazing{{site - 0.024625, 0.125 - 0.019375, 0.0625}, {0, 1, 0}, {1, 0, 0}};
    const camera::FlightMotion across{.right = -1, .outward = 1, .elapsedSeconds = 0.00525 * std::numbers::sqrt2};
    const auto clipped = checked(voxelView::moveFlight(grazing, snapshot, across, &terrain));
    require(clipped.status == CollisionStatus::hit && clipped.flight.eyeMeters == grazing.eyeMeters,
            "a 7.425 mm chord clipped the middle of a native edge between two clear endpoints");
}

void checkHiddenLip(const terrainStream::TerrainStream::Snapshot& snapshot) {
    // A voxel ahead selects a window ending at X = site.
    // Behind it the native edge at Y = 0.125 m protrudes 46.875 mm beyond the S01 side.
    bool crossed = true;
    for (const auto& [gap, lateral] :
         {std::pair{0.0234375, 1.5}, std::pair{0.0390625, 0.0625}, std::pair{0.0390625, 1.0390625},
          std::pair{0.0234375, 0.0625}, std::pair{0.0234375, 0.109375}}) {
        terrainStream::TerrainStream stream;
        const camera::FlightState pose{{site - gap, lateral, 0.0625}, {0, 1, 0}, {1, 0, 0}, -std::numbers::pi / 2};
        const auto view = checked(camera::projectFlight(pose, planetRun::describeRevision(*snapshot), {0, 0, 96, 60}));
        const auto frame = receive(stream, snapshot, view);
        const auto still = checked(voxelView::moveFlight(pose, *snapshot, {}, frame.get()));
        const auto eye = pose.eyeMeters;
        const bool covered = frame->nativeFrame && frame->nativeFrame->collision &&
                             frame->nativeFrame->collision->coversSweep(eye, eye, flightClearance::eyeRadiusMeters);
        if (lateral == 1.5) {
            require(!covered && frame->nativeRegions.size() == 27 && still.status == CollisionStatus::clear,
                    "an empty eye far from the hidden lip displaced the visible window");
            continue;
        }
        const auto expected = lateral == 0.109375 ? CollisionStatus::hit : CollisionStatus::clear;
        require(still.status == expected && covered && frame->nativeRegions.size() == 27,
                std::format("eye {} m before window end at Y={} m, covered {}, expected {}, got {}", gap, lateral,
                            covered, static_cast<int>(expected), static_cast<int>(still.status)));
        if (gap == 0.0390625) {
            // The stationary sphere fits, but its first 1/64 m step leaves the upper half-open edge.
            // The diagonal also enters the wider S01 probe from 0.1640625 m beside the thin sheet.
            const camera::FlightMotion enter{.right = lateral > 1 ? -1. : 0., .outward = 1, .elapsedSeconds = 0.25};
            const auto across = checked(voxelView::moveFlight(pose, *snapshot, enter, frame.get()));
            const auto destination = checked(camera::moveFlight(pose, {}, enter));
            std::printf("S10f | eye %.7f m before upper edge, Y %.7f m | moved X %.9f m, expected %.9f m\n", gap,
                        lateral, across.flight.eyeMeters.coordinateX - eye.coordinateX,
                        destination.eyeMeters.coordinateX - eye.coordinateX);
            crossed &= across.status == CollisionStatus::clear && across.flight == destination;
            require(receive(stream, snapshot, view) == frame, "stationary eye replaced its settled window");
        } else if (expected == CollisionStatus::clear) {
            const camera::FlightMotion leave{.outward = -1, .elapsedSeconds = 0.25};
            const auto away = checked(voxelView::moveFlight(pose, *snapshot, leave, frame.get()));
            require(away.status == CollisionStatus::clear && away.flight.eyeMeters.coordinateX < site - 0.25,
                    "an unseen lip trapped a free eye moving away");
        }
    }
    require(crossed, "a clear eye could not cross the upper window edge");
}

void checkTargets(const terrainStream::TerrainStream::Snapshot& snapshot) {
    const camera::FlightState start{{site - 2, 0.25, 0}, {0, 1, 0}, {1, 0, 0}, 0, 8};
    const auto aim = [&](Vector3Double origin, Vector3Double direction, double limit = 16'000'000) {
        return voxelView::findFlightTarget(*snapshot, {origin, {}, direction, limit}, start);
    };
    require(!aim(start.eyeMeters, {-1, 0, 0}) && !aim(start.eyeMeters, {1, 0, 0}, 1),
            "sky or a crossing beyond the ray limit produced a destination");
    require(!aim({site + 0.140625, 0.25, 0}, {1, 0, 0}), "the eye overlaps the back of the first layer");
    terrainStream::TerrainStream stream;
    for (const auto direction : {Vector3Double{1, 0, 0}, Vector3Double{-1, 0, 0}, Vector3Double{0, 0, 1}}) {
        const Vector3Double face{site + (direction.coordinateX > 0   ? 0
                                         : direction.coordinateX < 0 ? 0.625
                                                                     : 0.0625),
                                 0.25, direction.coordinateZ > 0 ? -0.375 : 0.};
        const auto target =
            checked(aim(world::subtractVectors(face, world::scaleVector(direction, 8'388'608)), direction));
        const auto eye = world::subtractVectors(face, world::scaleVector(direction, 1.5));
        require(target.crossing.entering && target.crossing.positionMeters == face && target.flight.eyeMeters == eye &&
                    target.flight.speedMetersPerSecond == 8,
                "far target changed the first surface, the side of approach or flight speed");
        const auto view = checked(camera::projectFlight(target.flight, target.revision, {0, 0, 96, 60}));
        const auto frame = receive(stream, snapshot, view);
        require(voxelView::checkFlightTarget(*snapshot, *frame, target) == CollisionStatus::clear,
                "the selected side or underside is not reachable");
        const auto end = world::addVectors(face, world::scaleVector(direction, 0.0625));
        const auto contact = frame->nativeFrame->collision->castRay(eye, end).contact;
        require(contact && !contact->hasVerifiedSupport && contact->positionMeters == face &&
                    snapshot->material.at(target.crossing.point).components.front().solidMassKilograms == 0,
                "the hot target did not match the unsupported native face");
        auto rebased = *frame;
        rebased.view = checked(camera::projectFlight(target.flight, target.revision, view.viewport, face));
        require(voxelView::checkFlightTarget(*snapshot, rebased, target) == CollisionStatus::clear,
                "rebasing the projection changed the target");
        rebased.nativeFrame.reset();
        require(voxelView::checkFlightTarget(*snapshot, rebased, target) == CollisionStatus::unavailable,
                "an incomplete target was accepted without collision");
        if (direction.coordinateX > 0) {
            checkPassage(*snapshot, *frame);
            checkDescent(*snapshot, *frame);
            auto behind = target;
            behind.crossing.positionMeters.coordinateX += 0.5;
            require(voxelView::checkFlightTarget(*snapshot, *frame, behind) == CollisionStatus::hit,
                    "an occluded second layer was accepted");
            auto unrelated = target;
            ++unrelated.crossing.point;
            require(voxelView::checkFlightTarget(*snapshot, *frame, unrelated) == CollisionStatus::hit,
                    "another S01 owner supplied the selected interface");
            auto stale = target;
            ++stale.revision.revision;
            require(voxelView::checkFlightTarget(*snapshot, *frame, stale) == CollisionStatus::unavailable,
                    "arrival accepted a stale revision");
        }
    }
}
} // namespace

void checkFlightSafety() {
    ControlPoints points;
    addBox(points, {site - 2.25, 0, 0}, {site - 2.125, 0.125, 0.125});
    addBox(points, {site, -0.5, -0.375}, {site + 0.125, 0, 0.375});
    addBox(points, {site, 0.171875, -0.375}, {site + 0.125, 0.5, 0.375});
    addBox(points, {site + 0.5, 0.171875, -0.375}, {site + 0.625, 0.5, 0.375});
    addBox(points, {site, 0.625, -0.25}, {site + 0.03125, 0.875, 0.25});
    const auto snapshot = streamSnapshot(terrainChecks::makeSource(std::move(points), 1, 3000), 520);
    checkTargets(snapshot);
    checkHiddenLip(snapshot);
    checkArc();
}
} // namespace derivean::engine::test::voxelControl
