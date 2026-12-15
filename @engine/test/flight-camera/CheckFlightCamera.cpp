#include "flight-camera/CheckFlightCamera.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "planet-run/RunExpectations.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cstdio>
#include <glm/gtc/matrix_transform.hpp>
#include <numbers>

namespace derivean::engine::test {
namespace {
using namespace camera;
using planetChecks::checked;
using world::Vector3Double;
constexpr double radiusMeters = 6'371'000.125;
constexpr Vector3Double centerMeters{-1.25, 2.5, 0.125};
constexpr FlightState start{{radiusMeters - 1.25, 2.5, 0.125}, {0, 1, 0}, {1, 0, 0}, 0, 1'048'576};

planetRun::Revision sampleRevision() {
    return {17, 23, {simulation::time::TimeMode::DayTime, 16, 16, {129, 128}}};
}

double difference(Vector3Double first, Vector3Double second) {
    return world::computeVectorLength(world::subtractVectors(first, second));
}

void checkRoute() {
    // On the +X meridian travel due +Z. One full meridian has two pole crossings.
    constexpr unsigned steps = 4096;
    constexpr double turn = 2 * std::numbers::pi;
    constexpr double interval = radiusMeters * turn / (steps * start.speedMetersPerSecond);
    auto state = start;
    double positionErrorMeters = 0;
    double directionError = 0;
    for (unsigned step = 1; step <= steps; ++step) {
        state = checked(moveFlight(state, centerMeters, {.forward = 1, .elapsedSeconds = interval}));
        const double angle = turn * step / steps;
        const Vector3Double radius{radiusMeters * std::cos(angle), 0, radiusMeters * std::sin(angle)};
        const auto expected = world::addVectors(centerMeters, radius);
        positionErrorMeters = std::max(positionErrorMeters, difference(state.eyeMeters, expected));
        directionError =
            std::max(directionError, difference(flightForward(state), {-std::sin(angle), 0, std::cos(angle)}));
        require(state.right == start.right, "roll or heading flip on the polar meridian");
    }
    // A conservative 16 binary64 roundoffs per step at the fixture radius. Also require subpixel accuracy.
    constexpr double accumulatedRoundoff = 16 * steps * std::numeric_limits<double>::epsilon();
    const double pixelMeters =
        2 * voxelGrid::VoxelEdgeMeters * std::tan(0.5 * CameraState{}.verticalFieldOfViewRadians) / 2160;
    compare(positionErrorMeters, 0, "polar route position [m]",
            std::min(radiusMeters * accumulatedRoundoff, pixelMeters / 4));
    compare(directionError, 0, "polar route direction [unit chord]", accumulatedRoundoff);
    std::printf("Flight | %u polar steps, maximum position %.9g m, direction %.9g, quarter pixel %.9g m\n", steps,
                positionErrorMeters, directionError, pixelMeters / 4);
}

void checkVerticalEntry() {
    // At exact nadir the signed horizontal projection on this oblique axis rounds below zero.
    constexpr Vector3Double offset{4'211'235.5, -2'384'211.43, 3'641'414};
    auto site = checked(voxelView::makeView(world::addVectors(centerMeters, offset), offset));
    site.azimuthRadians = 0.72;
    for (double elevation : {std::numbers::pi / 2, -std::numbers::pi / 2}) {
        site.elevationRadians = elevation;
        const auto basis = checked(voxelView::project(site, 1, 1));
        const auto state = checked(beginFlight(site, centerMeters));
        const auto view = checked(projectFlight(state, sampleRevision(), {0, 0, 721, 1063}));
        const auto ray = checked(pixelRay(view, 360, 531));
        require(state.pitchRadians == -elevation && state.right == basis.right,
                "vertical flight lost the site heading");
        compare(difference(ray.direction, world::scaleVector(basis.towardCamera, -1)), 0,
                "vertical center pixel [unit chord]", 2e-15);
        const auto point =
            world::addVectors(ray.originMeters, world::scaleVector(ray.direction, 1.5 - view.nearMeters));
        compare(difference(point, site.surfaceMeters), 0, "vertical center pixel [m]", 2e-9);
    }
}

void checkTurningStrafe() {
    // After yaw the radius and right axis rotate together. The forward axis is normal to their plane.
    constexpr double yaw = 0.73;
    constexpr double arc = 1.21;
    const auto moved = checked(moveFlight(
        start, centerMeters,
        {.turnRightRadians = yaw, .right = 1, .elapsedSeconds = radiusMeters * arc / start.speedMetersPerSecond}));
    const Vector3Double right{-std::sin(arc), std::cos(arc) * std::cos(yaw), -std::cos(arc) * std::sin(yaw)};
    const Vector3Double outward{std::cos(arc), std::sin(arc) * std::cos(yaw), -std::sin(arc) * std::sin(yaw)};
    compare(difference(moved.right, right), 0, "transported strafe axis [unit chord]", 2e-15);
    compare(difference(moved.outward, outward), 0, "strafe local vertical [unit chord]", 2e-15);
    compare(difference(flightForward(moved), {0, std::sin(yaw), std::cos(yaw)}), 0,
            "heading after a turning strafe [unit chord]", 2e-15);
}

void checkRepeatedLook() {
    const auto outward = world::normalizeVector({15.3, -4.7, 9.3});
    const auto right = world::normalizeVector(world::computeCrossProduct(outward, {0, 1, 0}));
    FlightState state{world::scaleVector(outward, radiusMeters), right, outward};
    constexpr unsigned turns = 100'000;
    constexpr double turnRadians = 0.001;
    for (unsigned index = 0; index < turns; ++index) {
        state = checked(moveFlight(state, {}, {.turnRightRadians = turnRadians}));
    }
    const auto expected = world::addVectors(
        world::scaleVector(right, std::cos(turns * turnRadians)),
        world::scaleVector(world::computeCrossProduct(outward, right), -std::sin(turns * turnRadians)));
    compare(difference(state.right, expected), 0, "repeated yaw [unit chord]",
            16 * turns * std::numeric_limits<double>::epsilon());
    require(!moveFlight(state, {}, {.outward = 1, .elapsedSeconds = 1e40}), "accepted an unresolved eye position");
}

void checkControls() {
    const auto site = checked(voxelView::makeView({0, 0, radiusMeters}, {0, 0, 1}));
    const auto initial = checked(beginFlight(site, {}));
    const auto anchor = world::addVectors(initial.eyeMeters, world::scaleVector(flightForward(initial), 1.5));
    compare(difference(anchor, site.surfaceMeters), 0, "selected surface at flight entry [m]", 2e-9);
    const auto down = checked(moveFlight(initial, {}, {.lookUpRadians = -4, .speedDoublings = -100}));
    require(flightState(checked(projectFlight(down, sampleRevision(), {0, 0, 1280, 720}))) == down,
            "lost nadir heading on return");
    const auto closer = checked(moveFlight(down, {}, {.forward = 1, .elapsedSeconds = 1}));
    compare(difference(closer.eyeMeters, down.eyeMeters), voxelGrid::VoxelEdgeMeters / 8, "fine descent [m]", 2e-9);
    const auto raised = checked(moveFlight(closer, {}, {.speedDoublings = 100, .outward = 1, .elapsedSeconds = 1}));
    compare(difference(raised.eyeMeters, closer.eyeMeters), maximumFlightSpeedMetersPerSecond, "ascent [m]", 2e-9);
    const auto turned = checked(moveFlight(start, centerMeters, {.turnRightRadians = std::numbers::pi / 2}));
    compare(difference(flightForward(turned), start.right), 0, "right turn", 2e-15);
    const auto sideways = checked(moveFlight(start, centerMeters, {.right = 1, .elapsedSeconds = 1}));
    const auto ahead = checked(moveFlight(turned, centerMeters, {.forward = 1, .elapsedSeconds = 1}));
    compare(difference(sideways.eyeMeters, ahead.eyeMeters), 0, "strafe vs turn [m]", 2e-9);
    const auto reversed = checked(moveFlight(ahead, centerMeters, {.forward = -1, .elapsedSeconds = 1}));
    compare(difference(reversed.eyeMeters, start.eyeMeters), 0, "reverse [m]", 4e-9);
    const auto climbing = checked(moveFlight(start, centerMeters, {.forward = 1, .outward = 1, .elapsedSeconds = 3}));
    // For equal horizontal and radial speeds the radius grows by exp(angle).
    const auto relative = world::subtractVectors(climbing.eyeMeters, centerMeters);
    const double angle = std::atan2(relative.coordinateZ, relative.coordinateX);
    compare(world::computeVectorLength(relative), radiusMeters * std::exp(angle), "constant climb [m]", 8e-9);
    compare(world::computeVectorLength(relative), radiusMeters + 3 * start.speedMetersPerSecond / std::numbers::sqrt2,
            "diagonal speed limit [m]", 8e-9);
    const double invalid = std::numeric_limits<double>::quiet_NaN();
    require(!moveFlight(start, centerMeters, {.elapsedSeconds = -1}) &&
                !moveFlight(start, centerMeters, {.lookUpRadians = invalid}) &&
                !moveFlight(start, centerMeters, {.outward = -1, .elapsedSeconds = 7}) &&
                !moveFlight(start, start.eyeMeters, {}) && !projectFlight(start, sampleRevision(), {0, 0, 0, 1}),
            "invalid motion, missing radial direction or empty viewport accepted");
}

glm::vec3 narrow(Vector3Double vector) {
    return {float(vector.coordinateX), float(vector.coordinateY), float(vector.coordinateZ)};
}

void checkPixels(FlightViewport viewport) {
    const auto state = checked(moveFlight(
        start, centerMeters,
        {.turnRightRadians = 0.9, .lookUpRadians = -0.5, .forward = 1, .right = -0.4, .elapsedSeconds = 2.125}));
    const auto view = checked(projectFlight(state, sampleRevision(), viewport));
    const auto shifted =
        checked(projectFlight(state, sampleRevision(), viewport, world::addVectors(view.originMeters, {-1, 2, 4})));
    const auto width = viewport.widthPixels;
    const auto height = viewport.heightPixels;
    const auto center = checked(cameraRay(view, 0.5, 0.5));
    require(view.revision == sampleRevision() && flightState(view) == state && view.viewport == viewport &&
                !pixelRay(view, width, 0) && !pixelRay(view, 0, height) && !cameraRay(view, 0.5, -0.01) &&
                !clipPosition(view, view.eyeMeters),
            "lost clock, viewport or ray limits");
    compare(difference(center.direction, view.forward), 0, "optical axis", 1e-15);
    const auto eye = narrow(world::subtractVectors(view.eyeMeters, view.originMeters));
    const auto matrix = computeReversedZProjectionMatrix(CameraState{}.verticalFieldOfViewRadians,
                                                         float(width) / height, view.nearMeters, view.farMeters) *
                        glm::lookAt(eye, eye + narrow(view.forward), narrow(view.up));
    double maximumPixelError = 0;
    double maximumMatrixError = 0;
    for (const auto column : {0U, width / 2, width - 1}) {
        for (const auto row : {0U, height / 2, height - 1}) {
            const auto ray = checked(pixelRay(view, column, row));
            const auto rebased = checked(pixelRay(shifted, column, row));
            require(ray.originMeters == rebased.originMeters && ray.direction == rebased.direction,
                    "working origin changed a planetary ray");
            const auto point =
                world::addVectors(view.eyeMeters, world::scaleVector(ray.direction, voxelGrid::VoxelEdgeMeters));
            const auto clip = clipPosition(view, point);
            require(clip.has_value(), "point on pixel ray was not projectable");
            const auto errorPixels = [&](double horizontal, double vertical) {
                return std::hypot((horizontal + 1) * width / 2 - (column + 0.5),
                                  (1 - vertical) * height / 2 - (row + 0.5));
            };
            maximumPixelError = std::max(maximumPixelError, errorPixels(clip->coordinateX, clip->coordinateY));
            const auto vertex = matrix * glm::vec4(narrow(world::subtractVectors(point, view.originMeters)), 1);
            maximumMatrixError = std::max(maximumMatrixError, errorPixels(vertex.x / vertex.w, vertex.y / vertex.w));
            const auto farPoint =
                world::addVectors(ray.originMeters, world::scaleVector(ray.direction, ray.maximumDistanceMeters));
            compare(clipPosition(view, ray.originMeters).value().coordinateZ, 1, "near depth", 1e-7);
            compare(clipPosition(view, farPoint).value().coordinateZ, 0, "far depth", 1e-24);
        }
    }
    compare(maximumPixelError, 0, "one voxel round trip [pixels]", 0.0001);
    compare(maximumMatrixError, 0, "binary32 view matrix [pixels]", 0.05);
    std::printf("Flight | %u x %u, maximum error double %.9g px, binary32 matrix %.9g px\n", width, height,
                maximumPixelError, maximumMatrixError);
}

void checkDepth() {
    const auto view = checked(projectFlight(start, sampleRevision(), {0, 0, 3840, 2160}));
    // One binary32 depth increment at a voxel edge, a near horizon, and orbital distances.
    for (const double distance : {0.125, 4'500., 6'371'000., 50'000'000.}) {
        const auto point = world::addVectors(start.eyeMeters, {0, 0, distance});
        const float depth = static_cast<float>(clipPosition(view, point).value().coordinateZ);
        const auto invert = [&](double value) {
            return 1 / (value / view.nearMeters + (1 - value) / view.farMeters);
        };
        const double increment = invert(depth) - invert(std::nextafter(depth, 1.f));
        const double pixel = 2 * distance * view.tangentHalfVertical / view.viewport.heightPixels;
        compare(increment, 0, "reversed depth increment [m]", pixel / 4096);
        std::printf("Flight | distance %.9g m, depth increment %.9g m, pixel %.9g m\n", distance, increment, pixel);
    }
}
} // namespace

bool checkFlightCamera() {
    try {
        checkRoute();
        checkVerticalEntry();
        checkFlightHorizon();
        checkTurningStrafe();
        checkRepeatedLook();
        checkControls();
        checkPixels({37, 64, 1440, 724});
        checkPixels({0, 128, 2880, 1448});
        checkPixels({0, 0, 3840, 2160});
        checkPixels({11, 53, 721, 1063});
        checkDepth();
        return true;
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "Flight camera FAIL | %s\n", failure.what());
        return false;
    }
}
} // namespace derivean::engine::test
