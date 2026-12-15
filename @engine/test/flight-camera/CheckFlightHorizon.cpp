#include "camera/fn/FlightHorizon.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "flight-camera/CheckFlightCamera.hpp"
#include "planet-run/RunExpectations.hpp"
#include "voxel-control/ControlMatter.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <numbers>

namespace derivean::engine::test {
namespace {
using namespace camera;
using planetChecks::checked;
using world::Vector3Double;
constexpr Vector3Double normal{0, 0, 1};

FlightState enterPlane(double sizeMeters, double centerOffsetMeters, double lateralMeters, double forwardMeters) {
    // The top face has normal +Z and its centroid lies directly above the specified offset.
    const auto point = [&](double lateral, double forward) -> Vector3Double {
        return {centerOffsetMeters + lateral, forward, 6'000'000};
    };
    const world::MaterialVolume extent{{point(-sizeMeters, -sizeMeters),
                                        point(sizeMeters, -sizeMeters),
                                        point(0, 2 * sizeMeters),
                                        {centerOffsetMeters, 0, 6'000'000 - sizeMeters}}};
    const std::array points{voxelControl::uniformMatter(extent, 0)};
    const auto matter = checked(world::makeMatterView(points, 1, {{{-8e6, -8e6, -8e6}, {8e6, 8e6, 8e6}}, 4e6, 64}));
    const auto site = point(lateralMeters, forwardMeters);
    auto state = checked(beginFlight(checked(voxelView::makeView(site, site)), {}));
    state.horizon = checked(entryHorizon(matter, {}, site, state));
    state.pitchRadians = 0;
    return state;
}

void checkTravel(const FlightState& state) {
    const auto view = checked(projectFlight(state, {}, {0, 0, 3456, 1752}));
    require(flightState(view) == state && world::computeVectorLength(world::subtractVectors(view.up, normal)) < 2e-15,
            "Missing local plane or lost the transported heading");
    const auto travel = [&](FlightMotion motion, Vector3Double expected) {
        motion.elapsedSeconds = 0.1;
        const auto moved = checked(moveFlight(state, {}, motion));
        const auto displacement = world::subtractVectors(moved.eyeMeters, state.eyeMeters);
        // At radius 6000 km the 0.1 m arc departs from its initial tangent by less than 1 nm.
        // Allow another seven binary64 coordinate spacings for subtraction and reconstruction.
        const auto error = world::subtractVectors(displacement, world::scaleVector(expected, 0.1));
        compare(world::computeVectorLength(error), 0, "oriented flight travel [m]", 8e-9);
    };
    travel({.forward = 1}, view.forward);
    travel({.right = 1}, view.right);
    travel({.lookUpRadians = -std::numbers::pi, .forward = 1, .outward = 1}, {});
    travel({.outward = 1}, normal);
    travel({.outward = -1}, world::scaleVector(normal, -1));
    travel({.forward = 1, .right = 1, .outward = 1},
           world::normalizeVector(world::addVectors(world::addVectors(view.forward, view.right), normal)));
}

void checkAscent(const FlightState& state) {
    const auto range = state.horizon->rangeMeters;
    constexpr unsigned intervals = 128;
    const auto difference = [](Vector3Double first, Vector3Double second) {
        return world::computeVectorLength(world::subtractVectors(first, second));
    };
    const double fullDifference = difference(normal, state.outward);
    auto previous = normal;
    auto current = state;
    for (unsigned index = 0; index <= intervals; ++index) {
        const FlightMotion climb{.outward = 1, .elapsedSeconds = range / intervals};
        const auto [tangent, radial] = flightAxes(current, climb);
        const auto direction = world::addVectors(tangent, world::scaleVector(current.outward, radial));
        compare(difference(direction, previous), 0, "climb along local up [unit chord]", 2e-15);
        const auto moved = checked(moveFlight(current, {}, climb));
        const auto view = checked(projectFlight(moved, {}, {0, 0, 1440, 900}));
        // The cubic's maximum derivative is 1.5 over 15/16 of the range. Normalization here costs <1%.
        require(flightState(view) == moved && difference(view.up, previous) <= 2 * fullDifference / intervals &&
                    difference(view.up, moved.outward) <= difference(previous, current.outward) + 2e-15,
                "The local horizon jumped or reversed while climbing");
        previous = view.up;
        current = moved;
    }
    compare(difference(previous, current.outward), 0, "radial horizon at departure [unit chord]", 2e-15);
}
} // namespace

void checkFlightHorizon() {
    require(!enterPlane(2, 0, 0, 0).horizon && !enterPlane(1e6, 0, 0, -999'999).horizon &&
                !enterPlane(1e6, 1e6, 0, 0).horizon,
            "A small ledge, a nearby ridge or an inclined face replaced the radial horizon");
    const auto state = enterPlane(1e6, 0, 250'000, 200'000);
    require(state.horizon && state.horizon->normal == normal, "A broad horizontal plane was ignored");
    checkTravel(state);
    checkAscent(state);
}
} // namespace derivean::engine::test
