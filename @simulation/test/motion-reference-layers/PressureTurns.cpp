#include "PressureTurns.hpp"
#include "LayerChecks.hpp"
#include "planet-motion-stage/fn/EvaluateStage.hpp"
#include "planet-motion/schema/MotionLimits.hpp"
#include <algorithm>
#include <array>

namespace derivean::simulation::test::motionReference::layers {
namespace {
constexpr std::array axes{&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ};

void checkFirstStroke(const motion::MotionStage& start, bool compression) {
    auto end = start;
    std::array<motion::MotionWork, 1> work{};
    const auto full = checked(estimateDrift(start, end, 1.e-6, work), "resolvable turning point");
    require(std::isinf(full.first), "accepted cancelling strokes");
    const auto half = checked(estimateDrift(start, end, 5.e-7, work), "first half of resolved turn");
    const double heating = work[0].pressureWorkJoules;
    require(half.first <= motion::MotionLimits{}.maximumRelativeError && (compression ? heating > 0 : heating < 0),
            "lost a resolved first stroke");
}

void checkResolvableTurn(double initialSpeed, double acceleration) {
    for (auto corner : {0, 1}) {
        auto start = prescribedStage({1.e6, 1.e6, 1.e6});
        start.mesh.velocities[0][corner].coordinateX = initialSpeed;
        start.forces.accelerationMetersPerSecondSquared[0][corner].coordinateX = acceleration;
        checkFirstStroke(start, corner == 1);
    }
}

void checkUnresolvedTurn(double transverseOffset, double transverseSpeed) {
    auto start = prescribedStage({1.e6, transverseOffset, transverseOffset});
    start.mesh.velocities[0][0].coordinateY = transverseSpeed;
    start.mesh.velocities.front()[1].coordinateX = -1.e-16;
    start.forces.accelerationMetersPerSecondSquared.front()[1].coordinateX = 0.01;
    auto end = start;
    std::array<motion::MotionWork, 1> work{};
    const auto result = estimateDrift(start, end, 1.e-6, work);
    require(end.mesh.velocities.front()[1].coordinateX > 0 && work[0].pressureWorkJoules < 0 && !result &&
                result.error().coordinateLimit && !result.error().retrySeconds && result.error().point == 0 &&
                result.error().elapsedSeconds == 1.e-6,
            "a turn below coordinate resolution requested a shorter step");
}

void checkOpposingAxes() {
    auto start = prescribedStage({1.e6, 1.e6, 0});
    start.mesh.velocities[0].fill({0, 0, 1.e-18});
    start.mesh.velocities[0][1].coordinateX = -1.e-16;
    start.forces.accelerationMetersPerSecondSquared[0][2].coordinateY = 0.01;
    auto end = start;
    std::array<motion::MotionWork, 1> work{};
    const auto small = estimateDrift(start, end, 1.e-6, work);
    require(!small && small.error().coordinateLimit && small.error().point == 0 && !small.error().retrySeconds,
            "a uniform Z velocity hid an unresolved volume reversal in X and Y");

    start.mesh.velocities[0][1].coordinateX = -1.e-3;
    start.forces.accelerationMetersPerSecondSquared[0][2].coordinateY = 2000.1;
    checkFirstStroke(start, true);
}

void checkBothStrokes(const motion::MotionStage& start) {
    auto end = start;
    std::array<motion::MotionWork, 1> work{};
    const auto full = checked(estimateDrift(start, end, 1.e-6, work), "volume reversal after an early Y turn");
    require(std::isinf(full.first), "early Y turn hid the resolved volume reversal");
    const auto first = checked(estimateDrift(start, end, 5.e-7, work), "compression before volume reversal");
    require(first.first <= motion::MotionLimits{}.maximumRelativeError && work[0].pressureWorkJoules > 0,
            "lost compression after an early Y turn");
    auto middle =
        checked(motion::evaluateStage(end.matter, motion::recoverMotionMaterial, {}), "restart after compression");
    middle.forces.accelerationMetersPerSecondSquared = start.forces.accelerationMetersPerSecondSquared;
    end = middle;
    const auto last = checked(estimateDrift(middle, end, 5.e-7, work), "expansion after volume reversal");
    require(last.first <= motion::MotionLimits{}.maximumRelativeError && work[0].pressureWorkJoules < 0,
            "lost expansion after an early Y turn");
}

void checkEarlyRelativeTurn() {
    auto start = prescribedStage({1.e6, 1.e6, 1.e6});
    auto& velocity = start.mesh.velocities[0];
    auto& acceleration = start.forces.accelerationMetersPerSecondSquared[0][2].coordinateY;
    velocity[1].coordinateX = -1.e-3;
    velocity[2].coordinateY = -1.e-8;
    acceleration = 2000.1;
    checkBothStrokes(start);

    // Y returns to its starting coordinate at the volume turn, then moves four spacings.
    velocity[1].coordinateX = velocity[2].coordinateY = -4.5e-4;
    acceleration = 1800.1;
    checkBothStrokes(start);

    velocity[1].coordinateX /= 16;
    velocity[2].coordinateY /= 16;
    acceleration /= 16;
    auto end = start;
    std::array<motion::MotionWork, 1> work{};
    const auto unresolved = estimateDrift(start, end, 1.e-6, work);
    require(!unresolved && unresolved.error().coordinateLimit && !unresolved.error().retrySeconds &&
                work[0].pressureWorkJoules < 0 &&
                end.matter->fields->extents.front().cornersMeters ==
                    start.matter->fields->extents.front().cornersMeters,
            "an invisible return stroke triggered subdivision");
}

void checkCombinedTurns(const std::array<std::size_t, 3>& order, bool shifted, double acceleration) {
    const auto [first, second, third] = order;
    Vector3Double origin{1.e6, 1.e6, 1.e6};
    if (shifted) {
        origin.*axes[third] = 0;
    }
    auto start = prescribedStage(origin);
    auto& velocities = start.mesh.velocities.front();
    auto& accelerations = start.forces.accelerationMetersPerSecondSquared.front();
    if (shifted) {
        for (auto& velocity : velocities) {
            velocity.*axes[third] = 1.e-18;
        }
    }
    velocities[third + 1].*axes[third] = -1.e-16;
    accelerations[third + 1].*axes[third] = acceleration;

    velocities[first + 1].*axes[first] = -1.e-16;
    accelerations[second + 1].*axes[second] = 0.01;
    auto end = start;
    std::array<motion::MotionWork, 1> work{};
    const auto small = estimateDrift(start, end, 1.e-6, work);
    require(!small && small.error().coordinateLimit && !small.error().retrySeconds && small.error().point == 0 &&
                small.error().elapsedSeconds == 1.e-6,
            "unresolved strokes requested a shorter step");

    // Only the two monotone motions now resolve. The third axis still turns below one spacing.
    velocities[first + 1].*axes[first] = -1.e-3;
    accelerations[second + 1].*axes[second] = 2000.1;
    checkFirstStroke(start, true);
}

void requireCoordinateLimit(const motion::MotionStage& start, std::string_view message) {
    auto end = start;
    std::array<motion::MotionWork, 1> work{};
    const auto estimate = estimateDrift(start, end, 1.e-6, work);
    require(!estimate && estimate.error().coordinateLimit && !estimate.error().retrySeconds &&
                estimate.error().point == 0 && estimate.error().elapsedSeconds == 1.e-6 &&
                work.front().pressureWorkJoules < 0,
            message);
}

void checkDriftingOrigin() {
    auto start = prescribedStage({0, 1.e6, 1.e6});
    constexpr double drift = 1.e-10;
    start.mesh.velocities.front().fill({drift, 0, 0});
    start.mesh.velocities.front()[0].coordinateX = drift + 1.e-25;
    start.forces.accelerationMetersPerSecondSquared.front()[0].coordinateX = -1.e-5;
    requireCoordinateLimit(start, "a drift lost at the far corner exposed an unresolved relative turn");
    // Without drift only the corner at zero moves and the stored expansion agrees with the work.
    for (auto& velocity : start.mesh.velocities.front()) {
        velocity.coordinateX -= drift;
    }
    auto end = start;
    std::array<motion::MotionWork, 1> work{};
    const auto estimate = checked(estimateDrift(start, end, 1.e-6, work), "expansion at zero without drift");
    require(estimate.first <= motion::MotionLimits{}.maximumRelativeError && work[0].pressureWorkJoules < 0,
            "lost a representable expansion at zero");
}

void checkObliqueShear() {
    auto start =
        prescribedVolume({{{{1.e6, 1.e6, -1}, {1.e6 + 1, 1.e6 + 1, -1}, {1.e6, 1.e6 + 1, 0}, {1.e6 + 1, 1.e6, 1}}}});
    auto& velocities = start.mesh.velocities.front();
    auto& accelerations = start.forces.accelerationMetersPerSecondSquared.front();
    // Equal Z gradients at corners 2 and 3. Their rates cancel despite unequal coordinate spacings.
    velocities[2].coordinateZ = 1.e-18;
    velocities[3].coordinateZ = -1.e-18;
    accelerations[2].coordinateZ = -1.e-5;
    accelerations[3].coordinateZ = 1.e-5;
    velocities[1].coordinateX = -1.e-16;
    accelerations[2].coordinateY = 0.01;
    requireCoordinateLimit(start, "a cancelling shear exposed an unresolved volume turn");
    velocities[1].coordinateX = -1.e-3;
    accelerations[2].coordinateY = 2000.1;
    checkFirstStroke(start, true);
}

void checkTranslationOfTurn() {
    for (std::size_t active = 0; active < axes.size(); ++active) {
        const auto axis = axes[active];
        auto start = prescribedStage({1.e6, 1.e6, 1.e6});
        for (double speed : {0., 0.0006, 0.0007, 2000.}) {
            for (auto& vertex : start.mesh.velocities.front()) {
                vertex.*axis = speed;
            }
            start.mesh.velocities[0][active + 1].*axis = speed - 7 * 0x1p-42;
            for (double acceleration : {49., 50.}) {
                start.forces.accelerationMetersPerSecondSquared[0][active + 1].*axis = acceleration;
                requireCoordinateLimit(start, "common drift made unresolved compression visible");
            }
            start.mesh.velocities[0][active + 1].*axis = speed - 1.e-3;
            start.forces.accelerationMetersPerSecondSquared[0][active + 1].*axis = 2000.1;
            checkFirstStroke(start, true);
        }
    }
}

void checkShear(const std::array<std::size_t, 3>& order) {
    const auto [first, second, third] = order;
    Vector3Double origin{1.e6, 1.e6, 1.e6};
    origin.*axes[third] = 0;
    auto start = prescribedStage(origin);
    auto& velocities = start.mesh.velocities.front();
    auto& accelerations = start.forces.accelerationMetersPerSecondSquared.front();
    // Exactly these two corners have nonzero volume gradient on the third axis.
    velocities[0].*axes[third] = velocities[third + 1].*axes[third] = 1.e-18;
    velocities[first + 1].*axes[first] = -1.e-16;
    accelerations[second + 1].*axes[second] = 0.01;
    requireCoordinateLimit(start, "constant shear across the loaded corners hid the coordinate limit");
    velocities[first + 1].*axes[first] = -1.e-3;
    accelerations[second + 1].*axes[second] = 2000.1;
    checkFirstStroke(start, true);
}

void checkPermutations() {
    std::array<std::size_t, 3> order{0, 1, 2};
    do {
        checkShear(order);
        for (bool shifted : {false, true}) {
            for (double acceleration : {0.01, 2.e-10}) {
                checkCombinedTurns(order, shifted, acceleration);
            }
        }
    } while (std::next_permutation(order.begin(), order.end()));
}
} // namespace

void checkPressureTurns() {
    checkResolvableTurn(-1.e-3, 2000.1);
    checkResolvableTurn(-3.6e-4, 615);
    checkUnresolvedTurn(1.e6, 0);
    checkUnresolvedTurn(0, 1.e-18);
    checkOpposingAxes();
    checkEarlyRelativeTurn();
    checkPermutations();
    checkTranslationOfTurn();
    checkDriftingOrigin();
    checkObliqueShear();
}
} // namespace derivean::simulation::test::motionReference::layers
