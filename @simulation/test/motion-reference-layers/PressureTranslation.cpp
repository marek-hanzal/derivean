#include "PressureTranslation.hpp"
#include "LayerChecks.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "planet-motion-stage/fn/StepResolution.hpp"
#include "planet-motion-step/fn/PredictMiddle.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/MotionLayout.hpp"

namespace derivean::simulation::test::motionReference::layers {
namespace {
world::MaterialVolume simplex(double first, double other) {
    return {{{{first, first, first}, {other, first, first}, {first, other, first}, {first, first, other}}}};
}

void checkDifferentSpeed(const world::MatterView& start, const motion::MotionResult& step, double speed) {
    auto initial = checked(motion::evaluateStage(start, recoverReferenceGas, {}), "translation start");
    auto end = checked(motion::evaluateStage(step.matter, recoverReferenceGas, {}), "translation end");
    const auto volumes = checked(motion::predictorVolumes(initial, 0.5, {}), "translation predictor");
    const auto middle =
        checked(motion::predictMiddle(initial, 475, 1., volumes, recoverReferenceGas, {}), "translation midpoint");
    const double different = std::nextafter(speed, -std::numeric_limits<double>::infinity());
    const double origin = start->fields->extents.front().cornersMeters[1].coordinateX;
    compare(origin + different, origin + speed, 0, "same rounded endpoint after velocity change (m)");
    const auto requireRetry = [&](std::string_view message) {
        const auto estimate = checked(motion::motionError(initial, middle, end, 1., step.report.work,
                                                          motion::MotionLimits{}.maximumRelativeError),
                                      "translation controls");
        require(estimate.second == 0 && std::isinf(estimate.first), message);
    };
    initial.mesh.velocities[0][1].coordinateX = different;
    end.mesh.velocities[0][1].coordinateX = different;
    requireRetry("unequal velocities passed the translation check");
    initial.mesh.velocities[0].fill({different, speed, speed});
    end.mesh.velocities[0] = initial.mesh.velocities[0];
    requireRetry("uniform velocity incompatible with stored corners passed the translation check");
}

void checkTranslation(double first, double other, double speed, bool perturb = false) {
    // The remote gas supplies a resolved exchange while the translating gas keeps its binary64 velocity.
    const double momentum = speed * 0x1p-30;
    const world::MaterialPointInput moving{
        simplex(first, other), {{0, 0x1p-30}}, 0x1p-100, {momentum, momentum, momentum}};
    const world::MaterialPointInput remote{simplex(1024, 1025), {{0, 0x1p-10}}, 0x1p-34, {}};
    const auto layout = checked(motion::motionLayout(std::array{moving.extent, remote.extent}), "translation layout");
    const auto start = checked(world::makeMatterView(std::array{moving, remote}, 474, layout), "translation setup");
    const auto step = checked(motion::advanceMotion(start, 475, 1., recoverReferenceGas, {}, {.maximumSubsteps = 1}),
                              "one second translation");
    compare(step.report.work.front().pressureWorkJoules, 0, 0, "translation work (J)");
    const auto expected = simplex(first + speed, other + speed);
    for (std::size_t corner = 0; corner < 4; ++corner) {
        compare(step.matter->fields->extents.front().cornersMeters[corner], expected.cornersMeters[corner], 0,
                "translated corner (m)");
    }
    if (perturb) {
        checkDifferentSpeed(start, step, speed);
    }
}
} // namespace

void checkPressureTranslation() {
    constexpr double first = 2 - 0x1p-52;
    constexpr double second = 1.25 + 7 * 0x1p-52;
    constexpr double third = 1 + 5 * 0x1p-52;
    checkTranslation(first, 1 - 3 * 0x1p-53, -first);
    checkTranslation(second, -1.25, -second, true);
    checkTranslation(third, -1 - 2 * 0x1p-52, -third);
    checkTranslation(1.5 + 2 * 0x1p-52, -3.5 - 6 * 0x1p-51, 1 + 0x1p-52);
}
} // namespace derivean::simulation::test::motionReference::layers
