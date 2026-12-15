#include "LayerChecks.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "planet-motion-field/fn/StoreMotion.hpp"
#include "planet-motion-stage/fn/EvaluateStage.hpp"
#include "planet-motion-stage/fn/StepResolution.hpp"
#include "planet-motion-step/fn/DisplaceMatter.hpp"
#include "planet-motion-step/fn/PressureKick.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/MotionLayout.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <span>
#include <vector>

namespace derivean::simulation::test::motionReference::layers {
namespace {
world::MaterialPointInput mixture(double offset, double length) {
    // S04 at 27.246 GPa and 3500 K. Hold the original input bits fixed across recovery changes.
    const double scale = length * length * length;
    const double mass = 722.96618139221391 * scale;
    const double outer = offset + length;
    const world::MaterialVolume extent{
        {{{offset, offset, offset}, {outer, offset, offset}, {offset, outer, offset}, {offset, offset, outer}}}};
    return {extent,
            {{thermodynamics::ironComponent, 0.3 * mass}, {thermodynamics::forsteriteComponent, 0.7 * mass}},
            2127681698.9937918 * scale,
            {}};
}

world::MatterView incomingSimplex(double offset) {
    const std::array points{mixture(offset, 1)};
    const std::array volumes{points.front().extent};
    const auto layout = checked(motion::motionLayout(volumes), "layout for pressure reversal");
    const auto base = checked(world::makeMatterView(points, 474, layout), "store pressure reversal");
    const std::array<motion::CornerVectors, 1> velocities{
        motion::CornerVectors{{{}, {-152, 0, 0}, {0, -202, 0}, {0, 0, -402}}}};
    return checked(motion::storeMotion(*base->fields, 474, volumes, velocities, {}, layout), "set incoming velocities");
}

void checkReversal() {
    const auto start = incomingSimplex(0);
    const auto& initial = *start->fields;
    const auto result = checked(motion::advanceMotion(start, 475, 2.e-6), "advance through pressure reversal");
    const auto& fields = *result.matter->fields;
    const double change =
        materialVolumeCubicMeters(fields.extents.front()) - materialVolumeCubicMeters(initial.extents.front());
    const double heating = fields.internalEnergyJoules.front() - initial.internalEnergyJoules.front();
    require(change < 0 && heating > 0 && result.report.substeps > 1,
            std::format("unresolved compression in 2 microseconds, volume change {} m^3, internal change {} J", change,
                        heating));
    // Integrate in volume, independently of the velocity work. At the final strain the
    // isentropic reference differs from this first-order estimate by under 0.001% (motion-work.md).
    const double expected = -27.246e9 * change;
    compare(heating, expected, motion::MotionLimits{}.maximumRelativeError * expected,
            "adiabatic compression through reversal (J)");
    compare(result.report.work.front().pressureWorkJoules, heating, rounding * initial.internalEnergyJoules.front(),
            "pressure work through reversal (J)");
}

void checkStationaryCorner() {
    const auto start = incomingSimplex(3'600'000);
    const auto result = checked(motion::advanceMotion(start, 475, 1.e-9), "resolved deformation at a fixed corner");
    const auto& initial = start->fields->extents.front();
    const auto& final = result.matter->fields->extents.front();
    require(final.cornersMeters.front() == initial.cornersMeters.front(),
            "expected the first corner to round in place");
    for (std::size_t corner = 1; corner < 4; ++corner) {
        require(final.cornersMeters[corner] != initial.cornersMeters[corner], "lost a moving corner");
    }
    require(materialVolumeCubicMeters(final) < materialVolumeCubicMeters(initial) &&
                result.matter->fields->internalEnergyJoules.front() > start->fields->internalEnergyJoules.front(),
            "a stationary corner suppressed compression or heating");
}

// Isolate the time error estimator. Supply the net accelerations directly, retaining S04's pressure loads.
motion::MotionStage prescribedStage(const world::MaterialPointInput& point, double neighborLength = 0) {
    std::vector points{point};
    std::vector volumes{points.front().extent};
    if (neighborLength > 0) {
        points.push_back(mixture(-64, neighborLength));
        volumes.push_back(points.back().extent);
    }
    const auto layout = checked(motion::motionLayout(volumes), "layout for pressure resolution");
    const auto matter = checked(world::makeMatterView(points, 474, layout), "store pressure resolution");
    auto stage = checked(motion::evaluateStage(matter, motion::recoverMotionMaterial, {}), "pressure stage");
    stage.forces.accelerationMetersPerSecondSquared.assign(points.size(), {});
    return stage;
}

auto estimateDrift(const motion::MotionStage& start, motion::MotionStage& end, double seconds,
                   std::span<motion::MotionWork> work) {
    auto average = start.mesh.velocities;
    auto kick = motion::pressureKick(start, start, seconds, end.mesh.velocities, average, work, {});
    require(kick.has_value(), "failed pressure kick for prescribed acceleration");
    const auto moved = checked(motion::displaceMatter(start, average, seconds), "drift for pressure resolution");
    end.matter = checked(motion::movedInventory(start, 475, moved, end.mesh.velocities, work), "store endpoint");
    return motion::motionError(start, start, end, seconds, work, motion::MotionLimits{}.maximumRelativeError);
}

void checkRoundedTranslation() {
    auto start = prescribedStage(mixture(0, 1));
    start.mesh.velocities.front().fill({0.3, 0, 0});
    for (double seconds : {1., 0x1p-20}) {
        auto end = start;
        std::array<motion::MotionWork, 1> work{};
        const auto estimate = checked(estimateDrift(start, end, seconds, work), "rounded translation");
        const auto& corners = end.matter->fields->extents.front().cornersMeters;
        const double difference = (corners[1].coordinateX - 1) - corners[0].coordinateX;
        require(difference != 0, "translation control needs unequal rounding");
        compare(work[0].pressureWorkJoules, 0, 0, "translation work (J)");
        compare(estimate.first, 0, 0, "relative error for translation");
        for (double receipt : {-1.e-8, 1.e-8}) {
            work.front().pressureWorkJoules = receipt;
            const auto conflict =
                motion::motionError(start, start, end, seconds, work, motion::MotionLimits{}.maximumRelativeError);
            require(!conflict && conflict.error().coordinateLimit, "accepted unresolved work during translation");
        }
    }
    auto end = start;
    std::array<motion::MotionWork, 1> work{};
    start.mesh.velocities[0][1].coordinateX += 0x1p-54;
    const auto rejected = estimateDrift(start, end, 0x1p-20, work);
    require(work[0].pressureWorkJoules < 0 && !rejected && rejected.error().coordinateLimit,
            "a subspacing expansion passed with a work discrepancy above 99 percent");
    start.mesh.velocities[0][1].coordinateX = 0.4;
    checked(estimateDrift(start, end, 1.e-6, work), "expansion during translation");
    require(work.front().pressureWorkJoules < 0, "missing expansion work during translation");
    work.front().pressureWorkJoules = 0;
    const auto missing =
        motion::motionError(start, start, end, 1.e-6, work, motion::MotionLimits{}.maximumRelativeError);
    require(missing && std::isinf(missing->first), "zero work passed a resolved expansion");
}

void checkCrossingOrigin(double first, double other) {
    // The remote gas supplies a resolved exchange while the translating gas keeps its binary64 velocity.
    const double momentum = -first * 0x1p-30;
    const world::MaterialVolume extent{
        {{{first, first, first}, {other, first, first}, {first, other, first}, {first, first, other}}}};
    const world::MaterialPointInput moving{extent, {{0, 0x1p-30}}, 0x1p-100, {momentum, momentum, momentum}};
    const world::MaterialPointInput remote{mixture(1024, 1).extent, {{0, 0x1p-10}}, 0x1p-34, {}};
    const auto layout = checked(motion::motionLayout(std::array{extent, remote.extent}), "translation layout");
    const auto start = checked(world::makeMatterView(std::array{moving, remote}, 474, layout), "translation setup");
    const auto step = checked(motion::advanceMotion(start, 475, 1., recoverReferenceGas, {}, {.maximumSubsteps = 1}),
                              "translation across zero");
    compare(step.report.work.front().pressureWorkJoules, 0, 0, "translation across zero (J)");
    compare(step.matter->fields->extents.front().cornersMeters.front(), {}, 0, "translated corner (m)");
}

void checkResolvableTurn(double initialSpeed, double acceleration) {
    for (auto corner : {0, 1}) {
        auto start = prescribedStage(mixture(1.e6, 1));
        start.mesh.velocities.front()[corner].coordinateX = initialSpeed;
        start.forces.accelerationMetersPerSecondSquared.front()[corner].coordinateX = acceleration;
        auto end = start;
        std::array<motion::MotionWork, 1> work{};
        const auto whole = checked(estimateDrift(start, end, 1.e-6, work), "resolvable turning point");
        require(std::isinf(whole.first), "accepted a frozen turn");
        const auto half = checked(estimateDrift(start, end, 5.e-7, work), "first half of resolved turn");
        require(half.first <= motion::MotionLimits{}.maximumRelativeError && work[0].pressureWorkJoules != 0,
                "lost a resolved first stroke");
    }
}

void checkUnresolvedTurn(double transverseOffset, double transverseSpeed) {
    auto point = mixture(transverseOffset, 1);
    for (auto& corner : point.extent.cornersMeters) {
        corner.coordinateX += 1.e6 - transverseOffset;
    }
    auto start = prescribedStage(point);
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

void checkRetryPriority() {
    auto start = prescribedStage(mixture(1.e6, 1), 1);
    start.forces.accelerationMetersPerSecondSquared.front()[1].coordinateX = 0.01;
    auto end = start;
    end.forces.accelerationMetersPerSecondSquared.back()[1].coordinateX = 1.e10;
    std::array<motion::MotionWork, 2> work{};
    const auto estimate = checked(estimateDrift(start, end, 1.e-6, work), "retry before coordinate resolution");
    require(estimate.second == 1 && estimate.first > motion::MotionLimits{}.maximumRelativeError &&
                std::isfinite(estimate.first),
            "coordinate resolution hid a retryable impulse error");
    const auto pressure = motion::motionError(start, start, end, 1.e-6, work, estimate.first);
    require(pressure && pressure->second == 1 && std::isinf(pressure->first), "missed pressure discrepancy");
    end.forces.accelerationMetersPerSecondSquared.back()[1] = {0, 1.e10, 0}; // Same impulse magnitude, tangent.
    const auto limit = motion::motionError(start, start, end, 1.e-6, work, estimate.first);
    require(!limit && limit.error().coordinateLimit && limit.error().point == 0, "lost coordinate limit");
    work.back().pressureWorkJoules = 1.;
    const auto conflict = motion::motionError(start, start, end, 1.e-6, work, estimate.first);
    require(conflict && conflict->second == 1 && std::isinf(conflict->first), "missed work discrepancy");
}

void checkZeroPressure() {
    auto start = prescribedStage(mixture(0, 1));
    auto middle = start;
    middle.material.states.front().pressurePascals = 0;
    const std::array<motion::MotionWork, 1> work{};
    const auto estimate =
        checked(motion::motionError(start, middle, start, 1., work, motion::MotionLimits{}.maximumRelativeError),
                "zero pressure predictor");
    require(std::isinf(estimate.first), "zero middle pressure hid positive endpoint pressures");

    start = middle;
    auto end = middle;
    start.mesh.velocities.front()[1].coordinateX = -0.02;
    end.mesh.velocities.front()[1].coordinateX = 0.02;
    const auto turning =
        checked(motion::motionError(start, middle, end, 1., work, motion::MotionLimits{}.maximumRelativeError),
                "pressureless turn");
    // Equal and opposite endpoint rates of 0.02/6 m³/s enclose a triangle of base 0.5 s.
    compare(turning.first, 0.005, rounding * 0.005, "pressureless relative excursion");
}

void checkUnresolvedGeometry() {
    const auto original = mixture(3'600'000, 1);
    const auto start = prescribedStage(original, 20).matter;
    const auto result = motion::advanceMotion(start, 475, 1.e-9);
    require(!result && result.error().point == 0 && !result.error().retrySeconds &&
                result.error().elapsedSeconds == 1.e-9 && result.error().coordinateLimit &&
                !result.error().materialLimit && !result.error().shorterStepMayHelp && start->fields->revision == 474 &&
                start->fields->extents.front().cornersMeters == original.extent.cornersMeters &&
                start->fields->internalEnergyJoules.front() == original.internalEnergyJoules,
            "neighbour masked pressure work on a stationary tetrahedron");
}
} // namespace

void checkPressureWork() {
    checkReversal();
    checkStationaryCorner();
    checkUnresolvedGeometry();
    checkRoundedTranslation();
    checkCrossingOrigin(2 - 0x1p-52, 1 - 3 * 0x1p-53);
    checkCrossingOrigin(1.25 + 7 * 0x1p-52, -1.25);
    checkCrossingOrigin(1 + 5 * 0x1p-52, -1 - 2 * 0x1p-52);
    checkResolvableTurn(-1.e-3, 2000.1);
    checkResolvableTurn(-3.6e-4, 615);
    checkUnresolvedTurn(1.e6, 0);
    checkUnresolvedTurn(0, 1.e-18);
    checkRetryPriority();
    checkZeroPressure();
}
} // namespace derivean::simulation::test::motionReference::layers
