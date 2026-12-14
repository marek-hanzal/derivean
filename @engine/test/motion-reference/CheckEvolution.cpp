#include "Evolution.hpp"
#include "planet-motion/schema/MotionLimits.hpp"
#include <cstdio>

namespace derivean::engine::test::motionReference {
namespace {
struct Response {
    Vector3Double expected;
    Vector3Double observed;
    Vector3Double refined;
    Vector3Double shiftMeters;
    Vector3Double refinedShiftMeters;
    double uncertaintyMetersPerSecond;
};

Vector3Double velocity(const MotionResult& result, std::size_t point) {
    const auto& fields = *result.matter->fields;
    return scaleVector(fields.momentumKilogramMetersPerSecond.at(point), 1 / massKilograms(fields, point));
}

void compareDirection(std::string_view label, Vector3Double actual, Vector3Double expected, double allowance,
                      bool directional = true) {
    const auto difference = subtractVectors(actual, expected);
    const double error = computeVectorLength(difference);
    compare(error, 0, label, allowance);
    if (!directional) {
        std::println("{} near-rest error-m/s={:.12g} tolerance-m/s={:.12g} tangent-error-m/s={:.12g}", label, error,
                     allowance, computeVectorLength(tangent(difference)));
        return;
    }
    const auto angle = [](Vector3Double first, Vector3Double second) {
        const double alignment = computeDotProduct(first, second);
        require(alignment > 0, "missing or reversed vector in the chosen direction");
        return std::atan2(computeVectorLength(computeCrossProduct(first, second)), alignment);
    };
    std::println("{} error-m/s={:.12g} tolerance-m/s={:.12g} angle-rad={:.12g} tangent-error-m/s={:.12g} "
                 "tangent-angle-rad={:.12g}",
                 label, error, allowance, angle(actual, expected), computeVectorLength(tangent(difference)),
                 angle(tangent(actual), tangent(expected)));
}

void compareSubsteps(const world::MatterView& start, const MotionResult& coarse, const MotionResult& fine) {
    const auto& first = *coarse.matter->fields;
    const auto& second = *fine.matter->fields;
    require(fine.report.longestSubstepSeconds < coarse.report.shortestSubstepSeconds,
            "the shorter-step control did not reduce every substep");
    double maximumSpeedError = 0;
    double maximumSpeed = 0;
    double maximumPositionError = 0;
    double maximumDisplacement = 0;
    double maximumPressureError = 0;
    double maximumPressure = 0;
    for (std::size_t point = 0; point < first.extents.size(); ++point) {
        const auto speed = velocity(fine, point);
        maximumSpeed = std::max(maximumSpeed, computeVectorLength(speed));
        maximumSpeedError =
            std::max(maximumSpeedError, computeVectorLength(subtractVectors(velocity(coarse, point), speed)));
        const auto pressure = fine.material[point].pressurePascals;
        maximumPressure = std::max(maximumPressure, pressure);
        maximumPressureError =
            std::max(maximumPressureError, std::abs(coarse.material[point].pressurePascals - pressure));
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto position = second.extents[point].cornersMeters[corner];
            const auto distance = [&](const world::MaterialFields& fields) {
                return computeVectorLength(subtractVectors(fields.extents[point].cornersMeters[corner], position));
            };
            maximumPositionError = std::max(maximumPositionError, distance(first));
            maximumDisplacement = std::max(maximumDisplacement, distance(*start->fields));
        }
    }
    std::println("refinement speed-error/scale-m/s={:.9g}/{:.9g} position-error/scale-m={:.9g}/{:.9g} "
                 "pressure-error/scale-Pa={:.9g}/{:.9g}",
                 maximumSpeedError, maximumSpeed, maximumPositionError, maximumDisplacement, maximumPressureError,
                 maximumPressure);
    require(maximumPressure > 0, "missing planetary pressure");
    constexpr double relativeBudget = simulation::motion::MotionLimits{}.maximumRelativeError;
    compare(maximumSpeedError, 0, "maximum volume velocity error m/s", relativeBudget * maximumSpeed + 1.e-10);
    compare(maximumPositionError, 0, "maximum corner error m", relativeBudget * maximumDisplacement + 1.e-8);
    compare(maximumPressureError, 0, "maximum pressure error Pa", relativeBudget * maximumPressure);
}

Response run(const Prediction& prediction) {
    const auto& initial = prediction.initial;
    const auto point = prediction.point;
    const double inverseMass = 1 / prediction.kilograms;
    std::println("first-step seed={} amplitude={} owner={}", prediction.seed, prediction.mixingAmplitude, point);
    std::fflush(stdout);
    const auto coarse = measureInterval(initial, prediction.potentialJoules, 0, intervalSeconds);
    const auto fine =
        measureInterval(initial, prediction.potentialJoules, 0, 0.55 * coarse.report.shortestSubstepSeconds);
    compareSubsteps(initial, coarse, fine);
    describeFirstStep(prediction, coarse);
    const auto& work = coarse.report.work.at(point);
    const auto impulse =
        addVectors(work.pressureImpulseKilogramMetersPerSecond, work.gravityImpulseKilogramMetersPerSecond);
    const auto momentum = coarse.matter->fields->momentumKilogramMetersPerSecond.at(point);
    reportVector("measured-momentum-kg*m/s", momentum);
    const auto expected = addVectors(prediction.pressureNewtons, prediction.gravityNewtons);
    const auto predicted = scaleVector(expected, intervalSeconds * inverseMass);
    const auto actual = velocity(coarse, point);
    const auto refined = velocity(fine, point);
    const auto conditional = scaleVector(addVectors(prediction.pressureNewtons, prediction.conditionalGravityNewtons),
                                         intervalSeconds * inverseMass);
    const double conditionalError = computeVectorLength(subtractVectors(actual, conditional));
    std::println("conditional expected-m/s={} actual-m/s={} absolute-error-m/s={:.13g}", coordinates(conditional),
                 coordinates(actual), conditionalError);
    compare(conditionalError, 0, "S05-conditioned velocity error m/s", 1.e-10);
    reportVector("measured-velocity-m/s", actual);
    reportVector("refined-velocity-m/s", refined);
    compare(computeVectorLength(subtractVectors(momentum, impulse)), 0, "integrated impulse kg m/s",
            prediction.kilograms * 1.e-10);
    const double budget = intervalSeconds * (1.e-4 + prediction.uncertaintyNewtons * inverseMass);
    compareDirection("first change m/s", actual, predicted, budget, prediction.mixingAmplitude > 0);
    compareDirection("first refined change m/s", refined, predicted, budget, prediction.mixingAmplitude > 0);
    if (prediction.seed == 42 && prediction.mixingAmplitude == amplitude) {
        std::println("moving continuation seed=42 owner={}", point);
        const auto moving =
            measureInterval(coarse.matter, coarse.mechanics.potentialEnergyJoules, intervalSeconds, intervalSeconds);
        const auto smaller = measureInterval(coarse.matter, coarse.mechanics.potentialEnergyJoules, intervalSeconds,
                                             0.55 * moving.report.shortestSubstepSeconds);
        compareSubsteps(coarse.matter, moving, smaller);
        measureGravityCost(prediction, coarse, moving);
        reportVector("continued-velocity-m/s", velocity(moving, point));
    }
    const auto displacement = [&](const MotionResult& state) {
        const auto& original = initial->fields->extents[point].cornersMeters;
        const auto& positions = state.matter->fields->extents[point].cornersMeters;
        Vector3Double mean{};
        for (std::size_t corner = 0; corner < 4; ++corner) {
            mean = addVectors(mean, scaleVector(subtractVectors(positions[corner], original[corner]), 0.25));
        }
        return mean;
    };
    const auto shift = displacement(coarse);
    const auto refinedShift = displacement(fine);
    reportVector("centroid-shift-m", shift);
    reportVector("centroid-refined-shift-m", refinedShift);
    const double observedError = computeVectorLength(subtractVectors(actual, predicted));
    const double stepChange = computeVectorLength(subtractVectors(refined, actual));
    return {predicted,    actual,
            refined,      shift,
            refinedShift, observedError + stepChange + intervalSeconds * prediction.uncertaintyNewtons * inverseMass};
}

void comparePair(std::string_view label, const Response& first, const Response& second) {
    const auto predicted = subtractVectors(first.expected, second.expected);
    const auto measured = subtractVectors(first.observed, second.observed);
    const auto refined = subtractVectors(first.refined, second.refined);
    const double scale = computeVectorLength(tangent(predicted));
    std::println("contrast {} predicted-m/s={} measured-m/s={} refined-m/s={}", label, coordinates(predicted),
                 coordinates(measured), coordinates(refined));
    require(scale > 0, "chosen contrast has no tangential signal");
    const double tolerance = 0.01 * scale;
    compareDirection("paired change m/s", measured, predicted, tolerance);
    compareDirection("paired refined change m/s", refined, predicted, tolerance);
    const double drift = computeVectorLength(subtractVectors(measured, refined));
    compare(drift, 0, "paired refinement difference m/s", tolerance);
    const auto shift = subtractVectors(first.shiftMeters, second.shiftMeters);
    const auto shiftFine = subtractVectors(first.refinedShiftMeters, second.refinedShiftMeters);
    const auto shiftError = [](const Response& response) {
        return computeVectorLength(subtractVectors(response.shiftMeters, response.refinedShiftMeters));
    };
    const double velocityScale = first.uncertaintyMetersPerSecond + second.uncertaintyMetersPerSecond;
    const double positionScale = shiftError(first) + shiftError(second);
    std::println("resolution pair={} tangent-speed-m/s={:.12g} separate-speed-errors-m/s={:.12g} "
                 "shift-m={:.12g} separate-shift-errors-m={:.12g} paired-shift-drift-m={:.12g}",
                 label, scale, velocityScale, computeVectorLength(shift), positionScale,
                 computeVectorLength(subtractVectors(shift, shiftFine)));
    require(scale > velocityScale && computeVectorLength(shift) > positionScale,
            "seed signal below sum of individual numerical discrepancies");
}
} // namespace

void checkEvolution(std::span<const Prediction> predictions) {
    require(predictions.size() == 5 && predictions[0].mixingAmplitude == 0, "missing paired initial conditions");
    const auto control = run(predictions[0]);
    for (std::size_t index : {1U, 3U}) {
        const auto first = run(predictions[index]);
        const auto second = run(predictions[index + 1]);
        std::println("paired amplitude={}", predictions[index].mixingAmplitude);
        comparePair("42-zero", first, control);
        comparePair("43-zero", second, control);
        comparePair("43-42", second, first);
    }
}
} // namespace derivean::engine::test::motionReference
