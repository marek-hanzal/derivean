#include "DepthResponse.hpp"

namespace derivean::engine::test::motionReference {
DepthResponse measureOpposite(const Prediction& prediction, const MotionResult& coarse, const MotionResult& fine) {
    const auto acceleration = [&](const MotionResult& result) {
        return scaleVector(velocity(result, prediction.oppositePoint), 1 / result.report.elapsedSeconds);
    };
    const auto measured = acceleration(coarse);
    const auto refined = acceleration(fine);
    const auto expected = prediction.oppositeAcceleration;
    const auto error = computeVectorLength(subtractVectors(measured, expected));
    const auto change = computeVectorLength(subtractVectors(measured, refined));
    std::println("opposite owner={} mean-m/s²={} error-m/s²={:.12g} refinement-m/s²={:.12g}", prediction.oppositePoint,
                 coordinates(measured), error, change);
    if (coarse.report.substeps == 1) {
        compare(error, 0, "opposite initial acceleration error m/s²", 1.e-4 + prediction.oppositeDrift);
    }
    return {expected, measured, refined, error + change + prediction.oppositeDrift};
}

void checkDepthContrast(std::string_view label, const DepthResponse& control, const DepthResponse& first,
                        const DepthResponse& second) {
    // Radial reversal preserves the tangent plane. The common initial gravity
    // cancels in the expected contrast because S08 preserves mass and support.
    const auto expected = subtractVectors(first.predicted, second.predicted);
    const auto measured = subtractVectors(first.observed, second.observed);
    const auto refined = subtractVectors(first.refined, second.refined);
    const double scale = computeVectorLength(tangent(expected));
    const double background = std::max(computeVectorLength(control.observed), computeVectorLength(control.refined));
    const double bound = background + first.uncertainty + second.uncertainty;
    std::println("{} expected-m/s²={} measured-m/s²={} tangent-m/s²={:.12g} bound-m/s²={:.12g}", label,
                 coordinates(expected), coordinates(measured), scale, bound);
    require(scale > bound, "unresolved tangential acceleration");
    for (const auto actual : {measured, refined}) {
        compare(computeVectorLength(subtractVectors(actual, expected)), 0, label, .01 * scale);
        require(computeVectorLength(tangent(actual)) > bound &&
                    computeDotProduct(tangent(actual), tangent(expected)) > 0,
                "wrong direction or unresolved tangential contrast");
    }
}

void checkStrength(unsigned seed, const DepthResponse& control, const DepthResponse& full, const DepthResponse& half) {
    checkDepthContrast(std::format("seed {} full-zero", seed), control, full, control);
    checkDepthContrast(std::format("seed {} half-zero", seed), control, half, control);
    checkDepthContrast(std::format("seed {} full-half", seed), control, full, half);
    const double budget = full.uncertainty + half.uncertainty + 2 * control.uncertainty;
    for (const auto member : {&DepthResponse::predicted, &DepthResponse::observed, &DepthResponse::refined}) {
        const auto strong = subtractVectors(full.*member, control.*member);
        const auto weak = subtractVectors(half.*member, control.*member);
        require(computeDotProduct(strong, weak) > 0 && computeDotProduct(tangent(strong), tangent(weak)) > 0 &&
                    computeVectorLength(strong) > computeVectorLength(weak) + budget,
                "initial full and half load responses do not resolve aligned, ordered accelerations");
    }
}
} // namespace derivean::engine::test::motionReference
