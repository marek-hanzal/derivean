#include "Evolution.hpp"
#include "planet-motion/fn/RecoverMotionMaterial.hpp"
#include "planet-motion/schema/MotionLimits.hpp"

namespace derivean::engine::test::motionReference {
void compareSubsteps(const world::MatterView& start, double initialPotential, const MotionResult& coarse,
                     const MotionResult& fine) {
    const auto& first = *coarse.matter->fields;
    const auto& second = *fine.matter->fields;
    require(fine.report.longestSubstepSeconds < coarse.report.shortestSubstepSeconds,
            "the shorter-step control did not reduce every substep");
    double maximumSpeedError = 0;
    double maximumSpeed = 0;
    double maximumPositionError = 0;
    double maximumDisplacement = 0;
    double maximumPressureError = 0;
    std::size_t pressurePoint = 0;
    const auto opening = simulation::motion::recoverMotionMaterial(*start->fields);
    require(opening.has_value(), "cannot recover initial pressure for the refinement check");
    double maximumChange = 0;
    for (std::size_t point = 0; point < first.extents.size(); ++point) {
        const auto speed = velocity(fine, point);
        maximumSpeed = std::max(maximumSpeed, computeVectorLength(speed));
        maximumSpeedError =
            std::max(maximumSpeedError, computeVectorLength(subtractVectors(velocity(coarse, point), speed)));
        const auto pressure = fine.material[point].pressurePascals;
        const double change = std::abs(pressure - opening->states.at(point).pressurePascals);
        const double discrepancy = std::abs(coarse.material[point].pressurePascals - pressure);
        require(std::isfinite(change) && std::isfinite(discrepancy), "nonfinite pressure comparison");
        maximumChange = std::max(maximumChange, change);
        if (discrepancy > maximumPressureError) {
            maximumPressureError = discrepancy;
            pressurePoint = point;
        }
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
                 "pressure-error/change-Pa={:.9g}/{:.9g} pressure-error-owner={}",
                 maximumSpeedError, maximumSpeed, maximumPositionError, maximumDisplacement, maximumPressureError,
                 maximumChange, pressurePoint);
    require(maximumChange > 0, "unresolved pressure change");
    // The short-step checks resolve one part in a thousand. At the full 10 s root
    // require the same 1% resolution as for each tangential seed contrast.
    const double relativeBudget = coarse.report.elapsedSeconds == intervalSeconds
                                      ? simulation::motion::MotionLimits{}.maximumRelativeError
                                      : 0.01;
    compare(maximumSpeedError, 0, "maximum volume velocity error m/s", relativeBudget * maximumSpeed + 1.e-10);
    compare(maximumPositionError, 0, "maximum corner error m", relativeBudget * maximumDisplacement + 1.e-8);
    const double limit = relativeBudget * maximumChange + 0.1;
    if (coarse.report.elapsedSeconds == 10 && maximumPressureError > limit) {
        // Diagnose whether the next pair converges. Its result cannot qualify the coarse step.
        std::println("coarse pressure target missed, difference-Pa={:.13g} limit-Pa={:.13g}", maximumPressureError,
                     limit);
        const auto finer = measureInterval(start, initialPotential, 0, coarse.report.elapsedSeconds,
                                           0.55 * fine.report.shortestSubstepSeconds);
        require(finer.report.longestSubstepSeconds < fine.report.shortestSubstepSeconds,
                "pressure refinement did not shorten every step");
        double nextError = 0;
        double nextChange = 0;
        for (std::size_t point = 0; point < finer.material.size(); ++point) {
            const double pressure = finer.material.at(point).pressurePascals;
            require(std::isfinite(pressure), "nonfinite refined pressure");
            nextChange = std::max(nextChange, std::abs(pressure - opening->states.at(point).pressurePascals));
            nextError = std::max(nextError, std::abs(fine.material.at(point).pressurePascals - pressure));
        }
        std::println("pressure convergence difference-Pa={:.13g} change-Pa={:.13g} ratio={:.13g}", nextError,
                     nextChange, nextError / maximumPressureError);
        require(nextChange > 0, "unresolved refined pressure change");
        compare(nextError, 0, "finer pressure change error Pa",
                std::min(maximumPressureError / 2, relativeBudget * nextChange) + 0.1);
    }
    compare(maximumPressureError, 0, "maximum pressure error Pa", limit);
}

} // namespace derivean::engine::test::motionReference
