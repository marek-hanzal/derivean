#include "Evolution.hpp"
#include "planet-motion/fn/RecoverMotionMaterial.hpp"
#include "planet-motion/schema/MotionLimits.hpp"

namespace derivean::engine::test::motionReference {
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
    const auto opening = simulation::motion::recoverMotionMaterial(*start->fields);
    require(opening.has_value(), "cannot recover initial pressure for the refinement check");
    double maximumChange = 0;
    for (std::size_t point = 0; point < first.extents.size(); ++point) {
        const auto speed = velocity(fine, point);
        maximumSpeed = std::max(maximumSpeed, computeVectorLength(speed));
        maximumSpeedError =
            std::max(maximumSpeedError, computeVectorLength(subtractVectors(velocity(coarse, point), speed)));
        const auto pressure = fine.material[point].pressurePascals;
        maximumChange = std::max(maximumChange, std::abs(pressure - opening->states.at(point).pressurePascals));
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
                 "pressure-error/change-Pa={:.9g}/{:.9g}",
                 maximumSpeedError, maximumSpeed, maximumPositionError, maximumDisplacement, maximumPressureError,
                 maximumChange);
    require(maximumChange > 0, "unresolved pressure change");
    // The short-step checks resolve one part in a thousand. At the full 10 s root
    // require the same 1% resolution as for each tangential seed contrast.
    const double relativeBudget = coarse.report.elapsedSeconds == intervalSeconds
                                      ? simulation::motion::MotionLimits{}.maximumRelativeError
                                      : 0.01;
    compare(maximumSpeedError, 0, "maximum volume velocity error m/s", relativeBudget * maximumSpeed + 1.e-10);
    compare(maximumPositionError, 0, "maximum corner error m", relativeBudget * maximumDisplacement + 1.e-8);
    compare(maximumPressureError, 0, "maximum pressure error Pa", relativeBudget * maximumChange + 0.1);
}

} // namespace derivean::engine::test::motionReference
