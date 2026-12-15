#include "Conservation.hpp"
#include "PressureResolution.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-motion-stage/fn/EvaluateStage.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/MotionLayout.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <print>

namespace derivean::engine::test::motionReference {
namespace {
namespace motion = simulation::motion;

world::MatterView regularBodies(double scaleMeters, bool pair) {
    std::vector<world::MaterialPointInput> points;
    std::vector<world::MaterialVolume> extents;
    const auto length = scaleMeters;
    for (double offset : {0., 1.e9}) {
        const world::MaterialVolume extent{{{{offset + length, length, length},
                                             {offset + length, -length, -length},
                                             {offset - length, length, -length},
                                             {offset - length, -length, length}}}};
        // The S04 pressure work inventory at 27.246 GPa and 3500 K occupies 1/6 m³.
        const double copies = 6 * materialVolumeCubicMeters(extent);
        const double kilograms = 722.96618139221391 * copies;
        points.push_back({extent,
                          {{simulation::thermodynamics::ironComponent, 0.3 * kilograms},
                           {simulation::thermodynamics::forsteriteComponent, 0.7 * kilograms}},
                          2127681698.9937918 * copies,
                          {}});
        extents.push_back(extent);
        if (!pair) {
            break;
        }
    }
    const auto layout = motion::motionLayout(extents);
    require(layout.has_value(), "cannot lay out separated regular bodies");
    const auto matter = world::makeMatterView(points, 1, *layout);
    require(matter.has_value(), "cannot store separated regular bodies");
    return *matter;
}

double equilibriumScaleMeters() {
    // At fixed density, 3pV scales as length³ and self-gravity as length⁵.
    constexpr double referenceMeters = 1.e6;
    const auto reference = regularBodies(referenceMeters, false);
    const auto stage = motion::evaluateStage(reference, motion::recoverMotionMaterial, {});
    require(stage.has_value(), "cannot evaluate the pressure scale");
    const double volume = materialVolumeCubicMeters(reference->fields->extents.front());
    const double pressure = stage->material.states.front().pressurePascals;
    return referenceMeters * std::sqrt(3 * pressure * volume / -stage->gravity.mechanics.potentialEnergyJoules);
}
} // namespace

void checkPressureBodies() {
    const double equilibrium = equilibriumScaleMeters();
    for (double multiplier : {1.0001, 1.001, 1.0025}) {
        const double length = multiplier * equilibrium;
        for (bool pair : {false, true}) {
            const auto start = regularBodies(length, pair);
            const auto opening = motion::evaluateStage(start, motion::recoverMotionMaterial, {});
            require(opening.has_value(), "cannot recover opening pressure of a regular body");
            const auto coarse = motion::advanceMotion(start, 2, 200);
            if (!coarse) {
                throw std::runtime_error(coarse.error().reason);
            }
            const auto fine =
                motion::advanceMotion(start, 2, 200, motion::recoverMotionMaterial, {},
                                      {.maximumSubstepSeconds = 0.5 * coarse->report.shortestSubstepSeconds});
            if (!fine) {
                throw std::runtime_error(fine.error().reason);
            }
            for (const auto* outcome : {&*coarse, &*fine}) {
                compare(outcome->report.elapsedSeconds, 200, "regular body interval s");
                conservation::check(*start->fields, opening->gravity.mechanics.potentialEnergyJoules,
                                    *outcome->matter->fields, outcome->mechanics.potentialEnergyJoules, 200,
                                    &outcome->report);
            }
            require(coarse->report.substeps > 1 && coarse->report.rejectedSubsteps > 0 &&
                        fine->report.longestSubstepSeconds < coarse->report.shortestSubstepSeconds,
                    "regular body requires pressure refinement both alone and with the remote copy");
            for (std::size_t point = 0; point < opening->material.states.size(); ++point) {
                const auto pressure = fine->material.at(point).pressurePascals;
                const double change = std::abs(pressure - opening->material.states[point].pressurePascals);
                const double discrepancy = std::abs(coarse->material.at(point).pressurePascals - pressure);
                std::println(
                    "regular bodies={} point={} scale-m={} attempts={} accepted={} pressure-error/change-Pa={}/{}",
                    opening->material.states.size(), point, length,
                    coarse->report.substeps + coarse->report.rejectedSubsteps, coarse->report.substeps, discrepancy,
                    change);
                require(change > 0, "regular body did not change pressure");
                compare(discrepancy, 0, "regular body pressure discrepancy Pa", 0.01 * change + 0.1);
            }
        }
    }
}
} // namespace derivean::engine::test::motionReference
