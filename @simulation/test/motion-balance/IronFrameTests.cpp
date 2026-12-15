#include "MotionFixtures.hpp"
#include "SimulationTestSupport.hpp"
#include "planet-motion-stage/fn/EvaluateStage.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/MotionLayout.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <format>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace derivean::simulation::test {
namespace {
using namespace motionFixtures;
constexpr double translationMetersPerSecond = 10000;
constexpr double precision = std::numeric_limits<double>::epsilon();

void checkFreeIron(int& failures, const motion::MotionReport& report) {
    for (std::size_t point = 0; point < report.work.size(); ++point) {
        const auto& work = report.work.at(point);
        requireSimulationCondition(failures,
                                   work.pressureImpulseKilogramMetersPerSecond == Vector3Double{} &&
                                       work.pressureWorkJoules < 0 && work.gravityWorkJoules != 0,
                                   "free iron expands against self-gravity without a resultant pressure impulse");
        const auto impulse = work.gravityImpulseKilogramMetersPerSecond;
        requireSimulationCondition(failures,
                                   report.work.size() == 1
                                       ? impulse == Vector3Double{}
                                       : (point == 0 ? impulse.coordinateX < 0 : impulse.coordinateX > 0),
                                   "only the distant owner attracts the whole iron volume");
    }
}

void checkIronFrames(int& failures, const motion::MotionStage& opening, const motion::MotionResult& rest,
                     const motion::MotionResult& moving, const std::string& label) {
    const double translationMeters = translationMetersPerSecond * moving.report.elapsedSeconds;
    // The rest predictor leaves all four corners in place. Propagate velocity rounding
    // through the corresponding corner loads before cancellation, separately for H and G.
    const auto workRoundoff = [&](const motion::CornerVectors& loads) {
        double absoluteNewtons = 0;
        for (const auto& force : loads) {
            absoluteNewtons += computeVectorLength(force);
        }
        return 32 * precision * translationMeters * absoluteNewtons;
    };
    double kineticRoundoff = 0;
    for (std::size_t point = 0; point < opening.mesh.nodes.size(); ++point) {
        const auto owner = std::format("{}, owner {}", label, point);
        const auto& reference = rest.report.work.at(point);
        const auto& work = moving.report.work.at(point);
        const double pressureRoundoff = workRoundoff(opening.forces.pressureNewtons.at(point));
        const double gravityRoundoff = workRoundoff(opening.gravity.cornerForcesNewtons.at(point));
        kineticRoundoff += pressureRoundoff + gravityRoundoff;
        const double translationWork =
            translationMetersPerSecond * work.gravityLoadImpulseKilogramMetersPerSecond.coordinateZ;
        requireSimulationNear(failures, (owner + " pressure work").c_str(), work.pressureWorkJoules,
                              reference.pressureWorkJoules, pressureRoundoff, "J");
        requireSimulationNear(failures, (owner + " gravity work in rest frame").c_str(),
                              work.gravityWorkJoules - translationWork, reference.gravityWorkJoules, gravityRoundoff,
                              "J");
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto expected = rest.matter->fields->extents.at(point).cornersMeters[corner];
            auto actual = moving.matter->fields->extents.at(point).cornersMeters[corner];
            actual.coordinateZ -= translationMeters;
            const auto vertex = std::format("{}, corner {}", owner, corner);
            const auto coordinate = [&](const char* axis, double value, double target) {
                requireSimulationNear(failures, (vertex + axis).c_str(), value, target,
                                      8 * precision * (std::abs(target) + translationMeters), "m");
            };
            coordinate(" X", actual.coordinateX, expected.coordinateX);
            coordinate(" Y", actual.coordinateY, expected.coordinateY);
            coordinate(" Z in rest frame", actual.coordinateZ, expected.coordinateZ);
        }
    }

    const auto& reference = rest.report.balance;
    const auto& balance = moving.report.balance;
    requireSimulationNear(failures, (label + " internal change").c_str(), balance.internalEnergyChangeJoules,
                          reference.internalEnergyChangeJoules, reference.energyAllowanceJoules, "J");
    requireSimulationNear(failures, (label + " potential change").c_str(), balance.potentialEnergyChangeJoules,
                          reference.potentialEnergyChangeJoules, reference.energyAllowanceJoules, "J");
    requireSimulationNear(failures, (label + " stored kinetic change").c_str(), balance.kineticEnergyChangeJoules,
                          reference.kineticEnergyChangeJoules, reference.energyAllowanceJoules, "J");
    // Only after checking the stored change, isolate motion relative to this fixed frame.
    const double carried = translationMetersPerSecond * balance.momentumResidualKilogramMetersPerSecond.coordinateZ;
    requireSimulationNear(failures, (label + " kinetic change in rest frame").c_str(),
                          balance.kineticEnergyChangeJoules - carried, reference.kineticEnergyChangeJoules,
                          kineticRoundoff, "J");
}

void checkIronDrift(int& failures, std::vector<world::MaterialPointInput> owners, double seconds, bool sharedFace) {
    std::vector<world::MaterialVolume> extents;
    extents.reserve(owners.size());
    for (const auto& owner : owners) {
        extents.push_back(owner.extent);
    }
    const auto layout = motion::motionLayout(extents);
    requireSimulationCondition(failures, layout.has_value(), "index iron volumes");
    if (!layout) {
        return;
    }
    motion::MotionResult reference;
    world::MatterView opening;
    for (double speed : {0., translationMetersPerSecond}) {
        for (auto& owner : owners) {
            owner.momentumKilogramMetersPerSecond.coordinateZ = owner.components.front().kilograms * speed;
        }
        const auto start = world::makeMatterView(owners, 0, *layout);
        requireSimulationCondition(failures, start.has_value(), "store comoving liquid iron volumes");
        if (!start) {
            return;
        }
        auto step =
            motion::advanceMotion(*start, 1, seconds, motion::recoverMotionMaterial, {}, {.maximumSubsteps = 1});
        const auto label = std::format("iron at {} m/s over {} s, owner count {}", speed, seconds, owners.size());
        if (!step) {
            requireSimulationCondition(failures, false, (label + " failed with " + step.error().reason).c_str());
            return;
        }
        const auto& balance = step->report.balance;
        requireSimulationCondition(
            failures,
            step->report.elapsedSeconds == seconds && step->report.work.size() == owners.size() &&
                balance.internalEnergyChangeJoules < 0 && balance.kineticEnergyChangeJoules > 0 &&
                balance.potentialEnergyChangeJoules > 0 &&
                std::abs(balance.energyResidualJoules) <= balance.energyAllowanceJoules,
            label.c_str());
        if (step->report.work.size() != owners.size()) {
            return;
        }
        if (!sharedFace) {
            checkFreeIron(failures, step->report);
        }
        if (speed == 0) {
            opening = *start;
            reference = std::move(*step);
            continue;
        }
        const auto loads = motion::evaluateStage(opening, motion::recoverMotionMaterial, {});
        requireSimulationCondition(failures, loads.has_value(), "read the force scale on the resting iron");
        if (loads) {
            checkIronFrames(failures, *loads, reference, *step, label);
        }
    }
}
} // namespace

void checkTranslatingIron(int& failures) {
    // Freeze the S04 fixture fields at 32.7 GPa, 2700 K before changing the inertial frame.
    // The pair initially shares the entire face at X = 0. See docs/motion-balance.md.
    constexpr double edgeMeters = 1921170.4515293043;
    auto first = motionFixtures::simplex();
    first.components = {{thermodynamics::ironComponent, 1.e22}};
    first.internalEnergyJoules = 1.9305300069202796e28;
    for (auto& corner : first.extent.cornersMeters) {
        corner = world::scaleVector(corner, edgeMeters);
    }
    auto second = first;
    second.extent.cornersMeters[1].coordinateX = -edgeMeters;
    checkIronDrift(failures, {first, second}, 75.e-6, true);
    checkIronDrift(failures, {first}, 0.01, false);
    for (auto& corner : second.extent.cornersMeters) {
        corner.coordinateX -= edgeMeters;
    }
    checkIronDrift(failures, {first, second}, 0.01, false);
}
} // namespace derivean::simulation::test
