#include "thermal-fracture-onset/fn/ReadThermalFractureOnset.hpp"
#include "thermoelastic-restraint/fn/EvaluateThermoelasticRestraint.hpp"

#include <array>
#include <cmath>
#include <vector>

#include <cstdio>

namespace derivean::simulation::test {
namespace {

using namespace thermoelasticRestraint;
using thermalFractureOnset::readThermalFractureOnset;
constexpr double youngModulusPascals = 100.0e9;

[[nodiscard]] bool satisfiesSeriesEquilibriumAndEnergy() {
    constexpr std::array sections{ThermoelasticSection{0.01, -0.0002, 1.0e6}, ThermoelasticSection{0.02, -0.0001, 0.0}};
    const auto held = evaluateThermoelasticRestraint(sections, 1.0, youngModulusPascals);
    if (!held) return false;
    // The thin section stretches by 0.0002 m and the thick one by 0.0001 m under the same force per width.
    // This cancels the 0.0003 m of free contraction and stores half the force times that elastic extension.
    return std::abs(held->axialForceNewtonsPerMeter - 200'000.0) < 1.0e-8 &&
        std::abs(held->extraElasticEnergyJoulesPerMeter - 30.0) < 1.0e-12 &&
        std::abs(heldPeakStressPascals(sections[0], *held) - 21.0e6) < 1.0e-6 &&
        std::abs(heldPeakStressPascals(sections[1], *held) - 10.0e6) < 1.0e-6;
}

[[nodiscard]] bool recordsOnlyThresholdCandidates() {
    constexpr std::array sections{ThermoelasticSection{0.01, -0.0002, 1.0e6}, ThermoelasticSection{0.02, -0.0001, 0.0}};
    const auto held = evaluateThermoelasticRestraint(sections, 1.0, youngModulusPascals);
    if (!held) return false;
    const auto onset = readThermalFractureOnset(sections, *held, 6.0, 12.0e6, 12.5);
    constexpr ThermoelasticRestraint free{};
    return onset && onset->sectionsAtThreshold == std::vector<std::size_t>{0} &&
        onset->elapsedSeconds == 12.5 && onset->freePeakStressPascals == 1.0e6 &&
        std::abs(onset->heldPeakStressPascals - 21.0e6) < 1.0e-6 &&
        std::abs(onset->restraintEnergyJoules - 180.0) < 1.0e-10 &&
        !readThermalFractureOnset(sections, free, 6.0, 12.0e6, 12.5);
}

[[nodiscard]] bool preservesTiesAndRequiresAConnectedSkin() {
    constexpr ThermoelasticSection cooled{0.01, -0.0002, 0.0};
    constexpr std::array uniform{cooled, cooled, cooled};
    const auto held = evaluateThermoelasticRestraint(uniform, 1.0, youngModulusPascals);
    if (!held) return false;
    const auto onset = readThermalFractureOnset(uniform, *held, 6.0, 18.0e6, 3.0);
    constexpr std::array interrupted{cooled, ThermoelasticSection{}, cooled};
    return onset && onset->sectionsAtThreshold == std::vector<std::size_t>{0, 1, 2} &&
        !evaluateThermoelasticRestraint(interrupted, 1.0, youngModulusPascals);
}

} // namespace

int runThermalFractureOnsetTests() {
    const bool equilibrium = satisfiesSeriesEquilibriumAndEnergy();
    const bool threshold = recordsOnlyThresholdCandidates();
    const bool ties = preservesTiesAndRequiresAConnectedSkin();
    std::printf("[thermal fracture onset] series equilibrium and energy=%d, threshold and free control=%d, ties and solid continuity=%d\n",
        equilibrium, threshold, ties);
    return !(equilibrium && threshold && ties);
}

} // namespace derivean::simulation::test
