#include "thermal-fracture-onset/fn/ReadThermalFractureOnset.hpp"
#include "thermal-fracture-release/fn/EvaluateThermalFractureRelease.hpp"
#include "thermoelastic-restraint/fn/EvaluateThermoelasticRestraint.hpp"

#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

using thermalFractureOnset::readThermalFractureOnset;
using thermalFractureOnset::ThermalFractureOnset;
using thermalFractureRelease::evaluateThermalFractureRelease;
using thermoelasticRestraint::evaluateThermoelasticRestraint;
using thermoelasticRestraint::ThermoelasticSection;

[[nodiscard]] bool releasesTheSeriesLoadAndPaysForBothFaces() {
    // Both 1 m sections cool by the same mean strain, with a 2:1 area ratio.
    // Holding the total length gives 200 N/m and 0.3 J/m. At 2 m width only the
    // thin section crosses the chosen tensile limit, forming two 0.02 m² faces.
    constexpr std::array sections{ThermoelasticSection{0.01, -0.0015, 0.0},
        ThermoelasticSection{0.02, -0.0015, 500.0}};
    const auto restraint = evaluateThermoelasticRestraint(sections, 1.0, 10.0e6);
    if (!restraint) return false;
    const auto onset = readThermalFractureOnset(sections, *restraint, 2.0, 15'000.0, 1.0);
    if (!onset || onset->sectionsAtThreshold != std::vector<std::size_t>{0}) return false;
    const auto release = evaluateThermalFractureRelease(sections, *onset, 2.0, 2.0);
    return release && release->openedThroughSkin &&
        release->peakTensionAfterPascals == 500.0 && release->axialForceAfterNewtonsPerMeter == 0.0 &&
        release->restraintEnergyAfterJoules == 0.0 && std::abs(release->newSurfaceEnergyJoules - 0.08) < 1.0e-12 &&
        std::abs(release->unallocatedReleaseJoules - 0.52) < 1.0e-12;
}

[[nodiscard]] bool tiedCutsShareOneBudget() {
    constexpr std::array sections{ThermoelasticSection{0.125}, ThermoelasticSection{0.25}};
    ThermalFractureOnset onset{
        .heldPeakStressPascals = 480.0,
        .freePeakStressPascals = 20.0,
        .axialForceNewtonsPerMeter = 57.5,
        .restraintEnergyJoules = 1.0,
        .sectionsAtThreshold = {0, 1},
    };
    const auto held = evaluateThermalFractureRelease(sections, onset, 2.0, 1.0);
    if (!held || held->openedThroughSkin || held->peakTensionAfterPascals != 480.0 ||
        held->axialForceAfterNewtonsPerMeter != 57.5 || held->restraintEnergyAfterJoules != 1.0 ||
        held->newSurfaceEnergyJoules != 0.0 || held->unallocatedReleaseJoules != 0.0) return false;
    onset.restraintEnergyJoules = 1.5;
    const auto exact = evaluateThermalFractureRelease(sections, onset, 2.0, 1.0);
    return exact && exact->openedThroughSkin && exact->newSurfaceEnergyJoules == 1.5 &&
        exact->restraintEnergyAfterJoules == 0.0 && exact->unallocatedReleaseJoules == 0.0;
}

[[nodiscard]] bool requiresAxialTensionAndRealCutSections() {
    constexpr std::array sections{ThermoelasticSection{0.125}};
    ThermalFractureOnset onset{
        .heldPeakStressPascals = 120.0,
        .freePeakStressPascals = 200.0,
        .axialForceNewtonsPerMeter = -10.0,
        .restraintEnergyJoules = 10.0,
        .sectionsAtThreshold = {0},
    };
    const auto held = evaluateThermalFractureRelease(sections, onset, 2.0, 1.0);
    if (!held || held->openedThroughSkin || held->axialForceAfterNewtonsPerMeter != -10.0) return false;
    onset.sectionsAtThreshold = {0, 0};
    if (evaluateThermalFractureRelease(sections, onset, 2.0, 1.0)) return false;
    onset.sectionsAtThreshold = {1};
    return !evaluateThermalFractureRelease(sections, onset, 2.0, 1.0);
}

} // namespace

int runThermalFractureReleaseTests() {
    const bool release = releasesTheSeriesLoadAndPaysForBothFaces();
    const bool ties = tiedCutsShareOneBudget();
    const bool preconditions = requiresAxialTensionAndRealCutSections();
    std::printf("[thermal fracture release] series cut and energy=%d, joint budget for tied cuts=%d, preconditions=%d\n",
        release, ties, preconditions);
    return !(release && ties && preconditions);
}

} // namespace derivean::simulation::test
