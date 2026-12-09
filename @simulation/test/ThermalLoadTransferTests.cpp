#include "thermal-load-transfer/fn/EvaluateThermalLoadTransfer.hpp"
#include "thermoelastic-restraint/fn/EvaluateThermoelasticRestraint.hpp"

#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

using thermalLoadTransfer::evaluateThermalLoadTransfer;
using thermoelasticRestraint::ThermoelasticSection;

constexpr ThermoelasticSection cooledConnector{0.1, -0.01, 0.0};
constexpr std::array connectors{cooledConnector, cooledConnector};
constexpr std::array strip{ThermoelasticSection{0.1, -0.01, 2.0}};
constexpr std::array<std::size_t, 1> cutSection{0};
constexpr double sectionLengthMeters = 1.0;
constexpr double totalWidthMeters = 2.0;
constexpr double youngModulusPascals = 1000.0;

[[nodiscard]] bool near(double actual, double expected) {
    return std::abs(actual - expected) < 1.0e-12;
}

[[nodiscard]] bool transfersLoadAtFixedSpanWithBalancedEnergy() {
    const auto reading = evaluateThermalLoadTransfer(
        connectors, strip, cutSection, sectionLengthMeters, totalWidthMeters, youngModulusPascals, 0.01);
    if (!reading) return false;
    // Each strip and the combined connectors give 100 N/m. For 0.03 m free contraction,
    // the intact strips extend 0.01 m each and the connectors 0.02 m. After separation
    // the two remaining series springs each extend 0.015 m. Each new face is 0.1 m².
    return reading->weakStripOpens && reading->weakAxialForceAfterNewtons == 0.0 &&
        near(reading->neighborAxialForceBeforeNewtons, 1.0) && near(reading->neighborAxialForceAfterNewtons, 1.5) &&
        near(reading->neighborPeakTensionBeforePascals, 12.0) && near(reading->neighborPeakTensionAfterPascals, 17.0) &&
        near(reading->elasticEnergyBeforeJoules, 0.030) && near(reading->elasticEnergyAfterJoules, 0.0225) &&
        near(reading->newSurfaceEnergyJoules, 0.002) && near(reading->unallocatedReleaseJoules, 0.0055);
}

[[nodiscard]] bool cannotSpendTheEnergyStillStoredInTheNeighbor() {
    const auto reading = evaluateThermalLoadTransfer(
        connectors, strip, cutSection, sectionLengthMeters, totalWidthMeters, youngModulusPascals, 0.05);
    // The full 0.030 J would pay the 0.010 J cost, but the permitted release is only 0.0075 J.
    return reading && !reading->weakStripOpens && near(reading->weakAxialForceAfterNewtons, 1.0) &&
        reading->neighborAxialForceBeforeNewtons == reading->neighborAxialForceAfterNewtons &&
        reading->elasticEnergyBeforeJoules == reading->elasticEnergyAfterJoules &&
        reading->newSurfaceEnergyJoules == 0.0 && reading->unallocatedReleaseJoules == 0.0;
}

[[nodiscard]] bool intactMixedSectionsRecoverTheOriginalSeries() {
    constexpr std::array taper{cooledConnector, ThermoelasticSection{0.05, 0.0, 0.0}};
    constexpr std::array wholeSection{connectors[0], taper[0], taper[1], connectors[1]};
    const auto intact = thermoelasticRestraint::evaluateThermoelasticRestraint(
        wholeSection, sectionLengthMeters, youngModulusPascals);
    const auto reading = evaluateThermalLoadTransfer(
        connectors, taper, cutSection, sectionLengthMeters, totalWidthMeters, youngModulusPascals, 0.0025);
    return intact && reading &&
        near(reading->neighborAxialForceBeforeNewtons, intact->axialForceNewtonsPerMeter * totalWidthMeters / 2.0) &&
        near(reading->elasticEnergyBeforeJoules, intact->extraElasticEnergyJoulesPerMeter * totalWidthMeters);
}

} // namespace

int runThermalLoadTransferTests() {
    const bool transfers = transfersLoadAtFixedSpanWithBalancedEnergy();
    const bool budget = cannotSpendTheEnergyStillStoredInTheNeighbor();
    const bool intact = intactMixedSectionsRecoverTheOriginalSeries();
    std::printf("[thermal load transfer] force and energy=%d, release-limited fracture=%d, intact equivalence=%d\n",
        transfers, budget, intact);
    return !(transfers && budget && intact);
}

} // namespace derivean::simulation::test
