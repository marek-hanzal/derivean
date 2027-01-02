#include "SimulationTestSupport.hpp"

#include "crustal-impacts/fn/EvaluateBolideAtmosphericEntry.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {
namespace {

void checkMesoscaleFluenceScreeningLowSpeedAndZeroDensityGuards(int& failures) {
    constexpr double earthSurfaceAirDensity = 1.225;
    constexpr double earthScaleHeightMeters = 8'400.0;
    constexpr double entryAngleRadians = 0.25 * std::numbers::pi;
    constexpr double silicateDensity = 3'300.0;
    constexpr double minimumProjectileDiameter = 1.0;
    constexpr double maximumProjectileDiameter = 100.0;
    constexpr double earthGravity = 9.81;
    constexpr double targetDensity = 2'900.0;

    bool allSubThresholdZeroAndFinite = true;
    for (const double nominalSpeedMetersPerSecond : std::array<double, 4>{-100.0, 0.0, 250.0, 500.0}) {
        for (const double airDensity : std::array<double, 2>{earthSurfaceAirDensity, 0.0}) {
            for (const double minimumCraterDiameter : std::array<double, 2>{0.0, 100.0}) {
                const double transmission = crustalImpacts::computeSpeciesAtmosphericTransmissionOnProjectileRange(
                    airDensity, earthScaleHeightMeters, nominalSpeedMetersPerSecond, entryAngleRadians, silicateDensity,
                    minimumProjectileDiameter, maximumProjectileDiameter, minimumCraterDiameter, earthGravity,
                    targetDensity);
                if (!std::isfinite(transmission) || transmission != 0.0) {
                    allSubThresholdZeroAndFinite = false;
                }
            }
        }
    }

    const double atmosphericFiveHundredOne = crustalImpacts::computeSpeciesAtmosphericTransmissionOnProjectileRange(
        earthSurfaceAirDensity, earthScaleHeightMeters, 501.0, entryAngleRadians, silicateDensity,
        minimumProjectileDiameter, maximumProjectileDiameter, 0.0, earthGravity, targetDensity);
    const double vacuumFiveHundredOne = crustalImpacts::computeSpeciesAtmosphericTransmissionOnProjectileRange(
        0.0, earthScaleHeightMeters, 501.0, entryAngleRadians, silicateDensity, minimumProjectileDiameter,
        maximumProjectileDiameter, 0.0, earthGravity, targetDensity);

    const double zeroDensityTransmission = crustalImpacts::computeSpeciesAtmosphericTransmissionOnProjectileRange(
        earthSurfaceAirDensity, earthScaleHeightMeters, 15'000.0, entryAngleRadians, 0.0, minimumProjectileDiameter,
        maximumProjectileDiameter, 0.0, earthGravity, targetDensity);
    const double notANumberSpeedTransmission = crustalImpacts::computeSpeciesAtmosphericTransmissionOnProjectileRange(
        earthSurfaceAirDensity, earthScaleHeightMeters, std::numeric_limits<double>::quiet_NaN(), entryAngleRadians,
        silicateDensity, minimumProjectileDiameter, maximumProjectileDiameter, 0.0, earthGravity, targetDensity);
    const double notANumberDensityTransmission = crustalImpacts::computeSpeciesAtmosphericTransmissionOnProjectileRange(
        earthSurfaceAirDensity, earthScaleHeightMeters, 15'000.0, entryAngleRadians,
        std::numeric_limits<double>::quiet_NaN(), minimumProjectileDiameter, maximumProjectileDiameter, 0.0,
        earthGravity, targetDensity);

    requireSimulationCondition(
        failures,
        allSubThresholdZeroAndFinite && std::isfinite(atmosphericFiveHundredOne) && atmosphericFiveHundredOne == 0.0 &&
            std::isfinite(vacuumFiveHundredOne) && vacuumFiveHundredOne == 1.0 &&
            std::isfinite(zeroDensityTransmission) && zeroDensityTransmission == 0.0 &&
            std::isfinite(notANumberSpeedTransmission) && notANumberSpeedTransmission == 0.0 &&
            std::isfinite(notANumberDensityTransmission) && notANumberDensityTransmission == 0.0,
        "Mesoscale fluence screening returns exact finite 0.0 for speeds at or below 500 m/s, zero density, and "
        "non-finite inputs");
}

void checkMultiSubstepPlanetBalancePairBolideAndEscapeVerification(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 1U;
    parameters.enableAtmosphere = true;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(),
                               "L1 planet initializes for verifyPlanetColumnBalancePair checks");
    if (!initialized) {
        return;
    }

    const auto& columns = *initialized;
    const auto beforeBalance = planetColumns::computePlanetColumnBalance(columns);
    constexpr double intervalDurationSeconds = 1.0e6;
    const double planetRadiusMeters = std::max(columns.parameters.referenceRadiusMeters, 1.0);
    const double specificEscapeEnergyJoulesPerKilogram =
        std::clamp(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1, 100.0) * planetRadiusMeters;

    const auto identicalVerified =
        planetColumns::verifyPlanetColumnBalancePair(beforeBalance, beforeBalance, columns, intervalDurationSeconds);
    requireSimulationCondition(failures, identicalVerified.has_value(),
                               "verifyPlanetColumnBalancePair accepts an unchanged valid balance pair");

    // 1. Cumulative planetary energy ledger monotonicity check.
    auto decreasedEnergyBalance = beforeBalance;
    decreasedEnergyBalance.cumulativeRadiatedEnergyJoules -= 1.0e6;
    const auto decreasedEnergyResult = planetColumns::verifyPlanetColumnBalancePair(
        beforeBalance, decreasedEnergyBalance, columns, intervalDurationSeconds);
    requireSimulationCondition(failures, !decreasedEnergyResult.has_value(),
                               "verifyPlanetColumnBalancePair rejects decreasing cumulative energy ledgers");

    // 2. Bolide atmospheric escape mass must not exceed escaped gas constituent ledgers.
    constexpr double escapedGasMassKilograms = 1.0e12;
    const double escapeWorkJoules = escapedGasMassKilograms * specificEscapeEnergyJoulesPerKilogram;
    auto unbudgetedEscapeMassBalance = beforeBalance;
    unbudgetedEscapeMassBalance.bolideLedger.atmosphericEscapeMassKilograms += escapedGasMassKilograms;
    unbudgetedEscapeMassBalance.bolideLedger.atmosphericEscapeKineticEnergyJoules += escapeWorkJoules;
    unbudgetedEscapeMassBalance.bolideLedger.deliveredKineticEnergyJoules += escapeWorkJoules;
    const auto unbudgetedEscapeMassResult = planetColumns::verifyPlanetColumnBalancePair(
        beforeBalance, unbudgetedEscapeMassBalance, columns, intervalDurationSeconds);
    requireSimulationCondition(
        failures, !unbudgetedEscapeMassResult.has_value(),
        "verifyPlanetColumnBalancePair rejects bolide atmospheric escape mass exceeding constituent escape ledgers");

    // 3. Bolide atmospheric escape mechanical work E_atm == m_atm * g * R_p check.
    auto mismatchedEscapeWorkBalance = beforeBalance;
    mismatchedEscapeWorkBalance.cumulativeEscapedNitrogenMassKilograms += escapedGasMassKilograms;
    mismatchedEscapeWorkBalance.totalConservedNitrogenMassKilograms -= escapedGasMassKilograms;
    mismatchedEscapeWorkBalance.atmosphereGasMassKilograms -= escapedGasMassKilograms;
    mismatchedEscapeWorkBalance.totalMassKilograms -= escapedGasMassKilograms;
    mismatchedEscapeWorkBalance.bolideLedger.atmosphericEscapeMassKilograms += escapedGasMassKilograms;
    mismatchedEscapeWorkBalance.bolideLedger.atmosphericEscapeKineticEnergyJoules += 0.5 * escapeWorkJoules;
    mismatchedEscapeWorkBalance.bolideLedger.deliveredKineticEnergyJoules += 0.5 * escapeWorkJoules;
    const auto mismatchedEscapeWorkResult = planetColumns::verifyPlanetColumnBalancePair(
        beforeBalance, mismatchedEscapeWorkBalance, columns, intervalDurationSeconds);
    requireSimulationCondition(
        failures, !mismatchedEscapeWorkResult.has_value(),
        "verifyPlanetColumnBalancePair rejects bolide atmospheric escape work disagreeing with m_atm * g * R_p");

    // 4. 100% bolide kinetic-energy partition closure check.
    auto brokenKineticPartitionBalance = beforeBalance;
    constexpr double shockHeatingJoules = 5.0e21;
    brokenKineticPartitionBalance.bolideLedger.deliveredKineticEnergyJoules += 2.0 * shockHeatingJoules;
    brokenKineticPartitionBalance.bolideLedger.shockThermalEnergyJoules += shockHeatingJoules;
    brokenKineticPartitionBalance.crustInternalEnergyJoules += shockHeatingJoules;
    const auto brokenKineticPartitionResult = planetColumns::verifyPlanetColumnBalancePair(
        beforeBalance, brokenKineticPartitionBalance, columns, intervalDurationSeconds);
    requireSimulationCondition(failures, !brokenKineticPartitionResult.has_value(),
                               "verifyPlanetColumnBalancePair rejects broken bolide kinetic-energy partition");

    // 5. Consistent bolide atmospheric escape + shock thermal step passes all checks cleanly.
    auto validBolideBalance = beforeBalance;
    validBolideBalance.cumulativeEscapedNitrogenMassKilograms += escapedGasMassKilograms;
    validBolideBalance.totalConservedNitrogenMassKilograms -= escapedGasMassKilograms;
    validBolideBalance.atmosphereGasMassKilograms -= escapedGasMassKilograms;
    validBolideBalance.totalMassKilograms -= escapedGasMassKilograms;
    validBolideBalance.bolideLedger.atmosphericEscapeMassKilograms += escapedGasMassKilograms;
    validBolideBalance.bolideLedger.atmosphericEscapeKineticEnergyJoules += escapeWorkJoules;
    validBolideBalance.bolideLedger.shockThermalEnergyJoules += shockHeatingJoules;
    validBolideBalance.bolideLedger.deliveredKineticEnergyJoules += escapeWorkJoules + shockHeatingJoules;
    validBolideBalance.crustInternalEnergyJoules += shockHeatingJoules;
    const auto validBolideResult = planetColumns::verifyPlanetColumnBalancePair(beforeBalance, validBolideBalance,
                                                                                columns, intervalDurationSeconds);
    requireSimulationCondition(
        failures, validBolideResult.has_value(),
        "verifyPlanetColumnBalancePair accepts balanced bolide escape and kinetic-energy partition");

    // 6. Mechanical energy balance & dissipation/buoyancy ledger fault injections (scaled strictly to ~1e27 J
    //    mechanical scale so even 1e16 J unbudgeted GPE/KE faults are rejected rather than drowned in 1e31 J mantle).
    auto decreasedViscousDissipation = beforeBalance;
    decreasedViscousDissipation.cumulativeViscousMechanicalDissipationJoules -= 1.0e12;
    requireSimulationCondition(
        failures,
        !planetColumns::verifyPlanetColumnBalancePair(beforeBalance, decreasedViscousDissipation, columns,
                                                      intervalDurationSeconds)
             .has_value(),
        "verifyPlanetColumnBalancePair rejects decreasing viscous mechanical dissipation ledger");

    auto brokenMechanicalPartition = beforeBalance;
    brokenMechanicalPartition.cumulativeViscousMechanicalDissipationJoules += 1.0e18;
    brokenMechanicalPartition.cumulativeMechanicalToInternalWorkJoules += 0.5e18;
    brokenMechanicalPartition.lithosphericGravitationalPotentialEnergyJoules -= 0.5e18;
    brokenMechanicalPartition.mantleInternalEnergyJoules += 0.5e18;
    requireSimulationCondition(
        failures,
        !planetColumns::verifyPlanetColumnBalancePair(beforeBalance, brokenMechanicalPartition, columns,
                                                      intervalDurationSeconds)
             .has_value(),
        "verifyPlanetColumnBalancePair rejects broken viscous-minus-buoyancy mechanical partition");

    auto unbudgetedGpeFault = beforeBalance;
    unbudgetedGpeFault.lithosphericGravitationalPotentialEnergyJoules += 1.0e16;
    requireSimulationCondition(failures,
                               !planetColumns::verifyPlanetColumnBalancePair(beforeBalance, unbudgetedGpeFault, columns,
                                                                             intervalDurationSeconds)
                                    .has_value(),
                               "verifyPlanetColumnBalancePair rejects unbudgeted 1e16 J lithospheric GPE fault");

    // 7. Live PlanetColumns unreconciled lithosphere/keel/velocity mutations must be rejected by
    // verifyPlanetColumnStep.
    auto unbudgetedLidState = columns;
    unbudgetedLidState.lithosphereThicknessMeters[0U] =
        std::max(1000.0, unbudgetedLidState.lithosphereThicknessMeters[0U] + 5000.0);
    unbudgetedLidState.surfaceTemperatureKelvin[0U] = std::min(unbudgetedLidState.surfaceTemperatureKelvin[0U], 500.0);
    auto unbudgetedVelocityState = columns;
    unbudgetedVelocityState.plateVelocityEastMetersPerSecond[0U] = 50.0;
    requireSimulationCondition(
        failures,
        !planetColumns::verifyPlanetColumnStep(columns, unbudgetedLidState).has_value() &&
            !planetColumns::verifyPlanetColumnStep(columns, unbudgetedVelocityState).has_value(),
        "verifyPlanetColumnStep rejects unreconciled lithosphere thickness and plate kinetic energy mutations");
}

} // namespace

int runPlanetBalanceAndScreeningTests() {
    int failures = 0;
    checkMesoscaleFluenceScreeningLowSpeedAndZeroDensityGuards(failures);
    checkMultiSubstepPlanetBalancePairBolideAndEscapeVerification(failures);
    return failures;
}

} // namespace derivean::simulation::test
