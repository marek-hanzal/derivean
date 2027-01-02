// Cohesive planetary step conservation verifier (356 lines): validates constituent mass, bolide momentum/energy
// partitioning, mechanical energy (GPE + KE) transfer/dissipation, and total internal + mechanical energy closure.
#include "planet-columns/fn/PlanetColumnBalance.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/PlanetColumnBalanceInternal.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <utility>

namespace derivean::simulation::planetColumns {
namespace {

[[nodiscard]] std::expected<void, std::string> verifyPlanetColumnEnergyBudget(
    const PlanetColumnBalance& beforeBalance, const PlanetColumnBalance& afterBalance, const PlanetColumns& after,
    const BolideStepConservationDeltas& bolideDeltas, double stepEscapedGasConstituents, double planetRadiusMeters,
    double stepDurationSeconds) {
    const auto& beforeBolide = beforeBalance.bolideLedger;
    const auto& afterBolide = afterBalance.bolideLedger;

    const double radiogenicInput = computeCompensatedScalarDelta(
        beforeBalance.cumulativeRadiogenicHeatJoules, beforeBalance.cumulativeRadiogenicHeatCompensationJoules,
        afterBalance.cumulativeRadiogenicHeatJoules, afterBalance.cumulativeRadiogenicHeatCompensationJoules);
    const double solarInput = computeCompensatedScalarDelta(
        beforeBalance.cumulativeSolarInputEnergyJoules, beforeBalance.cumulativeSolarInputEnergyCompensationJoules,
        afterBalance.cumulativeSolarInputEnergyJoules, afterBalance.cumulativeSolarInputEnergyCompensationJoules);
    const double bolideIncomingEnthalpy = computeCompensatedScalarDelta(
        beforeBolide.incomingEnthalpyJoules, beforeBolide.incomingEnthalpyCompensationJoules,
        afterBolide.incomingEnthalpyJoules, afterBolide.incomingEnthalpyCompensationJoules);
    const double bolideAtmosphericHeating = computeCompensatedScalarDelta(
        beforeBolide.atmosphericHeatingEnergyJoules, beforeBolide.atmosphericHeatingEnergyCompensationJoules,
        afterBolide.atmosphericHeatingEnergyJoules, afterBolide.atmosphericHeatingEnergyCompensationJoules);
    const double bolideShockThermal = computeCompensatedScalarDelta(
        beforeBolide.shockThermalEnergyJoules, beforeBolide.shockThermalEnergyCompensationJoules,
        afterBolide.shockThermalEnergyJoules, afterBolide.shockThermalEnergyCompensationJoules);
    const double bolideSeismic =
        computeCompensatedScalarDelta(beforeBolide.seismicEnergyJoules, beforeBolide.seismicEnergyCompensationJoules,
                                      afterBolide.seismicEnergyJoules, afterBolide.seismicEnergyCompensationJoules);
    const double bolideEjectaWork = computeCompensatedScalarDelta(
        beforeBolide.ejectaWorkEnergyJoules, beforeBolide.ejectaWorkEnergyCompensationJoules,
        afterBolide.ejectaWorkEnergyJoules, afterBolide.ejectaWorkEnergyCompensationJoules);
    const double bolideDeliveredKineticEnergy = computeCompensatedScalarDelta(
        beforeBolide.deliveredKineticEnergyJoules, beforeBolide.deliveredKineticEnergyCompensationJoules,
        afterBolide.deliveredKineticEnergyJoules, afterBolide.deliveredKineticEnergyCompensationJoules);
    const double radiatedOutput = computeCompensatedScalarDelta(
        beforeBalance.cumulativeRadiatedEnergyJoules, beforeBalance.cumulativeRadiatedEnergyCompensationJoules,
        afterBalance.cumulativeRadiatedEnergyJoules, afterBalance.cumulativeRadiatedEnergyCompensationJoules);
    const double escapedAtmosphericEnergy =
        afterBalance.cumulativeEscapedAtmosphericEnergyJoules - beforeBalance.cumulativeEscapedAtmosphericEnergyJoules;
    const double stepMechanicalToInternalWork =
        computeCompensatedScalarDelta(beforeBalance.cumulativeMechanicalToInternalWorkJoules,
                                      beforeBalance.cumulativeMechanicalToInternalWorkCompensationJoules,
                                      afterBalance.cumulativeMechanicalToInternalWorkJoules,
                                      afterBalance.cumulativeMechanicalToInternalWorkCompensationJoules);
    const double stepViscousMechanicalDissipation =
        computeCompensatedScalarDelta(beforeBalance.cumulativeViscousMechanicalDissipationJoules,
                                      beforeBalance.cumulativeViscousMechanicalDissipationCompensationJoules,
                                      afterBalance.cumulativeViscousMechanicalDissipationJoules,
                                      afterBalance.cumulativeViscousMechanicalDissipationCompensationJoules);
    const double stepBuoyancyMechanicalWork =
        computeCompensatedScalarDelta(beforeBalance.cumulativeBuoyancyMechanicalWorkJoules,
                                      beforeBalance.cumulativeBuoyancyMechanicalWorkCompensationJoules,
                                      afterBalance.cumulativeBuoyancyMechanicalWorkJoules,
                                      afterBalance.cumulativeBuoyancyMechanicalWorkCompensationJoules);
    if (radiogenicInput < -1.0 || solarInput < -1.0 || bolideIncomingEnthalpy < -1.0 ||
        bolideAtmosphericHeating < -1.0 || bolideShockThermal < -1.0 || bolideSeismic < -1.0 ||
        bolideEjectaWork < -1.0 || bolideDeltas.escapedEnergyJoules < -1.0 ||
        bolideDeltas.atmosphericEscapeKineticEnergyJoules < -1.0 || bolideDeliveredKineticEnergy < -1.0 ||
        radiatedOutput < -1.0 || escapedAtmosphericEnergy < -1.0 || stepViscousMechanicalDissipation < -1.0 ||
        stepBuoyancyMechanicalWork < -1.0) {
        return std::unexpected("Cumulative planetary energy ledger decreased across a step");
    }

    // Verify mechanical dissipation/buoyancy partition identity (Phi - W == mechanical-to-internal transfer) and strict
    // local mechanical energy closure (Delta E_GPE + Delta E_KE + W_mech->int == 0) scaled strictly to the mechanical
    // energy budget (~1e27 J) rather than the ~1e31 J mantle thermal reservoir so unbudgeted lithospheric GPE or KE
    // faults are immediately rejected.
    const double cumulativeViscousDissipation = afterBalance.cumulativeViscousMechanicalDissipationJoules +
                                                afterBalance.cumulativeViscousMechanicalDissipationCompensationJoules;
    const double cumulativeBuoyancyWork = afterBalance.cumulativeBuoyancyMechanicalWorkJoules +
                                          afterBalance.cumulativeBuoyancyMechanicalWorkCompensationJoules;
    const double cumulativeMechanicalToInternal = afterBalance.cumulativeMechanicalToInternalWorkJoules +
                                                  afterBalance.cumulativeMechanicalToInternalWorkCompensationJoules;
    const double cumulativeMechanicalLedgerScaleJoules =
        std::max({std::abs(cumulativeViscousDissipation), std::abs(cumulativeBuoyancyWork),
                  std::abs(cumulativeMechanicalToInternal), 1.0});
    const double stepMechanicalPartitionScaleJoules = std::max(
        {stepViscousMechanicalDissipation, stepBuoyancyMechanicalWork, std::abs(stepMechanicalToInternalWork), 1.0});
    const double cumulativeMechanicalPartitionResidual =
        std::abs((cumulativeViscousDissipation - cumulativeBuoyancyWork) - cumulativeMechanicalToInternal);
    const double stepMechanicalPartitionResidual =
        std::abs((stepViscousMechanicalDissipation - stepBuoyancyMechanicalWork) - stepMechanicalToInternalWork);
    if (cumulativeMechanicalPartitionResidual > 1.0e-12 * cumulativeMechanicalLedgerScaleJoules + 1.0 ||
        stepMechanicalPartitionResidual >
            1.0e-12 * stepMechanicalPartitionScaleJoules + 1.0e-13 * cumulativeMechanicalLedgerScaleJoules + 1.0) {
        return std::unexpected(std::format(
            "Mechanical dissipation/buoyancy ledger partition violated: step residual {:.6e} J, cumulative {:.6e} J",
            stepMechanicalPartitionResidual, cumulativeMechanicalPartitionResidual));
    }

    const double gravitationalPotentialEnergyChange =
        computeCompensatedScalarDelta(beforeBalance.lithosphericGravitationalPotentialEnergyJoules,
                                      beforeBalance.lithosphericGravitationalPotentialEnergyCompensationJoules,
                                      afterBalance.lithosphericGravitationalPotentialEnergyJoules,
                                      afterBalance.lithosphericGravitationalPotentialEnergyCompensationJoules);
    const double lithosphericKineticEnergyChange =
        afterBalance.lithosphericKineticEnergyJoules - beforeBalance.lithosphericKineticEnergyJoules;
    const double mantleKineticEnergyChange =
        afterBalance.mantleKineticEnergyJoules - beforeBalance.mantleKineticEnergyJoules;
    world::CompensatedSum mechanicalEnergyChangeSum{};
    world::accumulate(mechanicalEnergyChangeSum, gravitationalPotentialEnergyChange);
    world::accumulate(mechanicalEnergyChangeSum, lithosphericKineticEnergyChange);
    world::accumulate(mechanicalEnergyChangeSum, mantleKineticEnergyChange);
    const double mechanicalEnergyChange = world::combined(mechanicalEnergyChangeSum);

    const double storedMechanicalEnergyScaleJoules =
        std::max({std::abs(beforeBalance.lithosphericGravitationalPotentialEnergyJoules),
                  std::abs(afterBalance.lithosphericGravitationalPotentialEnergyJoules), 1.0}) +
        std::max({beforeBalance.lithosphericKineticEnergyJoules, afterBalance.lithosphericKineticEnergyJoules, 0.0}) +
        std::max({beforeBalance.mantleKineticEnergyJoules, afterBalance.mantleKineticEnergyJoules, 0.0});
    const double stepMechanicalWorkScaleJoules =
        stepViscousMechanicalDissipation + stepBuoyancyMechanicalWork + std::abs(mechanicalEnergyChange);
    const double mechanicalEnergyResidualJoules = std::abs(mechanicalEnergyChange + stepMechanicalToInternalWork);
    const double mechanicalEnergyToleranceJoules =
        std::max(1.0e6, 1.0e-13 * storedMechanicalEnergyScaleJoules + 1.0e-13 * stepMechanicalWorkScaleJoules +
                            1.0e-14 * cumulativeMechanicalLedgerScaleJoules);
    if (mechanicalEnergyResidualJoules > mechanicalEnergyToleranceJoules) {
        return std::unexpected(std::format(
            "Mechanical energy balance violated: deltaMech {:.6e} J, mechToInternal {:.6e} J, residual {:.6e} J "
            "(tolerance {:.6e} J)",
            mechanicalEnergyChange, stepMechanicalToInternalWork, mechanicalEnergyResidualJoules,
            mechanicalEnergyToleranceJoules));
    }

    // Reconcile impact-driven atmospheric escape mass against both constituent escape ledgers (must not exceed total
    // escaped atmospheric gas) and gravitational mechanical escape work (E_atm == m_atm * g * R_p).
    const double cumulativeEscapedGasConstituents =
        afterBalance.cumulativeEscapedWaterMassKilograms + afterBalance.cumulativeEscapedCarbonDioxideMassKilograms +
        afterBalance.cumulativeEscapedNitrogenMassKilograms + afterBalance.cumulativeEscapedOxygenMassKilograms +
        afterBalance.cumulativeEscapedSilicateVaporMassKilograms;
    const double cumulativeBolideAtmosphericEscapeMass = afterBolide.totalAtmosphericEscapeMassKilograms();
    if (cumulativeBolideAtmosphericEscapeMass >
            cumulativeEscapedGasConstituents * (1.0 + massConservationRelativeTolerance) + 1.0e-6 ||
        bolideDeltas.atmosphericEscapeMassKilograms >
            stepEscapedGasConstituents * (1.0 + massConservationRelativeTolerance) +
                1.0e-12 * std::max(cumulativeEscapedGasConstituents, 1.0)) {
        return std::unexpected("Bolide impact atmospheric escape mass exceeds escaped gas constituent ledgers");
    }
    const double specificEscapeEnergyJoulesPerKilogram =
        std::clamp(after.parameters.surfaceGravityMetersPerSecondSquared, 0.1, 100.0) * planetRadiusMeters;
    const double cumulativeBolideAtmosphericEscapeWork = afterBolide.totalAtmosphericEscapeKineticEnergyJoules();
    const double expectedCumulativeAtmosphericEscapeWork =
        cumulativeBolideAtmosphericEscapeMass * specificEscapeEnergyJoulesPerKilogram;
    const double expectedStepAtmosphericEscapeWork =
        bolideDeltas.atmosphericEscapeMassKilograms * specificEscapeEnergyJoulesPerKilogram;
    const double cumulativeAtmosphericEscapeWorkScale =
        std::max({cumulativeBolideAtmosphericEscapeWork, expectedCumulativeAtmosphericEscapeWork, 1.0});
    const double stepAtmosphericEscapeWorkScale =
        std::max({bolideDeltas.atmosphericEscapeKineticEnergyJoules, expectedStepAtmosphericEscapeWork, 1.0});
    if (std::abs(cumulativeBolideAtmosphericEscapeWork - expectedCumulativeAtmosphericEscapeWork) >
            energyConservationRelativeTolerance * cumulativeAtmosphericEscapeWorkScale + 1.0 ||
        std::abs(bolideDeltas.atmosphericEscapeKineticEnergyJoules - expectedStepAtmosphericEscapeWork) >
            energyConservationRelativeTolerance * stepAtmosphericEscapeWorkScale +
                1.0e-12 * cumulativeAtmosphericEscapeWorkScale + 1.0) {
        return std::unexpected("Bolide impact atmospheric escape mass disagrees with mechanical escape work ledger");
    }

    // Verify 100% bolide kinetic-energy partition closure on both the cumulative ledger (free of subtraction noise)
    // and the step increment (accounting for IEEE-754 ULP cancellation when step KE << cumulative Hadean KE).
    const double cumulativeDeliveredBolideKineticEnergy = afterBolide.totalDeliveredKineticEnergyJoules();
    const double cumulativePartitionedBolideKineticEnergy =
        afterBolide.totalAtmosphericHeatingEnergyJoules() + afterBolide.totalShockThermalEnergyJoules() +
        afterBolide.totalSeismicEnergyJoules() + afterBolide.totalEjectaWorkEnergyJoules() +
        afterBolide.totalEscapedEnergyJoules() + cumulativeBolideAtmosphericEscapeWork;
    const double cumulativeBolideKineticResidual =
        std::abs(cumulativeDeliveredBolideKineticEnergy - cumulativePartitionedBolideKineticEnergy);
    const double cumulativeBolideKineticScale =
        std::max({cumulativeDeliveredBolideKineticEnergy, cumulativePartitionedBolideKineticEnergy, 1.0});
    const double partitionedBolideKineticEnergy = bolideAtmosphericHeating + bolideShockThermal + bolideSeismic +
                                                  bolideEjectaWork + bolideDeltas.escapedEnergyJoules +
                                                  bolideDeltas.atmosphericEscapeKineticEnergyJoules;
    const double bolideKineticResidual = std::abs(bolideDeliveredKineticEnergy - partitionedBolideKineticEnergy);
    const double bolideKineticTolerance =
        energyConservationRelativeTolerance *
            std::max({bolideDeliveredKineticEnergy, partitionedBolideKineticEnergy, 1.0}) +
        1.0e-13 * cumulativeBolideKineticScale;
    if (cumulativeBolideKineticResidual > energyConservationRelativeTolerance * cumulativeBolideKineticScale ||
        bolideKineticResidual > bolideKineticTolerance) {
        return std::unexpected(std::format(
            "Bolide kinetic-energy partition violated: step residual {:.6e} J (tol {:.6e} J), cumulative residual "
            "{:.6e} J",
            bolideKineticResidual, bolideKineticTolerance, cumulativeBolideKineticResidual));
    }

    // Account for 100% of non-escaping bolide kinetic energy inside planetary internal energy using 106-bit
    // compensated reservoir deltas so subtracting ~1.9e31 J core+mantle totals never discards short-step energy
    // changes below 1 ULP (~4.2e15 J).
    const double coreEnergyChange = computeCompensatedScalarDelta(
        beforeBalance.coreInternalEnergyJoules, beforeBalance.coreInternalEnergyCompensationJoules,
        afterBalance.coreInternalEnergyJoules, afterBalance.coreInternalEnergyCompensationJoules);
    const double mantleEnergyChange = computeCompensatedScalarDelta(
        beforeBalance.mantleInternalEnergyJoules, beforeBalance.mantleInternalEnergyCompensationJoules,
        afterBalance.mantleInternalEnergyJoules, afterBalance.mantleInternalEnergyCompensationJoules);
    const double crustEnergyChange = computeCompensatedScalarDelta(
        beforeBalance.crustInternalEnergyJoules, beforeBalance.crustInternalEnergyCompensationJoules,
        afterBalance.crustInternalEnergyJoules, afterBalance.crustInternalEnergyCompensationJoules);
    const double volatileEnergyChange = afterBalance.volatileAndAtmosphereInternalEnergyJoules -
                                        beforeBalance.volatileAndAtmosphereInternalEnergyJoules;

    world::CompensatedSum internalEnergyChangeSum{};
    world::accumulate(internalEnergyChangeSum, coreEnergyChange);
    world::accumulate(internalEnergyChangeSum, mantleEnergyChange);
    world::accumulate(internalEnergyChangeSum, crustEnergyChange);
    world::accumulate(internalEnergyChangeSum, volatileEnergyChange);
    const double internalEnergyChange = world::combined(internalEnergyChangeSum);

    world::CompensatedSum expectedEnergyChangeSum{};
    world::accumulate(expectedEnergyChangeSum, radiogenicInput);
    world::accumulate(expectedEnergyChangeSum, solarInput);
    world::accumulate(expectedEnergyChangeSum, bolideIncomingEnthalpy);
    world::accumulate(expectedEnergyChangeSum, bolideAtmosphericHeating);
    world::accumulate(expectedEnergyChangeSum, bolideShockThermal);
    world::accumulate(expectedEnergyChangeSum, bolideSeismic);
    world::accumulate(expectedEnergyChangeSum, bolideEjectaWork);
    world::accumulate(expectedEnergyChangeSum, -radiatedOutput);
    world::accumulate(expectedEnergyChangeSum, -escapedAtmosphericEnergy);
    const double expectedExternalEnergyChange = world::combined(expectedEnergyChangeSum);

    world::CompensatedSum totalEnergyChangeSum{};
    world::accumulate(totalEnergyChangeSum, internalEnergyChange);
    world::accumulate(totalEnergyChangeSum, mechanicalEnergyChange);
    const double totalEnergyChange = world::combined(totalEnergyChangeSum);

    const double totalEnergyResidualJoules = std::abs(totalEnergyChange - expectedExternalEnergyChange);
    const double internalEnergyResidualJoules =
        std::abs((internalEnergyChange - expectedExternalEnergyChange) - stepMechanicalToInternalWork);
    constexpr double deepTimeMantleStoredEnergyRelativeTolerance = 1.0e-13;
    constexpr double crustAndVolatileStoredEnergyRelativeTolerance = 1.0e-15;
    constexpr double stepEnergyExchangeRelativeTolerance = 2.0e-13;
    constexpr double minimumAbsoluteEnergyToleranceJoules = 1.0e12;
    const double storedMantleEnergyScaleJoules = std::max(
        {std::abs(beforeBalance.mantleInternalEnergyJoules), std::abs(afterBalance.mantleInternalEnergyJoules), 1.0});
    const double storedCrustAndVolatileScaleJoules =
        std::max({std::abs(beforeBalance.crustInternalEnergyJoules), std::abs(afterBalance.crustInternalEnergyJoules),
                  1.0}) +
        std::max({std::abs(beforeBalance.volatileAndAtmosphereInternalEnergyJoules),
                  std::abs(afterBalance.volatileAndAtmosphereInternalEnergyJoules), 1.0});
    const double stepEnergyExchangeScaleJoules =
        std::abs(radiogenicInput) + std::abs(solarInput) + std::abs(bolideIncomingEnthalpy) +
        std::abs(bolideAtmosphericHeating) + std::abs(bolideShockThermal) + std::abs(bolideSeismic) +
        std::abs(bolideEjectaWork) + std::abs(radiatedOutput) + std::abs(escapedAtmosphericEnergy) +
        stepViscousMechanicalDissipation + stepBuoyancyMechanicalWork;
    // Activity-aware IEEE-754 rounding bound across reservoirs derived strictly from physical mantle heat fluxes:
    // - Core is 106-bit compensated (negligible rounding).
    // - Each mantle column update E_i + delta_i incurs float64 rounding error <= min(|delta_i|, 0.5 * ulp(E_i)).
    //   Heating columns (delta_i > 0) and cooling columns (delta_i < 0) round with opposite signs, so the global
    //   mantle quantization residual is physically bounded by max(mantle heat sources, mantle basal sinks) computed
    //   from the planet's actual basal heat power sum(|q_basal| * A) * dt (zero Earth-specific solar-ratio heuristic)
    //   and capped at the Deep-Time stored mantle rounding scale.
    // - Crust (~1e28-1e29 J) and volatile (~1e27 J) reservoirs incur <= 1e-15 * E_crust_volatile.
    double effectiveDurationSeconds =
        (std::isfinite(stepDurationSeconds) && stepDurationSeconds > 0.0)
            ? stepDurationSeconds
            : std::max(0.0, afterBalance.maximumCrustAgeSeconds - beforeBalance.maximumCrustAgeSeconds);
    if (!(effectiveDurationSeconds > 0.0) && (radiatedOutput > solarInput) &&
        afterBalance.totalNetSurfaceHeatPowerWatts > 0.0) {
        effectiveDurationSeconds = (radiatedOutput - solarInput) / afterBalance.totalNetSurfaceHeatPowerWatts;
    }
    const double basalHeatPowerWatts =
        std::max(beforeBalance.totalAbsoluteBasalHeatPowerWatts, afterBalance.totalAbsoluteBasalHeatPowerWatts);
    const double estimatedBasalExchangeJoules =
        effectiveDurationSeconds > 0.0 ? (basalHeatPowerWatts * effectiveDurationSeconds) : 0.0;
    const double crustMantleInternalTransferJoules =
        (crustEnergyChange * mantleEnergyChange < 0.0)
            ? std::min(std::abs(crustEnergyChange), std::abs(mantleEnergyChange))
            : 0.0;
    const double mantleHeatSourcesJoules =
        radiogenicInput + std::max(0.0, -coreEnergyChange) + bolideShockThermal + bolideIncomingEnthalpy;
    const double mantleHeatSinksJoules = 1.25 * estimatedBasalExchangeJoules + std::max(0.0, coreEnergyChange);
    const double independentMantleFluxDriverJoules = std::max(mantleHeatSourcesJoules, mantleHeatSinksJoules);
    const double mantleRoundingToleranceJoules =
        std::max(std::min(deepTimeMantleStoredEnergyRelativeTolerance * storedMantleEnergyScaleJoules,
                          independentMantleFluxDriverJoules),
                 std::min(crustAndVolatileStoredEnergyRelativeTolerance * storedMantleEnergyScaleJoules,
                          crustMantleInternalTransferJoules));
    const double crustAndVolatileRoundingToleranceJoules =
        crustAndVolatileStoredEnergyRelativeTolerance * storedCrustAndVolatileScaleJoules;
    const double stepExchangeToleranceJoules = stepEnergyExchangeRelativeTolerance * stepEnergyExchangeScaleJoules;
    const double energyToleranceJoules =
        std::max(minimumAbsoluteEnergyToleranceJoules,
                 mantleRoundingToleranceJoules + crustAndVolatileRoundingToleranceJoules + stepExchangeToleranceJoules);
    if (totalEnergyResidualJoules > energyToleranceJoules ||
        internalEnergyResidualJoules > energyToleranceJoules + mechanicalEnergyToleranceJoules) {
        return std::unexpected(std::format(
            "Energy conservation violated: total residual {:.6e} J, internal residual {:.6e} J (tolerance {:.6e} J, "
            "mantle scale {:.6e} J, step exchange {:.6e} J)",
            totalEnergyResidualJoules, internalEnergyResidualJoules, energyToleranceJoules,
            storedMantleEnergyScaleJoules, stepEnergyExchangeScaleJoules));
    }
    return {};
}

} // namespace

std::expected<void, std::string> verifyPlanetColumnBalancePair(const PlanetColumnBalance& beforeBalance,
                                                               const PlanetColumnBalance& afterBalance,
                                                               const PlanetColumns& after, double stepDurationSeconds) {
    const double planetRadiusMeters = std::max(after.parameters.referenceRadiusMeters, 1.0);

    auto bolideDeltas = detail::verifyBolideMassAndMomentumStep(beforeBalance, afterBalance, planetRadiusMeters);
    if (!bolideDeltas) {
        return std::unexpected(std::move(bolideDeltas.error()));
    }
    auto stepEscapedGasConstituents = detail::verifyConstituentMassStep(beforeBalance, afterBalance, *bolideDeltas);
    if (!stepEscapedGasConstituents) {
        return std::unexpected(std::move(stepEscapedGasConstituents.error()));
    }
    return verifyPlanetColumnEnergyBudget(beforeBalance, afterBalance, after, *bolideDeltas,
                                          *stepEscapedGasConstituents, planetRadiusMeters, stepDurationSeconds);
}

std::expected<void, std::string> verifyPlanetColumnStepFromBalance(const PlanetColumnBalance& beforeBalance,
                                                                   const PlanetColumns& after,
                                                                   core::WorkQueue* workQueue,
                                                                   PlanetColumnBalance* outAfterBalance,
                                                                   double stepDurationSeconds) {
    auto validatedBalance = validateAndComputePlanetColumnBalance(after, workQueue);
    if (!validatedBalance) {
        return std::unexpected(std::move(validatedBalance.error()));
    }
    const auto& afterBalance = *validatedBalance;
    if (auto verified = verifyPlanetColumnBalancePair(beforeBalance, afterBalance, after, stepDurationSeconds);
        !verified) {
        return verified;
    }
    if (outAfterBalance != nullptr) {
        *outAfterBalance = afterBalance;
    }
    return {};
}

std::expected<void, std::string> verifyPlanetColumnStep(const PlanetColumns& before, const PlanetColumns& after,
                                                        core::WorkQueue* workQueue,
                                                        PlanetColumnBalance* outAfterBalance,
                                                        double stepDurationSeconds) {
    if (before.grid != after.grid || before.columnCount() != after.columnCount()) {
        return std::unexpected("PlanetColumns carrier grid changed across a committed step");
    }
    const auto beforeBalance = computePlanetColumnBalance(before, workQueue);
    return verifyPlanetColumnStepFromBalance(beforeBalance, after, workQueue, outAfterBalance, stepDurationSeconds);
}

} // namespace derivean::simulation::planetColumns
