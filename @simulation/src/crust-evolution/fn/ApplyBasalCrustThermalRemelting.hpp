#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/ApplyPressureGatedDelamination.hpp"
#include "crust-evolution/fn/EvaluateCrustRootAnatexis.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"
#include "crust-evolution/schema/CrustSubcycleRates.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustEvolution {

// Moho-interface Stefan energy-balance basal remelting of super-liquidus basaltic lower crust (Turcotte & Schubert
// 2014 Ch. 4; Davaille & Jaupart 1994; Solomatov 1995; Cohen et al. 1967; Pertermann & Hirschmann 2003; Yasuda et al.
// 1994):
//   q_basal = max(0, (T_m - T_c) / (R_sub + R_half)),
//   q_up_liquidus = max(0, (T_liquidus(P_base) - T_c) / R_half),
//   q_melt = (1 + R_half / (R_sub + R_rh)) * max(0, q_basal - q_up_liquidus),   dM/dt = -q_melt * A / L_f,
// where R_rh = R_bare * DeltaT_rh / max(DeltaT_rh, T_m - T_s) with DeltaT_rh = 2.24 * T_m^2 / T_act is the active
// sub-lithospheric convective sublayer resistance (prevents thick felsic lids from choking asthenospheric erosion).
// Exact C^0 vanishing at T_Moho = T_liquidus(P) in BOTH finite-step and dt -> 0 limits, C^0 across T_c = T_liquidus,
// T_c = T_m, and T_s = T_liquidus, strictly 0 for isothermal/inverted columns (T_m <= T_c), and non-decreasing in T_c
// up to T_liquidus. Distinct from solid arclogite delamination (0 solid restite, 0 felsic differentiation). Bounded by
// upper-mantle thermal energy above T_liquidus(P); bulk enthalpy transfer conserves total enthalpy dH_u = -dH_c on
// DeRivean's single shared bulk-silicate enthalpy curve (1,820-2,420 K vs basalt 1,438-1,663 K tracked under #405).
[[nodiscard]] inline bool applyBasalSuperLiquidusCrustRemelting(
    const secularThermal::SecularThermalCellState& thermal, double postTransportCrustTemperatureKelvin,
    double surfaceGravityMetersPerSecondSquared, double cellAreaSquareMeters, double inverseAreaPerSquareMeter,
    double subcycleDeltaSeconds, double clampedElapsedEndSeconds, bool coupled, double& availableMantleMassKilograms,
    double& newBasaltKilograms, double newContinentalKilograms, double clampedSedimentKilograms, double& newAgeMass,
    double& newCrustEnthalpyJoules, double& newBasaltRadiogenicKilograms, double& newUpperMantleMassKilograms,
    double& newUpperMantleEnthalpyJoules, double& newUpperMantleRadiogenicKilograms, double& slabCoolingDeltaJoules,
    CrustSubcycleRates& subcycleRates) noexcept {
    if (!areLocalRootThermalAndMantleInputsValid(thermal, surfaceGravityMetersPerSecondSquared, subcycleDeltaSeconds,
                                                 coupled, newUpperMantleMassKilograms, newUpperMantleEnthalpyJoules,
                                                 newUpperMantleRadiogenicKilograms)) {
        return false;
    }
    if (newBasaltKilograms <= 0.0) {
        return true;
    }
    const double initialTotalKilograms = newBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms;
    if (initialTotalKilograms <= minimumCrustMassColumnKilogramsPerSquareMeter * cellAreaSquareMeters) {
        return true;
    }
    const double felsicAndSedimentResistance =
        ((newContinentalKilograms * inverseAreaPerSquareMeter) /
         (continentalFelsicDensityKilogramsPerCubicMeter * continentalFelsicThermalConductivityWattsPerMeterKelvin)) +
        ((clampedSedimentKilograms * inverseAreaPerSquareMeter) /
         (sedimentDensityKilogramsPerCubicMeter * sedimentThermalConductivityWattsPerMeterKelvin));

    const auto evaluateInterfaceMeltingRateKilogramsPerSecond =
        [&](double candidateBasaltKilograms, double candidateCrustEnthalpyJoules, double candidateUpperMassKilograms,
            double candidateUpperEnthalpyJoules, double& liquidusTemperatureKelvinOutput,
            double& liveMantleTemperatureKelvinOutput) noexcept -> double {
        const double candidateTotal = candidateBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms;
        if (candidateBasaltKilograms <= 0.0 ||
            candidateTotal <= minimumCrustMassColumnKilogramsPerSquareMeter * cellAreaSquareMeters) {
            return 0.0;
        }
        const double liveCrustTemperature =
            coupled ? computeCrustMeanTemperatureFromMassAndEnthalpyKelvin(candidateTotal * inverseAreaPerSquareMeter,
                                                                           std::max(0.0, candidateCrustEnthalpyJoules) *
                                                                               inverseAreaPerSquareMeter,
                                                                           postTransportCrustTemperatureKelvin)
                    : postTransportCrustTemperatureKelvin;
        if (!std::isfinite(liveCrustTemperature)) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        if (liveCrustTemperature <= 0.0) {
            return 0.0;
        }
        const double liveMantleTemperature = coupled ? secularThermal::invertMantleTemperatureFromEnthalpyKelvin(
                                                           candidateUpperEnthalpyJoules / candidateUpperMassKilograms,
                                                           1.0, thermal.mantlePotentialTemperatureKelvin)
                                                     : thermal.mantlePotentialTemperatureKelvin;
        liveMantleTemperatureKelvinOutput = liveMantleTemperature;
        const double basaltThicknessMeters =
            (candidateBasaltKilograms * inverseAreaPerSquareMeter) / oceanicBasaltDensityKilogramsPerCubicMeter;
        double halfCrustResistance = 0.0;
        double subCrustMantleResistance = 0.0;
        double bareMantleResistance = 0.0;
        const double mohoTemperatureKelvin = evaluateCrustMohoThermalNetworkKelvin(
            thermal.surfaceTemperatureKelvin, liveCrustTemperature, liveMantleTemperature, basaltThicknessMeters,
            felsicAndSedimentResistance, surfaceGravityMetersPerSecondSquared, halfCrustResistance,
            subCrustMantleResistance, bareMantleResistance);
        if (!std::isfinite(mohoTemperatureKelvin)) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        const double basePressurePascals =
            (candidateTotal * inverseAreaPerSquareMeter) * surfaceGravityMetersPerSecondSquared;
        liquidusTemperatureKelvinOutput = computeDryMaficRootLiquidusTemperatureKelvin(basePressurePascals);
        if (liveMantleTemperature <= liveCrustTemperature || mohoTemperatureKelvin <= liquidusTemperatureKelvinOutput) {
            return 0.0;
        }
        const double totalBasalResistance = subCrustMantleResistance + halfCrustResistance;
        const double basalHeatFlux =
            totalBasalResistance > 0.0 ? ((liveMantleTemperature - liveCrustTemperature) / totalBasalResistance) : 0.0;
        const double upwardLiquidusConductiveFlux =
            (halfCrustResistance > 0.0 && liquidusTemperatureKelvinOutput > liveCrustTemperature)
                ? ((liquidusTemperatureKelvinOutput - liveCrustTemperature) / halfCrustResistance)
                : 0.0;
        const double conductiveMeltingExcessFlux = std::max(0.0, basalHeatFlux - upwardLiquidusConductiveFlux);
        constexpr double minimumConductiveConductance =
            secularThermal::lithosphereThermalConductivityWattsPerMeterKelvin /
            secularThermal::maximumThermalLithosphereThicknessMeters;
        const double bareConductance = bareMantleResistance > 0.0 ? (1.0 / bareMantleResistance) : 0.0;
        const double convectiveConductance = std::max(0.0, bareConductance - minimumConductiveConductance);
        const double rheologicalTemperatureScale = subLithosphericConvectiveRheologicalScaleFactor *
                                                   liveMantleTemperature * liveMantleTemperature /
                                                   secularThermal::mantleActivationTemperatureKelvin;
        const double mantleSurfaceTemperatureSpan =
            std::max(rheologicalTemperatureScale, liveMantleTemperature - thermal.surfaceTemperatureKelvin);
        const double activeSublayerConductance =
            minimumConductiveConductance +
            convectiveConductance * (mantleSurfaceTemperatureSpan / rheologicalTemperatureScale);
        const double activeConvectiveSublayerResistance =
            activeSublayerConductance > 0.0 ? (1.0 / activeSublayerConductance) : bareMantleResistance;
        const double effectiveMantleInterfaceResistance = subCrustMantleResistance + activeConvectiveSublayerResistance;
        const double twoResistorInterfaceAmplification =
            effectiveMantleInterfaceResistance > 0.0 ? (1.0 + halfCrustResistance / effectiveMantleInterfaceResistance)
                                                     : 1.0;
        const double netMeltingHeatFlux = twoResistorInterfaceAmplification * conductiveMeltingExcessFlux;
        return (netMeltingHeatFlux * cellAreaSquareMeters) / secularThermal::mantleSilicateLatentHeatJoulesPerKilogram;
    };

    double initialLiquidus = 0.0, initialMantleTemperature = 0.0;
    const double initialRate = evaluateInterfaceMeltingRateKilogramsPerSecond(
        newBasaltKilograms, newCrustEnthalpyJoules, newUpperMantleMassKilograms, newUpperMantleEnthalpyJoules,
        initialLiquidus, initialMantleTemperature);
    if (!std::isfinite(initialRate)) {
        return false;
    }
    if (initialRate <= 0.0) {
        return true;
    }

    constexpr int integrationSubstepCount = 4;
    const double substepSeconds = subcycleDeltaSeconds / static_cast<double>(integrationSubstepCount);
    const double currentAgeSeconds = std::clamp(newAgeMass / initialTotalKilograms, 0.0, clampedElapsedEndSeconds);
    for (int substepIndex = 0; substepIndex < integrationSubstepCount; ++substepIndex) {
        if (newBasaltKilograms <= 0.0) {
            break;
        }
        double startLiquidus = 0.0, startMantleTemperature = 0.0;
        const double startRate = evaluateInterfaceMeltingRateKilogramsPerSecond(
            newBasaltKilograms, newCrustEnthalpyJoules, newUpperMantleMassKilograms, newUpperMantleEnthalpyJoules,
            startLiquidus, startMantleTemperature);
        if (!std::isfinite(startRate)) {
            return false;
        }
        if (startRate <= 0.0) {
            break;
        }
        const double stepTotalKilograms = newBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms;
        const double crustSpecificEnthalpy =
            coupled ? (std::max(0.0, newCrustEnthalpyJoules) / stepTotalKilograms) : 0.0;
        const double fullPredictedRemoved = std::min(newBasaltKilograms, startRate * substepSeconds);
        double endLiquidus = 0.0, endMantleTemperature = 0.0;
        const double endRate = evaluateInterfaceMeltingRateKilogramsPerSecond(
            newBasaltKilograms - fullPredictedRemoved,
            coupled ? std::max(0.0, newCrustEnthalpyJoules - fullPredictedRemoved * crustSpecificEnthalpy) : 0.0,
            coupled ? (newUpperMantleMassKilograms + fullPredictedRemoved) : newUpperMantleMassKilograms,
            coupled ? (newUpperMantleEnthalpyJoules + fullPredictedRemoved * crustSpecificEnthalpy)
                    : newUpperMantleEnthalpyJoules,
            endLiquidus, endMantleTemperature);
        if (!std::isfinite(endRate)) {
            return false;
        }
        // Continuous C^0 Heun/trapezoidal average (2nd-order accurate, zero branch switching near liquidus).
        const double effectiveRate = 0.5 * (startRate + endRate);
        double remeltedBasaltKilograms = std::min(newBasaltKilograms, effectiveRate * substepSeconds);
        if (coupled) {
            const double liquidusMantleEnthalpy =
                newUpperMantleMassKilograms *
                secularThermal::computeMantleColumnEnthalpyJoulesPerSquareMeter(startLiquidus, 1.0);
            const double availableThermalEnergyJoules =
                std::max(0.0, newUpperMantleEnthalpyJoules - liquidusMantleEnthalpy);
            const double energyBoundKilograms =
                availableThermalEnergyJoules / secularThermal::mantleSilicateLatentHeatJoulesPerKilogram;
            remeltedBasaltKilograms = std::min(remeltedBasaltKilograms, energyBoundKilograms);
        }
        if (remeltedBasaltKilograms <= 0.0) {
            break;
        }
        if (coupled) {
            const double liveUpperSpecificEnthalpy = newUpperMantleEnthalpyJoules / newUpperMantleMassKilograms;
            const double remeltedEnthalpyJoules =
                std::max(0.0, newCrustEnthalpyJoules) * (remeltedBasaltKilograms / stepTotalKilograms);
            const bool entireBasaltMelts = (newBasaltKilograms - remeltedBasaltKilograms) <=
                                           minimumCrustMassColumnKilogramsPerSquareMeter * cellAreaSquareMeters;
            const double availableBasaltRadiogenic = std::max(0.0, newBasaltRadiogenicKilograms);
            const double remeltedRadiogenicKilograms =
                entireBasaltMelts ? availableBasaltRadiogenic
                                  : (availableBasaltRadiogenic * (remeltedBasaltKilograms / newBasaltKilograms));
            newCrustEnthalpyJoules -= remeltedEnthalpyJoules;
            newBasaltRadiogenicKilograms -= remeltedRadiogenicKilograms;
            newUpperMantleMassKilograms += remeltedBasaltKilograms;
            newUpperMantleEnthalpyJoules += remeltedEnthalpyJoules;
            newUpperMantleRadiogenicKilograms += remeltedRadiogenicKilograms;
            slabCoolingDeltaJoules += remeltedEnthalpyJoules - remeltedBasaltKilograms * liveUpperSpecificEnthalpy;
        }
        newBasaltKilograms -= remeltedBasaltKilograms;
        newAgeMass -= remeltedBasaltKilograms * currentAgeSeconds;
        availableMantleMassKilograms += remeltedBasaltKilograms;
        subcycleRates.basaltToMantleRecycledDeltaKilograms += remeltedBasaltKilograms;
    }
    return true;
}

} // namespace derivean::simulation::crustEvolution
