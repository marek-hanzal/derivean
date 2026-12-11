#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustEvolution {

// Dry peridotite adiabatic decompression melt-onset potential temperature at lithospheric lid-base pressure P_lid
// (Hirschmann 2000 Eq. 1: DeltaT_s(P) = 132.899*P - 5.104*P^2 across 0-10 GPa; Katz et al. 2003 Table 2; Turcotte &
// Schubert 2014): anchors to DeRivean's operational 1,423 K MORB onset at P = 0 (offset above Hirschmann's 1,393.81 K
// and Katz et al.'s 1,358.85 K; #405), converts via the exact thermodynamic adiabat exp(-alpha * P / (rho * c_p)), and
// continues along its positive C^1 tangent (+13.50 K/GPa) above Hirschmann's 10 GPa experimental bound.
[[nodiscard]] inline double computeLidBaseDecompressionMeltOnsetPotentialTemperatureKelvin(
    double lidBasePressurePascals) noexcept {
    if (!std::isfinite(lidBasePressurePascals) || lidBasePressurePascals <= 0.0) {
        return decompressionMeltOnsetPotentialTemperatureKelvin;
    }
    constexpr double adiabaticExponentPerPascal = secularThermal::mantleThermalExpansivityPerKelvin /
                                                  (tectonicPlates::lithosphereReferenceDensityKilogramsPerCubicMeter *
                                                   secularThermal::mantleSpecificHeatCapacityJoulesPerKilogramKelvin);
    const double quadraticLimitPascals = dryPeridotiteSolidusQuadraticValidityPressurePascals;
    if (lidBasePressurePascals <= quadraticLimitPascals) {
        const double inSituSolidusKelvin =
            decompressionMeltOnsetPotentialTemperatureKelvin +
            dryPeridotiteSolidusLinearPressureSlopeKelvinPerPascal * lidBasePressurePascals +
            dryPeridotiteSolidusQuadraticPressureSlopeKelvinPerPascalSquared * lidBasePressurePascals *
                lidBasePressurePascals;
        return inSituSolidusKelvin * std::exp(-adiabaticExponentPerPascal * lidBasePressurePascals);
    }
    const double limitSolidusKelvin = decompressionMeltOnsetPotentialTemperatureKelvin +
                                      dryPeridotiteSolidusLinearPressureSlopeKelvinPerPascal * quadraticLimitPascals +
                                      dryPeridotiteSolidusQuadraticPressureSlopeKelvinPerPascalSquared *
                                          quadraticLimitPascals * quadraticLimitPascals;
    const double limitSolidusSlopeKelvinPerPascal =
        dryPeridotiteSolidusLinearPressureSlopeKelvinPerPascal +
        2.0 * dryPeridotiteSolidusQuadraticPressureSlopeKelvinPerPascalSquared * quadraticLimitPascals;
    const double limitAdiabaticFactor = std::exp(-adiabaticExponentPerPascal * quadraticLimitPascals);
    const double valueAtLimitKelvin = limitSolidusKelvin * limitAdiabaticFactor;
    const double tangentSlopeKelvinPerPascal =
        (limitSolidusSlopeKelvinPerPascal - adiabaticExponentPerPascal * limitSolidusKelvin) * limitAdiabaticFactor;
    return valueAtLimitKelvin + tangentSlopeKelvinPerPascal * (lidBasePressurePascals - quadraticLimitPascals);
}

// Smooth C^1 crust-cover weight across crustVolatileSealingThicknessMeters (100 m, shared thermal-cover closure
// tracked under #405) so substrate solidity and plate thermal-age lid contributions vanish smoothly as crust mass -> 0.
[[nodiscard]] inline double computeCrustCoverWeight(double basaltMassPerSquareMeter,
                                                    double continentalMassPerSquareMeter,
                                                    double sedimentMassPerSquareMeter) noexcept {
    const double nominalThicknessMeters =
        (std::max(0.0, basaltMassPerSquareMeter) / oceanicBasaltDensityKilogramsPerCubicMeter) +
        (std::max(0.0, continentalMassPerSquareMeter) / continentalFelsicDensityKilogramsPerCubicMeter) +
        (std::max(0.0, sedimentMassPerSquareMeter) / sedimentDensityKilogramsPerCubicMeter);
    const double normalizedCover =
        std::clamp(nominalThicknessMeters / secularThermal::crustVolatileSealingThicknessMeters, 0.0, 1.0);
    return normalizedCover * normalizedCover * (3.0 - 2.0 * normalizedCover);
}

// Smooth, strictly monotone, equilibrium-preserving harmonic-mean implicit integrator for dM/dt = F(M) on [0, M_max]:
// each substep solves deltaM = h * 2*F(M)*F(M+deltaM)/(F(M)+F(M+deltaM)) via safeguarded secant-bisection (2nd-order
// accurate, C^0/C^1 continuous everywhere, strictly monotone in h/w/T_donor for non-increasing F, never skips or
// overshoots the first equilibrium F(M_eq) = 0, and checks the 100 m cover-transition boundary to bracket first zeros).
template <typename EvaluateFluxFunction>
[[nodiscard]] inline double integrateHotspotPlumeMassKilograms(double maximumExtractableKilograms,
                                                               double totalDurationSeconds,
                                                               double coverTransitionRemainingKilograms,
                                                               EvaluateFluxFunction&& evaluateFlux) noexcept {
    if (!std::isfinite(maximumExtractableKilograms) || maximumExtractableKilograms <= 0.0 ||
        !std::isfinite(totalDurationSeconds) || totalDurationSeconds <= 0.0) {
        return 0.0;
    }
    constexpr int integrationSubstepCount = 8;
    const double substepSeconds = totalDurationSeconds / static_cast<double>(integrationSubstepCount);
    double addedMassKilograms = 0.0;
    double startFlux = evaluateFlux(0.0);
    for (int substepIndex = 0; substepIndex < integrationSubstepCount; ++substepIndex) {
        const double remainingExtractable = maximumExtractableKilograms - addedMassKilograms;
        if (remainingExtractable <= 0.0 || !std::isfinite(startFlux) || startFlux <= 0.0) {
            break;
        }
        double cachedEndFlux = 0.0;
        const auto residual = [&](double deltaMass) noexcept {
            const double endFlux = evaluateFlux(addedMassKilograms + deltaMass);
            cachedEndFlux = (std::isfinite(endFlux) && endFlux > 0.0) ? endFlux : 0.0;
            if (cachedEndFlux <= 0.0) {
                return deltaMass;
            }
            const double harmonicFlux = (2.0 * startFlux * cachedEndFlux) / (startFlux + cachedEndFlux);
            return deltaMass - substepSeconds * harmonicFlux;
        };
        const double linearStepCap = std::min(remainingExtractable, startFlux * substepSeconds);
        double highDelta = linearStepCap;
        // Guard against jumping past an early zero inside the 0-100 m cover-weight transition.
        if (coverTransitionRemainingKilograms > addedMassKilograms &&
            (addedMassKilograms + highDelta) > coverTransitionRemainingKilograms) {
            const double deltaToCover = coverTransitionRemainingKilograms - addedMassKilograms;
            if (residual(deltaToCover) >= 0.0) {
                highDelta = deltaToCover;
            }
        }
        double highResidual = residual(highDelta);
        double highEndFlux = cachedEndFlux;
        while (highResidual < 0.0 && highDelta < remainingExtractable) {
            highDelta = std::min(remainingExtractable, 2.0 * highDelta);
            highResidual = residual(highDelta);
            highEndFlux = cachedEndFlux;
        }
        // Only a negative residual at the donor bound exhausts it. Zero is an exact
        // root even for a tiny constant-flux step well below the available mass.
        if (highResidual < 0.0) {
            addedMassKilograms = std::min(maximumExtractableKilograms, addedMassKilograms + remainingExtractable);
            break;
        }
        const double scaleTolerance = 1.0e-9 * std::max(1.0, highDelta);
        if (highResidual <= scaleTolerance) {
            addedMassKilograms = std::min(maximumExtractableKilograms, addedMassKilograms + highDelta);
            startFlux = highEndFlux;
            continue;
        }
        double lowDelta = 0.0;
        double lowResidual = -substepSeconds * startFlux;
        double substepAddedMass = 0.5 * (lowDelta + highDelta);
        double acceptedEndFlux = highEndFlux;
        int repeatedSide = 0;
        for (int iteration = 0; iteration < 32; ++iteration) {
            if ((highDelta - lowDelta) <= scaleTolerance) {
                substepAddedMass = 0.5 * (lowDelta + highDelta);
                break;
            }
            double candidateDelta = 0.5 * (lowDelta + highDelta);
            if ((iteration % 4) != 3 && highResidual > lowResidual) {
                const double secantDelta =
                    (lowDelta * highResidual - highDelta * lowResidual) / (highResidual - lowResidual);
                const double bracketMargin = 1.0e-9 * (highDelta - lowDelta);
                if (secantDelta > lowDelta + bracketMargin && secantDelta < highDelta - bracketMargin) {
                    candidateDelta = secantDelta;
                }
            }
            const double candidateResidual = residual(candidateDelta);
            acceptedEndFlux = cachedEndFlux;
            if (std::abs(candidateResidual) <= scaleTolerance) {
                substepAddedMass = candidateDelta;
                break;
            }
            if (candidateResidual < 0.0) {
                lowDelta = candidateDelta;
                lowResidual = candidateResidual;
                if (repeatedSide == -1) {
                    highResidual *= 0.5;
                }
                repeatedSide = -1;
            } else {
                highDelta = candidateDelta;
                highResidual = candidateResidual;
                if (repeatedSide == 1) {
                    lowResidual *= 0.5;
                }
                repeatedSide = 1;
            }
            substepAddedMass = 0.5 * (lowDelta + highDelta);
        }
        if (substepAddedMass <= 0.0) {
            break;
        }
        addedMassKilograms = std::min(maximumExtractableKilograms, addedMassKilograms + substepAddedMass);
        startFlux = acceptedEndFlux;
    }
    return addedMassKilograms;
}

} // namespace derivean::simulation::crustEvolution
