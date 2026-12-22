#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::simulation::columnTectonics {

// Lateral-backstop-confined hydrostatic magmatic felsic ceiling (Stern 2002 Sec. 6; Profeta et al. 2015 Fig. 1;
// Ryan 1987): transitions smoothly from 18 km felsic (~25 km total crust with 7 km mafic base) for unconfined
// intra-oceanic island arcs to 30 km felsic (~37 km total crust) for continental-margin arcs backed by mature
// >= 27 km continental platforms.
[[nodiscard]] inline double computeConfinedMagmaticFelsicCeilingMeters(
    double neighborMeanFelsicThicknessMeters) noexcept {
    const double backingRatio =
        std::clamp(neighborMeanFelsicThicknessMeters / continentalPlatformBaseThicknessMeters, 0.0, 1.0);
    const double smoothBacking = backingRatio * backingRatio * (3.0 - 2.0 * backingRatio);
    return unconfinedMagmaticFelsicCeilingMeters +
           smoothBacking * (confinedMagmaticFelsicCeilingMeters - unconfinedMagmaticFelsicCeilingMeters);
}

// Monotonic crust-recycling mobility factor in [intactInteriorCrustRecyclingMobility, 1.0] (Ito & Kennedy 1971;
// Rapp & Watson 1995; Stern 2002): intact shallow plate interiors relax 4x slower (tau / 0.25 = 16 Myr) so drifting
// hotspot volcanic chains persist across basins, while damaged convergent boundaries (brittleDamage >= 0.25) and
// deep Moho eclogite roots (24-34 km total crust, ~0.68-0.95 GPa) recycle at full 4 Myr rate.
[[nodiscard]] inline double computeCrustRecyclingMobility(double brittleDamage,
                                                          double totalCrustThicknessMeters) noexcept {
    const double damageRatio = std::clamp(brittleDamage / recyclingBoundaryDamageScale, 0.0, 1.0);
    const double damageWeight = damageRatio * damageRatio * (3.0 - 2.0 * damageRatio);
    const double deepMohoRatio = std::clamp((totalCrustThicknessMeters - deepMohoEclogiteTotalCrustThresholdMeters) /
                                                std::max(deepMohoEclogiteTotalCrustRampMeters, 1.0),
                                            0.0, 1.0);
    const double deepMohoWeight = deepMohoRatio * deepMohoRatio * (3.0 - 2.0 * deepMohoRatio);
    const double activeWeight = std::max(damageWeight, deepMohoWeight);
    return intactInteriorCrustRecyclingMobility + (1.0 - intactInteriorCrustRecyclingMobility) * activeWeight;
}

// Piece-wise continuous lithostatic overburden pressure [Pa] at depth z through mafic crust, felsic crust, and
// upper mantle (strictly proportional to local planetary gravity).
[[nodiscard]] inline double computeLithostaticPressurePascals(double depthMeters, double basaltThicknessMeters,
                                                              double felsicThicknessMeters,
                                                              double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!(depthMeters > 0.0) || !(surfaceGravityMetersPerSecondSquared > 0.0)) {
        return 0.0;
    }
    const double felsicColumn = std::min(depthMeters, std::max(0.0, felsicThicknessMeters));
    const double remainingAfterFelsic = std::max(0.0, depthMeters - felsicColumn);
    const double basaltColumn = std::min(remainingAfterFelsic, std::max(0.0, basaltThicknessMeters));
    const double mantleColumn = std::max(0.0, remainingAfterFelsic - basaltColumn);
    const double columnMassPerArea = felsicColumn * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter +
                                     basaltColumn * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter +
                                     mantleColumn * planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    return columnMassPerArea * surfaceGravityMetersPerSecondSquared;
}

// Local anhydrous peridotite adiabatic decompression melt column thickness [m] (McKenzie & Bickle 1988; White &
// McKenzie 1995; Katz, Spiegelman & Langmuir 2003 Table 2 via catalog forsteriteEquationOfState; Stolper, Walker,
// Hager & Hays 1981 3.5 GPa basalt-melt neutral buoyancy): integrates partial melt fraction
// F(z) = min(F_cpx_max, (T_ad(z) - T_sol(P(z))) / ((T_liq(P(z)) - T_sol(P(z))) + L/c_p)) strictly over the
// super-solidus upwelling interval [H_lid, min(z_sol, z_3.5GPa)]. Returns exact 0.0 m whenever T_ad(H_lid) <=
// T_sol(P(H_lid)) (sub-solidus).
[[nodiscard]] inline double computeAdiabaticDecompressionMeltMeters(
    double mantlePotentialTemperatureKelvin, double effectiveThermalLidMeters, double basaltThicknessMeters,
    double felsicThicknessMeters, double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!(mantlePotentialTemperatureKelvin > 0.0) || !(surfaceGravityMetersPerSecondSquared > 0.0) ||
        !(effectiveThermalLidMeters >= 0.0)) {
        return 0.0;
    }

    const auto& mantleEquation = thermodynamics::forsteriteEquationOfState;
    const double adiabatExponentPerMeter =
        (mantleEquation.thermalExpansionCoefficientPerKelvin * surfaceGravityMetersPerSecondSquared) /
        mantleEquation.specificHeatCapacityJoulesPerKilogramKelvin;
    const double latentTemperatureShiftKelvin =
        mantleEquation.latentHeatOfFusionJoulesPerKilogram / mantleEquation.specificHeatCapacityJoulesPerKilogramKelvin;

    const auto evaluateTemperatureDifferenceKelvin = [&](double depthMeters) noexcept -> double {
        const double pressurePascals = computeLithostaticPressurePascals(
            depthMeters, basaltThicknessMeters, felsicThicknessMeters, surfaceGravityMetersPerSecondSquared);
        const double solidusKelvin = thermodynamics::solidusTemperatureKelvin(mantleEquation, pressurePascals);
        const double adiabaticKelvin =
            mantlePotentialTemperatureKelvin * std::exp(adiabatExponentPerMeter * depthMeters);
        return solidusKelvin - adiabaticKelvin;
    };

    // Strict local solidus check at the base of the thermal lithospheric lid (zero sub-solidus melting).
    const double lowValueStart = evaluateTemperatureDifferenceKelvin(effectiveThermalLidMeters);
    if (!(lowValueStart < 0.0)) {
        return 0.0;
    }

    // Basalt-melt neutral-buoyancy pressure ceiling (3.5 GPa, ~108 km on Earth; Stolper, Walker, Hager & Hays 1981),
    // scaled automatically by local planetary gravity.
    const double maximumSearchDepthMeters = std::min(
        1'500'000.0, std::max(effectiveThermalLidMeters, decompressionMeltMaximumPressurePascals /
                                                             (mantleEquation.referenceDensityKilogramsPerCubicMeter *
                                                              surfaceGravityMetersPerSecondSquared)));

    double solidusDepthMeters = maximumSearchDepthMeters;
    const double highValueStart = evaluateTemperatureDifferenceKelvin(maximumSearchDepthMeters);
    if (highValueStart > 0.0) {
        // Safeguarded Illinois / secant-bisection root finder on the smooth monotonic solidus-adiabat crossing:
        // reaches < 1e-2 m precision in ~5-6 evaluations instead of 24 bisections.
        double lowDepth = effectiveThermalLidMeters;
        double highDepth = maximumSearchDepthMeters;
        double lowValue = lowValueStart;
        double highValue = highValueStart;
        for (int iteration = 0; iteration < 16; ++iteration) {
            if ((highDepth - lowDepth) <= 1.0e-2) {
                break;
            }
            const double spanValue = highValue - lowValue;
            double candidate = 0.5 * (lowDepth + highDepth);
            if (spanValue > 1.0e-12) {
                const double secantDepth = lowDepth - lowValue * ((highDepth - lowDepth) / spanValue);
                const double margin = 0.05 * (highDepth - lowDepth);
                if (secantDepth > lowDepth + margin && secantDepth < highDepth - margin) {
                    candidate = secantDepth;
                }
            }
            const double candidateValue = evaluateTemperatureDifferenceKelvin(candidate);
            if (std::abs(candidateValue) <= 1.0e-6) {
                lowDepth = candidate;
                highDepth = candidate;
                break;
            }
            if (candidateValue < 0.0) {
                lowDepth = candidate;
                lowValue = candidateValue;
            } else {
                highDepth = candidate;
                highValue = candidateValue;
            }
        }
        solidusDepthMeters = 0.5 * (lowDepth + highDepth);
    }

    const double meltingColumnMeters = solidusDepthMeters - effectiveThermalLidMeters;
    if (!(meltingColumnMeters > 0.0)) {
        return 0.0;
    }

    // 3-point Gauss-Legendre quadrature over [effectiveThermalLidMeters, solidusDepthMeters].
    constexpr double gaussNodeOffset = 0.77459666924148337704; // sqrt(3 / 5)
    constexpr std::array<double, 3U> gaussNodes{-gaussNodeOffset, 0.0, gaussNodeOffset};
    constexpr std::array<double, 3U> gaussWeights{5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};

    const double midpoint = 0.5 * (effectiveThermalLidMeters + solidusDepthMeters);
    const double halfSpan = 0.5 * meltingColumnMeters;
    double integratedMeltFractionMeters = 0.0;
    for (std::size_t nodeIndex = 0U; nodeIndex < 3U; ++nodeIndex) {
        const double depthMeters = midpoint + halfSpan * gaussNodes[nodeIndex];
        const double pressurePascals = computeLithostaticPressurePascals(
            depthMeters, basaltThicknessMeters, felsicThicknessMeters, surfaceGravityMetersPerSecondSquared);
        const auto [solidusKelvin, liquidusKelvin] =
            thermodynamics::solidusAndLiquidusTemperaturesKelvin(mantleEquation, pressurePascals);
        const double adiabaticKelvin =
            mantlePotentialTemperatureKelvin * std::exp(adiabatExponentPerMeter * depthMeters);
        const double superSolidusKelvin = std::max(0.0, adiabaticKelvin - solidusKelvin);
        const double effectiveTemperatureSpan =
            std::max(1.0, (liquidusKelvin - solidusKelvin) + latentTemperatureShiftKelvin);
        // Clinopyroxene-out peridotite basaltic melt fertility bound F <= 0.22 (Katz, Spiegelman & Langmuir 2003).
        const double meltFraction =
            std::clamp(superSolidusKelvin / effectiveTemperatureSpan, 0.0, maximumMantleBasaltMeltFertilityFraction);
        integratedMeltFractionMeters += gaussWeights[nodeIndex] * meltFraction;
    }

    constexpr double mantleToBasaltDensityRatio = planetColumns::referenceMantleDensityKilogramsPerCubicMeter /
                                                  planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    return mantleToBasaltDensityRatio * halfSpan * integratedMeltFractionMeters;
}

// Excess adiabatic decompression mafic melt [m] generated by buoyantly upwelling mantle above the passive ambient
// convective scatter band (T_baseline = T_ambient + 25 K; Dalton, Langmuir & Gale 2014; Farnetani 1997; White &
// McKenzie 1995; McKenzie & Bickle 1988). C^0-continuous (piecewise smooth) everywhere, strictly zero when sub-solidus
// or within the ambient convective band (T_m <= T_baseline), and bounded by
// maximumDecompressionMeltExcessThicknessMeters.
[[nodiscard]] inline double computeBuoyantDecompressionMeltExcessMeters(
    double mantlePotentialTemperatureKelvin, double ambientReferenceTemperatureKelvin, double effectiveThermalLidMeters,
    double basaltThicknessMeters, double felsicThicknessMeters, double surfaceGravityMetersPerSecondSquared) noexcept {
    const double baselineTemperatureKelvin =
        ambientReferenceTemperatureKelvin + decompressionMeltAmbientScatterBandKelvin;
    if (!(mantlePotentialTemperatureKelvin > baselineTemperatureKelvin)) {
        return 0.0;
    }
    const double localMeltMeters = computeAdiabaticDecompressionMeltMeters(
        mantlePotentialTemperatureKelvin, effectiveThermalLidMeters, basaltThicknessMeters, felsicThicknessMeters,
        surfaceGravityMetersPerSecondSquared);
    if (!(localMeltMeters > 0.0)) {
        return 0.0;
    }
    const double baselineMeltMeters = computeAdiabaticDecompressionMeltMeters(
        baselineTemperatureKelvin, effectiveThermalLidMeters, basaltThicknessMeters, felsicThicknessMeters,
        surfaceGravityMetersPerSecondSquared);
    return std::clamp(localMeltMeters - baselineMeltMeters, 0.0, maximumDecompressionMeltExcessThicknessMeters);
}

} // namespace derivean::simulation::columnTectonics
