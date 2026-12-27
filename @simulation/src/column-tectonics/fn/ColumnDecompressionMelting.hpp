#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ColumnDecompressionMeltingInternal.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnTectonics {

// Lateral-backstop-confined hydrostatic magmatic felsic ceiling (Stern 2002 Sec. 6; Profeta et al. 2015 Fig. 1;
// Ryan 1987): transitions smoothly from 20 km felsic (~27 km total crust with 7 km mafic base) for unconfined
// intra-oceanic island arcs to 36 km felsic (~43 km total crust) for Andean continental-margin arcs backed by mature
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
    return detail::evaluateLithostaticPressureAndGradient(depthMeters, std::max(0.0, felsicThicknessMeters),
                                                          std::max(0.0, basaltThicknessMeters),
                                                          surfaceGravityMetersPerSecondSquared)
        .first;
}

[[nodiscard]] inline double computeMaximumDecompressionSearchDepthMeters(
    double surfaceGravityMetersPerSecondSquared) noexcept {
    const auto& mantleEquation = thermodynamics::forsteriteEquationOfState;
    return std::min(1'500'000.0,
                    decompressionMeltMaximumPressurePascals /
                        (mantleEquation.referenceDensityKilogramsPerCubicMeter * surfaceGravityMetersPerSecondSquared));
}

// Local anhydrous peridotite adiabatic decompression melt column thickness [m] (McKenzie & Bickle 1988; White &
// McKenzie 1995; Katz, Spiegelman & Langmuir 2003; Stolper, Walker, Hager & Hays 1981 3.5 GPa neutral buoyancy).
[[nodiscard]] inline double computeAdiabaticDecompressionMeltMeters(
    double mantlePotentialTemperatureKelvin, double effectiveThermalLidMeters, double basaltThicknessMeters,
    double felsicThicknessMeters, double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!(mantlePotentialTemperatureKelvin > 0.0) || !(surfaceGravityMetersPerSecondSquared > 0.0) ||
        !(effectiveThermalLidMeters >= 0.0)) {
        return 0.0;
    }
    const auto& mantleEquation = thermodynamics::forsteriteEquationOfState;
    const double maximumSearchDepthMeters =
        computeMaximumDecompressionSearchDepthMeters(surfaceGravityMetersPerSecondSquared);
    if (!(effectiveThermalLidMeters < maximumSearchDepthMeters)) {
        return 0.0;
    }
    const double adiabatExponentPerMeter =
        (mantleEquation.thermalExpansionCoefficientPerKelvin * surfaceGravityMetersPerSecondSquared) /
        mantleEquation.specificHeatCapacityJoulesPerKilogramKelvin;
    const auto& solidus = mantleEquation.solidus;
    const double inversePressureScale = 1.0 / solidus.pressureScalePascals;
    const double clampedFelsic = std::max(0.0, felsicThicknessMeters);
    const double clampedBasalt = std::max(0.0, basaltThicknessMeters);
    const double logRatio = std::log(mantlePotentialTemperatureKelvin / solidus.referenceTemperatureKelvin);
    const double lidPressure =
        detail::evaluateLithostaticPressureAndGradient(effectiveThermalLidMeters, clampedFelsic, clampedBasalt,
                                                       surfaceGravityMetersPerSecondSquared)
            .first;
    const double lidLogCurve = solidus.exponent * std::log1p(lidPressure * inversePressureScale) -
                               adiabatExponentPerMeter * effectiveThermalLidMeters;
    if (!(lidLogCurve < logRatio)) {
        return 0.0;
    }
    const double maximumDepthPressure =
        detail::evaluateLithostaticPressureAndGradient(maximumSearchDepthMeters, clampedFelsic, clampedBasalt,
                                                       surfaceGravityMetersPerSecondSquared)
            .first;
    const double maximumDepthLogCurve = solidus.exponent * std::log1p(maximumDepthPressure * inversePressureScale) -
                                        adiabatExponentPerMeter * maximumSearchDepthMeters;
    const double solidusDepthMeters = detail::solveLogSpaceSolidusCrossingDepthMeters(
        logRatio, effectiveThermalLidMeters, maximumSearchDepthMeters, lidLogCurve, maximumDepthLogCurve, clampedFelsic,
        clampedBasalt, surfaceGravityMetersPerSecondSquared, adiabatExponentPerMeter);
    if (!(solidusDepthMeters > effectiveThermalLidMeters)) {
        return 0.0;
    }
    return detail::integrateDecompressionColumnPairMeters(
        mantlePotentialTemperatureKelvin, 0.0, effectiveThermalLidMeters, solidusDepthMeters, clampedBasalt,
        clampedFelsic, surfaceGravityMetersPerSecondSquared, adiabatExponentPerMeter)[0U];
}

// Excess adiabatic decompression mafic melt [m] generated by buoyantly upwelling mantle above the passive ambient
// convective scatter band (T_baseline = T_ambient + 25 K; Dalton, Langmuir & Gale 2014; Farnetani 1997; White &
// McKenzie 1995; McKenzie & Bickle 1988). C^0-continuous everywhere, strictly zero when sub-solidus or within the
// ambient convective band (T_m <= T_baseline), and bounded by maximumDecompressionMeltExcessThicknessMeters.
[[nodiscard]] inline double computeBuoyantDecompressionMeltExcessMeters(
    double mantlePotentialTemperatureKelvin, double ambientReferenceTemperatureKelvin, double effectiveThermalLidMeters,
    double basaltThicknessMeters, double felsicThicknessMeters, double surfaceGravityMetersPerSecondSquared) noexcept {
    const double baselineTemperatureKelvin =
        ambientReferenceTemperatureKelvin + decompressionMeltAmbientScatterBandKelvin;
    if (!(mantlePotentialTemperatureKelvin > baselineTemperatureKelvin) ||
        !(surfaceGravityMetersPerSecondSquared > 0.0) || !(effectiveThermalLidMeters >= 0.0)) {
        return 0.0;
    }
    const double maximumSearchDepthMeters =
        computeMaximumDecompressionSearchDepthMeters(surfaceGravityMetersPerSecondSquared);
    if (!(effectiveThermalLidMeters < maximumSearchDepthMeters)) {
        return 0.0;
    }
    const auto& mantleEquation = thermodynamics::forsteriteEquationOfState;
    const auto& solidus = mantleEquation.solidus;
    const double adiabatExponentPerMeter =
        (mantleEquation.thermalExpansionCoefficientPerKelvin * surfaceGravityMetersPerSecondSquared) /
        mantleEquation.specificHeatCapacityJoulesPerKilogramKelvin;
    const double inversePressureScale = 1.0 / solidus.pressureScalePascals;
    const double inverseReferenceTemperature = 1.0 / solidus.referenceTemperatureKelvin;
    const double clampedFelsic = std::max(0.0, felsicThicknessMeters);
    const double clampedBasalt = std::max(0.0, basaltThicknessMeters);

    const double lidPressure =
        detail::evaluateLithostaticPressureAndGradient(effectiveThermalLidMeters, clampedFelsic, clampedBasalt,
                                                       surfaceGravityMetersPerSecondSquared)
            .first;
    const double lidLogCurve = solidus.exponent * std::log1p(lidPressure * inversePressureScale) -
                               adiabatExponentPerMeter * effectiveThermalLidMeters;
    const double localLogRatio = std::log(mantlePotentialTemperatureKelvin * inverseReferenceTemperature);
    if (!(lidLogCurve < localLogRatio)) {
        return 0.0;
    }
    const double maximumDepthPressure =
        detail::evaluateLithostaticPressureAndGradient(maximumSearchDepthMeters, clampedFelsic, clampedBasalt,
                                                       surfaceGravityMetersPerSecondSquared)
            .first;
    const double maximumDepthLogCurve = solidus.exponent * std::log1p(maximumDepthPressure * inversePressureScale) -
                                        adiabatExponentPerMeter * maximumSearchDepthMeters;
    const double baselineLogRatio =
        baselineTemperatureKelvin > 0.0 ? std::log(baselineTemperatureKelvin * inverseReferenceTemperature) : -1.0e30;

    if (!(lidLogCurve < baselineLogRatio)) {
        const double localSolidusDepth = detail::solveLogSpaceSolidusCrossingDepthMeters(
            localLogRatio, effectiveThermalLidMeters, maximumSearchDepthMeters, lidLogCurve, maximumDepthLogCurve,
            clampedFelsic, clampedBasalt, surfaceGravityMetersPerSecondSquared, adiabatExponentPerMeter);
        if (!(localSolidusDepth > effectiveThermalLidMeters)) {
            return 0.0;
        }
        const double localMeltMeters = detail::integrateDecompressionColumnPairMeters(
            mantlePotentialTemperatureKelvin, 0.0, effectiveThermalLidMeters, localSolidusDepth, clampedBasalt,
            clampedFelsic, surfaceGravityMetersPerSecondSquared, adiabatExponentPerMeter)[0U];
        return std::clamp(localMeltMeters, 0.0, maximumDecompressionMeltExcessThicknessMeters);
    }
    if (!(maximumDepthLogCurve > baselineLogRatio)) {
        const auto pairMeltMeters = detail::integrateDecompressionColumnPairMeters(
            mantlePotentialTemperatureKelvin, baselineTemperatureKelvin, effectiveThermalLidMeters,
            maximumSearchDepthMeters, clampedBasalt, clampedFelsic, surfaceGravityMetersPerSecondSquared,
            adiabatExponentPerMeter);
        return std::clamp(pairMeltMeters[0U] - pairMeltMeters[1U], 0.0, maximumDecompressionMeltExcessThicknessMeters);
    }

    const double localSolidusDepth = detail::solveLogSpaceSolidusCrossingDepthMeters(
        localLogRatio, effectiveThermalLidMeters, maximumSearchDepthMeters, lidLogCurve, maximumDepthLogCurve,
        clampedFelsic, clampedBasalt, surfaceGravityMetersPerSecondSquared, adiabatExponentPerMeter);
    const double localMeltMeters =
        localSolidusDepth > effectiveThermalLidMeters
            ? detail::integrateDecompressionColumnPairMeters(
                  mantlePotentialTemperatureKelvin, 0.0, effectiveThermalLidMeters, localSolidusDepth, clampedBasalt,
                  clampedFelsic, surfaceGravityMetersPerSecondSquared, adiabatExponentPerMeter)[0U]
            : 0.0;
    if (!(localMeltMeters > 0.0)) {
        return 0.0;
    }
    const double baselineSolidusDepth = detail::solveLogSpaceSolidusCrossingDepthMeters(
        baselineLogRatio, effectiveThermalLidMeters, maximumSearchDepthMeters, lidLogCurve, maximumDepthLogCurve,
        clampedFelsic, clampedBasalt, surfaceGravityMetersPerSecondSquared, adiabatExponentPerMeter);
    const double baselineMeltMeters =
        baselineSolidusDepth > effectiveThermalLidMeters
            ? detail::integrateDecompressionColumnPairMeters(
                  baselineTemperatureKelvin, 0.0, effectiveThermalLidMeters, baselineSolidusDepth, clampedBasalt,
                  clampedFelsic, surfaceGravityMetersPerSecondSquared, adiabatExponentPerMeter)[0U]
            : 0.0;
    return std::clamp(localMeltMeters - baselineMeltMeters, 0.0, maximumDecompressionMeltExcessThicknessMeters);
}

} // namespace derivean::simulation::columnTectonics
