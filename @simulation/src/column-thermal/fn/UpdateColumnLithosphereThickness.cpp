#include "column-thermal/fn/ColumnThermalSolver.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::columnThermal {

double computeEquilibriumLithosphereThicknessMeters(double mantleTemperatureKelvin) noexcept {
    constexpr double gasConstant = material::universalGasConstantJoulesPerMoleKelvin;
    constexpr double activationEnergy = thermodynamics::forsteriteEquationOfState.solidActivationEnergyJoulesPerMole;
    const double clampedTemperature = std::max(mantleTemperatureKelvin, 500.0);
    const double exponent =
        std::clamp((activationEnergy / (3.0 * gasConstant)) *
                       ((1.0 / clampedTemperature) - (1.0 / referenceConvectingMantleTemperatureKelvin)),
                   -2.5, 1.5);
    return std::clamp(referenceEquilibriumLithosphereThicknessMeters * std::exp(exponent),
                      minimumEquilibriumLithosphereThicknessMeters, planetColumns::maximumLithosphereThicknessMeters);
}

double computeColumnEquilibriumLithosphereThicknessMeters(double mantleTemperatureKelvin,
                                                          double totalCrustThicknessMeters,
                                                          double cratonicKeelThicknessMeters) noexcept {
    const double oceanicEquilibriumMeters = computeEquilibriumLithosphereThicknessMeters(mantleTemperatureKelvin);
    const double tectosphereTargetMeters =
        std::max(0.0, totalCrustThicknessMeters) + std::max(0.0, cratonicKeelThicknessMeters);
    return std::clamp(std::max(oceanicEquilibriumMeters, tectosphereTargetMeters),
                      minimumEquilibriumLithosphereThicknessMeters, planetColumns::maximumLithosphereThicknessMeters);
}

double advanceLithosphereThicknessMetersSmoothWithMobility(double currentThicknessMeters,
                                                           double equilibriumThicknessMeters, double mobility,
                                                           double durationSeconds) noexcept {
    const double solidWeight = 1.0 - mobility;
    const double minimumSquared =
        planetColumns::minimumLithosphereThicknessMeters * planetColumns::minimumLithosphereThicknessMeters;
    const double equilibriumSquared = equilibriumThicknessMeters * equilibriumThicknessMeters;
    const double solidRatePerSecond =
        (std::numbers::pi * lithosphereThermalDiffusivitySquareMetersPerSecond) / std::max(equilibriumSquared, 1.0);
    const double moltenRatePerSecond = 1.0 / moltenLithosphereErosionTimescaleSeconds;

    const double totalRate = solidWeight * solidRatePerSecond + mobility * moltenRatePerSecond;
    const double targetSquared = totalRate > 0.0 ? ((solidWeight * solidRatePerSecond * equilibriumSquared +
                                                     mobility * moltenRatePerSecond * minimumSquared) /
                                                    totalRate)
                                                 : equilibriumSquared;
    const double decayFactor = std::exp(-totalRate * std::max(durationSeconds, 0.0));
    const double nextSquared =
        targetSquared + (currentThicknessMeters * currentThicknessMeters - targetSquared) * decayFactor;
    return std::clamp(std::sqrt(std::max(nextSquared, minimumSquared)),
                      planetColumns::minimumLithosphereThicknessMeters,
                      planetColumns::maximumLithosphereThicknessMeters);
}

double advanceLithosphereThicknessMetersSmooth(double currentThicknessMeters, double equilibriumThicknessMeters,
                                               double liquidFraction, double durationSeconds) noexcept {
    return advanceLithosphereThicknessMetersSmoothWithMobility(
        currentThicknessMeters, equilibriumThicknessMeters, smoothMeltMobilityFactor(liquidFraction), durationSeconds);
}

ColumnLithosphereThermalUpdate advanceColumnLithosphereAndKeelSmooth(
    double currentLithosphereThicknessMeters, double currentCratonicKeelThicknessMeters,
    double totalCrustThicknessMeters, double mantleTemperatureKelvin, double crustLiquidFraction,
    double mantleLiquidFraction, double durationSeconds) noexcept {
    constexpr double minimumLithosphereMeters = planetColumns::minimumLithosphereThicknessMeters;
    constexpr double maximumLithosphereMeters = planetColumns::maximumLithosphereThicknessMeters;
    constexpr double minimumSquared = minimumLithosphereMeters * minimumLithosphereMeters;
    constexpr double moltenRatePerSecond = 1.0 / moltenLithosphereErosionTimescaleSeconds;

    const double clampedDurationSeconds = std::max(durationSeconds, 0.0);
    const double clampedCrustMeters = std::max(0.0, totalCrustThicknessMeters);
    const double clampedCurrentLithosphereMeters =
        std::clamp(currentLithosphereThicknessMeters, minimumLithosphereMeters, maximumLithosphereMeters);
    const double clampedCurrentKeelMeters = std::max(0.0, currentCratonicKeelThicknessMeters);

    // Compact-support C^1 rheological lock-up gates:
    //  - Crustal melt lock-up brackets Costa et al. (2009) phi_c = 0.40 ([0.32, 0.48]).
    //  - Upper-mantle liquid fraction is evaluated at the 3 GPa (~90 km) reference peridotite solidus/liquidus
    //    (1,703-2,217 K; Katz, Spiegelman & Langmuir 2003), where hot Early Archean solid-state convecting mantle and
    //    komatiite plumes (T_p = 1,850-2,000 K; Herzberg et al. 2010) reach phi_m(3 GPa) ~ 0.29-0.58 while remaining
    //    sub-solidus at greater depth beneath a solid conductive lid. Gating convective magma-ocean lid/keel
    //    destruction across [0.60, 0.80] (T_m ~ 2,011-2,114 K) prevents spurious 10 kyr thermostat quenching of Early
    //    Archean plumes while still blocking sub-Moho lid growth and eroding zombie keels over a genuinely liquid
    //    magma ocean (T_m >= 2,115 K).
    constexpr double crustLockupRampLowerFraction = 0.32;
    constexpr double crustLockupRampUpperFraction = 0.48;
    constexpr double mantleLockupRampLowerFraction = 0.60;
    constexpr double mantleLockupRampUpperFraction = 0.80;
    const double crustErosionMobility =
        math::evaluateSmoothStep(crustLockupRampLowerFraction, crustLockupRampUpperFraction, crustLiquidFraction);
    const double mantleErosionMobility =
        math::evaluateSmoothStep(mantleLockupRampLowerFraction, mantleLockupRampUpperFraction, mantleLiquidFraction);

    // Convective magma-ocean remelting erodes any chemically depleted sub-Moho cratonic keel at the mantle lock-up
    // erosion rate (preventing zombie keels over molten rock), while shallow crustal anatexis over solid mantle leaves
    // the cold sub-Moho keel intact.
    const double keelErosionOpticalDepth = (mantleErosionMobility * moltenRatePerSecond) * clampedDurationSeconds;
    double nextCratonicKeelMeters = clampedCurrentKeelMeters * std::exp(-keelErosionOpticalDepth);

    const double equilibriumLithosphereMeters = computeColumnEquilibriumLithosphereThicknessMeters(
        mantleTemperatureKelvin, clampedCrustMeters, nextCratonicKeelMeters);
    const double solidCrustLidTargetMeters =
        (1.0 - crustErosionMobility) * std::min(clampedCrustMeters, equilibriumLithosphereMeters);
    const double solidSubMohoLidTargetMeters =
        (1.0 - mantleErosionMobility) * std::max(0.0, equilibriumLithosphereMeters - clampedCrustMeters);
    const double solidTargetLithosphereMeters = std::clamp(solidCrustLidTargetMeters + solidSubMohoLidTargetMeters,
                                                           minimumLithosphereMeters, maximumLithosphereMeters);

    const double targetSquared = solidTargetLithosphereMeters * solidTargetLithosphereMeters;
    const double currentSquared = clampedCurrentLithosphereMeters * clampedCurrentLithosphereMeters;
    const double solidRatePerSecond =
        (std::numbers::pi * lithosphereThermalDiffusivitySquareMetersPerSecond) / std::max(targetSquared, 1.0);

    double effectiveEvolutionRatePerSecond = 0.0;
    if (clampedCurrentLithosphereMeters <= solidTargetLithosphereMeters) {
        // Conductive lid thickening: scales with solid surface crust fraction so a chilled crust over a liquid magma
        // ocean thickens conductively up to H_crust (never penetrating into liquid mantle), while a molten surface
        // crust does not grow a deeper solid lid until the surface solidifies.
        effectiveEvolutionRatePerSecond = (1.0 - crustErosionMobility) * solidRatePerSecond;
    } else {
        // Thermal thinning / convective remelting: mantle melt erodes sub-Moho lithosphere directly at moltenRate,
        // while pure shallow crustal melt erodes only down to solidTargetLithosphereMeters (preserving cold sub-Moho
        // mantle lids underneath).
        const double crustFractionOfLid =
            std::clamp(clampedCrustMeters / std::max(clampedCurrentLithosphereMeters, 1.0), 0.0, 1.0);
        const double erosionMobility = std::max(mantleErosionMobility, crustErosionMobility * crustFractionOfLid);
        effectiveEvolutionRatePerSecond =
            (1.0 - erosionMobility) * solidRatePerSecond + erosionMobility * moltenRatePerSecond;
    }

    const double decayFactor = std::exp(-effectiveEvolutionRatePerSecond * clampedDurationSeconds);
    const double nextSquared = targetSquared + (currentSquared - targetSquared) * decayFactor;
    const double nextLithosphereMeters = std::clamp(std::sqrt(std::max(nextSquared, minimumSquared)),
                                                    minimumLithosphereMeters, maximumLithosphereMeters);

    // During active mantle remelting erosion, keep the remaining keel strictly inside the surviving sub-Moho lid.
    if (mantleErosionMobility > 0.0 && nextLithosphereMeters < clampedCurrentLithosphereMeters) {
        nextCratonicKeelMeters =
            std::min(nextCratonicKeelMeters, std::max(0.0, nextLithosphereMeters - clampedCrustMeters));
    }

    return ColumnLithosphereThermalUpdate{
        .lithosphereThicknessMeters = nextLithosphereMeters,
        .cratonicKeelThicknessMeters = nextCratonicKeelMeters,
    };
}

} // namespace derivean::simulation::columnThermal
