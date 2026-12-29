#include "column-thermal/fn/ColumnThermalSolver.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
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
    constexpr double mohoShieldTransitionWidthMeters = 5'000.0;

    const double clampedDurationSeconds = std::max(durationSeconds, 0.0);
    const double clampedCrustMeters = std::max(0.0, totalCrustThicknessMeters);
    double lithosphereMeters =
        std::clamp(currentLithosphereThicknessMeters, minimumLithosphereMeters, maximumLithosphereMeters);
    double cratonicKeelMeters = std::max(0.0, currentCratonicKeelThicknessMeters);
    if (!(clampedDurationSeconds > 0.0)) {
        return ColumnLithosphereThermalUpdate{
            .lithosphereThicknessMeters = lithosphereMeters,
            .cratonicKeelThicknessMeters = cratonicKeelMeters,
        };
    }

    // Compact-support C^1 rheological lock-up gates:
    //  - Crustal melt lock-up brackets Costa et al. (2009) phi_c = 0.40 ([0.32, 0.48]).
    //  - Upper-mantle liquid fraction is evaluated at the 3 GPa (~90 km) reference peridotite solidus/liquidus
    //    (1,703-2,217 K; Katz, Spiegelman & Langmuir 2003), where hot Early Archean solid-state convecting mantle and
    //    komatiite plumes (T_p = 1,850-2,000 K; Herzberg, Condie & Korenaga 2010) reach phi_m(3 GPa) ~ 0.29-0.58 while
    //    remaining sub-solidus at greater depth beneath a solid conductive lid. Gating convective magma-ocean lid/keel
    //    destruction across [0.60, 0.80] (T_m ~ 2,011-2,114 K) prevents spurious 10 kyr thermostat quenching of Early
    //    Archean plumes while blocking sub-Moho lid growth and eroding zombie keels over a genuinely liquid magma ocean
    //    (T_m >= 2,115 K).
    constexpr double crustLockupRampLowerFraction = 0.32;
    constexpr double crustLockupRampUpperFraction = 0.48;
    constexpr double mantleLockupRampLowerFraction = 0.60;
    constexpr double mantleLockupRampUpperFraction = 0.80;
    const double crustErosionMobility =
        math::evaluateSmoothStep(crustLockupRampLowerFraction, crustLockupRampUpperFraction, crustLiquidFraction);
    const double mantleErosionMobility =
        math::evaluateSmoothStep(mantleLockupRampLowerFraction, mantleLockupRampUpperFraction, mantleLiquidFraction);

    // Autonomous continuous ODE for (H_keel, H_L^2):
    //   d(H_keel)/dt = -(m_m * r_molten) * H_keel
    //   d(H_L^2)/dt  = R(H_L, H_keel) * (H_target(H_L, H_keel)^2 - H_L^2)
    // Because H_L is the surface-to-LAB depth, a pre-existing cold sub-Moho mantle lid (H_L > H_crust with m_m == 0)
    // shields the LAB from shallow crustal melt (suppressing conductive thickening without subtracting H_crust from
    // H_L or truncating effectiveSubMohoKeel), whereas molten crust with no sub-Moho mantle lid (H_L <= H_crust) erodes
    // smoothly toward minimumLithosphereMeters. Zero discontinuous dt -> 0+ hard clamps on cratonicKeelMeters.
    const double keelErosionRatePerSecond = mantleErosionMobility * moltenRatePerSecond;

    struct InstantaneousLithosphereLaw {
        double targetLithosphereMeters = minimumLithosphereMeters;
        double evolutionRatePerSecond = 0.0;
    };

    const double oceanicEquilibriumMeters = computeEquilibriumLithosphereThicknessMeters(mantleTemperatureKelvin);
    const auto evaluateInstantaneousLaw = [&](double trialLithosphereMeters,
                                              double trialKeelMeters) noexcept -> InstantaneousLithosphereLaw {
        const double tectosphereTargetMeters = clampedCrustMeters + std::max(0.0, trialKeelMeters);
        const double equilibriumLithosphereMeters =
            std::clamp(std::max(oceanicEquilibriumMeters, tectosphereTargetMeters),
                       minimumEquilibriumLithosphereThicknessMeters, maximumLithosphereMeters);
        const double crustCapMeters = std::min(clampedCrustMeters, equilibriumLithosphereMeters);
        const double subMohoShieldWeight =
            (1.0 - mantleErosionMobility) *
            math::evaluateSmoothStep(0.0, mohoShieldTransitionWidthMeters, trialLithosphereMeters - clampedCrustMeters);
        const double unshieldedCrustMeltFraction = crustErosionMobility * (1.0 - subMohoShieldWeight);
        const double surfaceRetentionWeight = 1.0 - unshieldedCrustMeltFraction;
        const double mantleSupportedTargetMeters =
            crustCapMeters +
            (1.0 - mantleErosionMobility) * std::max(0.0, equilibriumLithosphereMeters - crustCapMeters);
        const double targetLithosphereMeters = std::clamp(surfaceRetentionWeight * mantleSupportedTargetMeters,
                                                          minimumLithosphereMeters, maximumLithosphereMeters);
        const double targetSquared = targetLithosphereMeters * targetLithosphereMeters;
        const double solidRatePerSecond =
            (std::numbers::pi * lithosphereThermalDiffusivitySquareMetersPerSecond) / std::max(targetSquared, 1.0);
        double evolutionRatePerSecond = 0.0;
        if (trialLithosphereMeters <= targetLithosphereMeters) {
            evolutionRatePerSecond = (1.0 - crustErosionMobility) * solidRatePerSecond;
        } else {
            const double erosionMobility = std::max(mantleErosionMobility, unshieldedCrustMeltFraction);
            evolutionRatePerSecond =
                (1.0 - erosionMobility) * solidRatePerSecond + erosionMobility * moltenRatePerSecond;
        }
        return InstantaneousLithosphereLaw{
            .targetLithosphereMeters = targetLithosphereMeters,
            .evolutionRatePerSecond = evolutionRatePerSecond,
        };
    };

    const auto advanceExponentialLithosphereStep = [=](double startLithosphereMeters, double targetLithosphereMeters,
                                                       double evolutionRatePerSecond,
                                                       double stepSeconds) noexcept -> double {
        const double targetSquared = targetLithosphereMeters * targetLithosphereMeters;
        const double startSquared = startLithosphereMeters * startLithosphereMeters;
        const double decayFactor = evolutionRatePerSecond > 0.0 ? std::exp(-evolutionRatePerSecond * stepSeconds) : 1.0;
        const double nextSquared = targetSquared + (startSquared - targetSquared) * decayFactor;
        return std::clamp(std::sqrt(std::max(nextSquared, minimumSquared)), minimumLithosphereMeters,
                          maximumLithosphereMeters);
    };

    const InstantaneousLithosphereLaw initialLaw = evaluateInstantaneousLaw(lithosphereMeters, cratonicKeelMeters);
    const double mohoShieldUpperBoundMeters = clampedCrustMeters + mohoShieldTransitionWidthMeters;
    const bool insideMohoShieldBand = crustErosionMobility > 0.0 && mantleErosionMobility < 1.0 &&
                                      lithosphereMeters > clampedCrustMeters &&
                                      lithosphereMeters < mohoShieldUpperBoundMeters;
    const bool crossesMohoShieldBand =
        crustErosionMobility > 0.0 && mantleErosionMobility < 1.0 &&
        ((lithosphereMeters >= mohoShieldUpperBoundMeters &&
          initialLaw.targetLithosphereMeters < mohoShieldUpperBoundMeters) ||
         (lithosphereMeters <= clampedCrustMeters && initialLaw.targetLithosphereMeters > clampedCrustMeters));
    const bool coefficientsVaryAcrossStep =
        (keelErosionRatePerSecond > 0.0 && cratonicKeelMeters > 0.0) || insideMohoShieldBand || crossesMohoShieldBand;

    if (!coefficientsVaryAcrossStep) {
        return ColumnLithosphereThermalUpdate{
            .lithosphereThicknessMeters =
                advanceExponentialLithosphereStep(lithosphereMeters, initialLaw.targetLithosphereMeters,
                                                  initialLaw.evolutionRatePerSecond, clampedDurationSeconds),
            .cratonicKeelThicknessMeters = cratonicKeelMeters,
        };
    }

    // 2nd-order exponential-midpoint sub-integration over the active transient [0, min(dt, 40 / maxRate)] guarantees
    // < 0.1% step-splitting error across 1x vs 10x vs 100x subdivisions while staying O(1) for multi-Myr steps.
    constexpr double maximumSubstepOpticalDepth = 0.025;
    constexpr double convergedTransientOpticalDepth = 40.0;
    constexpr std::uint32_t maximumSubsteps = 512U;
    const double maximumActiveRatePerSecond =
        std::max(keelErosionRatePerSecond,
                 (mantleErosionMobility > 0.0 || crustErosionMobility > 0.0) ? moltenRatePerSecond : 0.0);
    const double activeDurationSeconds =
        maximumActiveRatePerSecond > 0.0
            ? std::min(clampedDurationSeconds, convergedTransientOpticalDepth / maximumActiveRatePerSecond)
            : clampedDurationSeconds;
    const std::uint32_t substepCount = static_cast<std::uint32_t>(
        std::clamp(std::ceil((maximumActiveRatePerSecond * activeDurationSeconds) / maximumSubstepOpticalDepth), 1.0,
                   static_cast<double>(maximumSubsteps)));
    const double substepSeconds = activeDurationSeconds / static_cast<double>(substepCount);
    const double halfKeelRetention = std::exp(-0.5 * keelErosionRatePerSecond * substepSeconds);
    const double fullKeelRetention = std::exp(-keelErosionRatePerSecond * substepSeconds);

    for (std::uint32_t substepIndex = 0U; substepIndex < substepCount; ++substepIndex) {
        const InstantaneousLithosphereLaw startLaw = evaluateInstantaneousLaw(lithosphereMeters, cratonicKeelMeters);
        const double midpointLithosphereMeters = advanceExponentialLithosphereStep(
            lithosphereMeters, startLaw.targetLithosphereMeters, startLaw.evolutionRatePerSecond, 0.5 * substepSeconds);
        const double midpointKeelMeters = cratonicKeelMeters * halfKeelRetention;
        const InstantaneousLithosphereLaw midpointLaw =
            evaluateInstantaneousLaw(midpointLithosphereMeters, midpointKeelMeters);
        lithosphereMeters = advanceExponentialLithosphereStep(lithosphereMeters, midpointLaw.targetLithosphereMeters,
                                                              midpointLaw.evolutionRatePerSecond, substepSeconds);
        cratonicKeelMeters *= fullKeelRetention;
    }

    const double remainderDurationSeconds = clampedDurationSeconds - activeDurationSeconds;
    if (remainderDurationSeconds > 0.0) {
        cratonicKeelMeters *= std::exp(-keelErosionRatePerSecond * remainderDurationSeconds);
        const InstantaneousLithosphereLaw remainderLaw =
            evaluateInstantaneousLaw(lithosphereMeters, cratonicKeelMeters);
        lithosphereMeters =
            advanceExponentialLithosphereStep(lithosphereMeters, remainderLaw.targetLithosphereMeters,
                                              remainderLaw.evolutionRatePerSecond, remainderDurationSeconds);
    }

    return ColumnLithosphereThermalUpdate{
        .lithosphereThicknessMeters = lithosphereMeters,
        .cratonicKeelThicknessMeters = cratonicKeelMeters,
    };
}

} // namespace derivean::simulation::columnThermal
