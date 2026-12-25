#pragma once

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "math/fn/Smoothstep.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::columnErosion {

// Whipple & Tucker (1999) stream-power rock detachment rate E = K_eff * max(0, (Q / Q_ref)^0.5 * S - omega_c) [m/s].
[[nodiscard]] inline double computeFluvialStreamPowerDetachmentRateMetersPerSecond(
    double effectiveErodibilityMetersPerSecond, double dischargeCubicMetersPerSecond, double slopeGradient,
    double criticalStreamPowerThreshold = 0.0) noexcept {
    if (!(effectiveErodibilityMetersPerSecond > 0.0) || !(dischargeCubicMetersPerSecond > 0.0) ||
        !(slopeGradient > 0.0)) {
        return 0.0;
    }
    const double dischargeFactor =
        std::sqrt(dischargeCubicMetersPerSecond / fluvialReferenceDischargeCubicMetersPerSecond);
    const double excessStreamPower =
        std::max(0.0, dischargeFactor * slopeGradient - std::max(criticalStreamPowerThreshold, 0.0));
    return effectiveErodibilityMetersPerSecond * excessStreamPower;
}

// Yuan et al. (2019) implicit slope-preserving incision depth with Whipple & Tucker (1999) detachment threshold:
//   Delta z_excess = max(0, Delta z - omega_c * d / (Q / Q_ref)^0.5),
//   Delta z_incised = (beta * Delta z_excess) / (1 + beta) < Delta z_excess <= Delta z,
// preserving graded cratonic shields above sea level while unconditionally preventing river slope inversion.
[[nodiscard]] inline double computeImplicitFluvialElevationIncisionMeters(
    double airyBuoyancyFactor, double effectiveErodibilityMetersPerSecond, double dischargeCubicMetersPerSecond,
    double elevationDropMeters, double centerDistanceMeters, double durationSeconds,
    double criticalStreamPowerThreshold = fluvialCriticalStreamPowerThreshold) noexcept {
    if (!(airyBuoyancyFactor > 0.0) || !(effectiveErodibilityMetersPerSecond > 0.0) ||
        !(dischargeCubicMetersPerSecond > 0.0) || !(elevationDropMeters > 0.0) || !(centerDistanceMeters > 0.0) ||
        !(durationSeconds > 0.0)) {
        return 0.0;
    }
    const double dischargeFactor =
        std::sqrt(dischargeCubicMetersPerSecond / fluvialReferenceDischargeCubicMetersPerSecond);
    const double thresholdElevationDropMeters =
        (std::max(criticalStreamPowerThreshold, 0.0) * centerDistanceMeters) / dischargeFactor;
    const double excessElevationDropMeters = std::max(0.0, elevationDropMeters - thresholdElevationDropMeters);
    if (!(excessElevationDropMeters > 0.0)) {
        return 0.0;
    }
    const double dimensionlessIncisionParameter =
        (airyBuoyancyFactor * effectiveErodibilityMetersPerSecond * dischargeFactor * durationSeconds) /
        centerDistanceMeters;
    return (dimensionlessIncisionParameter * excessElevationDropMeters) / (1.0 + dimensionlessIncisionParameter);
}

// Davy & Lague (2009) / Yuan et al. (2019) dimensionless local fluvial deposition fraction f_dep = alpha / (1 + alpha)
// transitioning smoothly from detachment-limited steep gorges (f_dep << 1) to transport-limited flat plains.
[[nodiscard]] inline double computeFluvialLocalDepositionFraction(double cellAreaSquareMeters,
                                                                  double dischargeCubicMetersPerSecond,
                                                                  double slopeGradient) noexcept {
    const double clampedArea = std::max(cellAreaSquareMeters, 1.0);
    const double dischargeDenominator =
        std::max(dischargeCubicMetersPerSecond, clampedArea * fluvialDepositionMinimumRunoffFloorMetersPerSecond);
    const double dischargeRatio =
        (clampedArea * fluvialDepositionReferenceRunoffMetersPerSecond) / dischargeDenominator;
    const double slopeWeight = fluvialDepositionTransitionSlopeGradient /
                               (std::max(slopeGradient, 0.0) + fluvialDepositionTransitionSlopeGradient);
    const double depositionParameter = fluvialDimensionlessDepositionCoefficient * dischargeRatio * slopeWeight;
    return depositionParameter / (1.0 + depositionParameter);
}

// Deep-water linear gravity-wave energy power flux P_w = (rho_w * g^2 / (64 * pi)) * H_s^2 * T_p [W/m].
[[nodiscard]] inline double computeDeepWaterWavePowerFluxWattsPerMeter(
    double significantWaveHeightMeters, double peakWavePeriodSeconds,
    double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!(significantWaveHeightMeters > 0.0) || !(peakWavePeriodSeconds > 0.0) ||
        !(surfaceGravityMetersPerSecondSquared > 0.0)) {
        return 0.0;
    }
    const double coefficient = (coastalWaveSeawaterDensityKilogramsPerCubicMeter *
                                surfaceGravityMetersPerSecondSquared * surfaceGravityMetersPerSecondSquared) /
                               (64.0 * std::numbers::pi);
    return coefficient * significantWaveHeightMeters * significantWaveHeightMeters * peakWavePeriodSeconds;
}

// Ashton, Murray & Arnoult (2001) directional windward wave incidence factor mu_inc in [0.15, 1.0].
[[nodiscard]] inline double computeCoastalWindwardIncidenceFactor(double waveDirectionDotLandwardNormal) noexcept {
    const double onshoreProjection = std::max(0.0, std::clamp(waveDirectionDotLandwardNormal, -1.0, 1.0));
    return coastalMinimumWindwardIncidenceFactor +
           coastalDirectWindwardIncidenceGain * onshoreProjection * onshoreProjection;
}

// Anderson, Densmore & Ellis (1999) self-limiting bathymetric shelf wave-energy transmission in [0, 1].
[[nodiscard]] inline double computeCoastalShelfWaveTransmissionFactor(double shelfWaterDepthMeters) noexcept {
    return math::evaluateSmoothStep(coastalShelfShoalingLowerDepthMeters, coastalShelfShoalingUpperDepthMeters,
                                    shelfWaterDepthMeters);
}

// Ferrario et al. (2014, Nature Communications 5, 3794; docs/credits.md) hydrodynamic wave-power attenuation across
// submerged shallow coral reefs and carbonate barrier platforms (0 < waterDepth <= 40 m). Returns exact 1.0 when
// shelfWaterDepthMeters <= 0, waterDepth >= 40 m, or shelfBiogenicCarbonateThicknessMeters <= 0, down to 0.20 (80%
// wave-power attenuation) behind mature shallow reef crests.
[[nodiscard]] inline double computeCoastalReefWaveTransmissionFactor(
    double shelfWaterDepthMeters, double shelfBiogenicCarbonateThicknessMeters) noexcept {
    if (!(shelfWaterDepthMeters > 0.0) || !(shelfBiogenicCarbonateThicknessMeters > 0.0)) {
        return 1.0;
    }
    const double shallowReefDepthGate =
        1.0 - math::evaluateSmoothStep(coastalReefAttenuationFullDepthMeters, coastalReefAttenuationCutoffDepthMeters,
                                       shelfWaterDepthMeters);
    if (!(shallowReefDepthGate > 0.0)) {
        return 1.0;
    }
    const double reefThicknessFactor =
        math::evaluateSmoothStep(coastalReefMinimumThicknessMeters, coastalReefFullAttenuationThicknessMeters,
                                 shelfBiogenicCarbonateThicknessMeters);
    const double activeReefFactor = shallowReefDepthGate * reefThicknessFactor;
    return 1.0 / (1.0 + coastalReefMaximumWavePowerDampingGain * activeReefFactor);
}

// Structural & depleted-keel rock weakness multiplier producing selective coastal indentation along damaged sutures
// while intact thick keels resist abrasion as durable protruding headlands.
[[nodiscard]] inline double computeCoastalStructuralWeaknessFactor(double cellBrittleDamage, double edgeBrittleDamage,
                                                                   double lithosphereFabric,
                                                                   double cratonicKeelThicknessMeters) noexcept {
    const double clampedCellDamage = std::clamp(cellBrittleDamage, 0.0, 1.0);
    const double clampedEdgeDamage = std::clamp(edgeBrittleDamage, 0.0, 1.0);
    const double damageNumerator = coastalIntactRockWeaknessBase +
                                   coastalCellBrittleDamageWeaknessGain * clampedCellDamage +
                                   coastalEdgeBrittleDamageWeaknessGain * clampedEdgeDamage;
    const double fabricFactor =
        coastalFabricWeaknessBase +
        coastalFabricWeaknessGain * math::evaluateSmoothStep(coastalFabricWeaknessLowerBound,
                                                             coastalFabricWeaknessUpperBound, lithosphereFabric);
    const double keelRatio =
        std::clamp(cratonicKeelThicknessMeters / coastalCratonicKeelResistanceScaleMeters, 0.0, 1.0);
    const double keelResistanceDenominator = 1.0 + coastalCratonicKeelResistanceGain * keelRatio;
    return (damageNumerator * fabricFactor) / keelResistanceDenominator;
}

} // namespace derivean::simulation::columnErosion
