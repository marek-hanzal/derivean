#pragma once

#include <algorithm>
#include <cmath>

namespace derivean::simulation::thermodynamics {

// Katz, Spiegelman & Langmuir (2003, Geochemistry, Geophysics, Geosystems 4(9), 1073, Table 2 & Eqs. 16-19)
// and Grove, Chatterjee, Parman & Medard (2006, Earth and Planetary Science Letters 249, 74-89):
//   Eq. (16): Delta T_solidus(X_melt) = K * X_melt^gamma,  K = 43 K * (wt%)^-0.75, gamma = 0.75
//   Eq. (17): Water saturation in silicate melt X_sat(P) = chi_1 * P^lambda + chi_2 * P = 12 * P^0.60 + P (P in GPa)
//   Eq. (18): Incompatible batch partitioning X_melt = X_bulk / (D_water + F * (1 - D_water)), D_water = 0.01
inline constexpr double hydrousSolidusDepressionCoefficientKelvin = 43.0;
inline constexpr double hydrousSolidusDepressionExponent = 0.75;
inline constexpr double hydrousWaterSaturationPowerCoefficientWeightPercent = 12.0;
inline constexpr double hydrousWaterSaturationPowerExponent = 0.60;
inline constexpr double hydrousWaterSaturationLinearCoefficientWeightPercentPerGigaPascal = 1.0;
inline constexpr double waterBulkPartitionCoefficient = 0.01;
inline constexpr double referenceHydrousPartialMeltFraction = 0.15;
inline constexpr double maximumHydrousSolidusDepressionKelvin = 380.0;

// Computes bulk water concentration in weight percent: 100 * m_water / m_rock.
// Returns exact 0.0 whenever waterMassKilograms <= 0 or rockMassKilograms <= 0.
[[nodiscard]] inline double computeBulkWaterWeightPercent(double waterMassKilograms,
                                                          double rockMassKilograms) noexcept {
    if (!std::isfinite(waterMassKilograms) || !std::isfinite(rockMassKilograms) || !(waterMassKilograms > 0.0) ||
        !(rockMassKilograms > 0.0)) {
        return 0.0;
    }
    return 100.0 * (waterMassKilograms / rockMassKilograms);
}

// Evaluates Katz, Spiegelman & Langmuir (2003, Eq. 17) silicate-melt H2O saturation concentration [wt%] at pressure
// P > 0 [GPa]: X_sat(P) = 12 * P^0.60 + P. Returns 0.0 whenever pressureGigaPascals <= 0.0.
[[nodiscard]] inline double computeMeltWaterSaturationWeightPercent(double pressureGigaPascals) noexcept {
    if (!std::isfinite(pressureGigaPascals) || !(pressureGigaPascals > 0.0)) {
        return 0.0;
    }
    const double saturationWeightPercent =
        (hydrousWaterSaturationPowerCoefficientWeightPercent *
         std::pow(pressureGigaPascals, hydrousWaterSaturationPowerExponent)) +
        (hydrousWaterSaturationLinearCoefficientWeightPercentPerGigaPascal * pressureGigaPascals);
    return std::isfinite(saturationWeightPercent) ? std::max(0.0, saturationWeightPercent) : 0.0;
}

// Evaluates dissolved melt water weight percent from bulk rock water weight percent via Katz et al. (2003, Eq. 18)
// incompatible batch partitioning with D_H2O = 0.01 at partialMeltFraction F in [0, 1].
[[nodiscard]] inline double computeMeltWaterWeightPercentFromBulkRock(
    double bulkWaterWeightPercent, double partialMeltFraction = referenceHydrousPartialMeltFraction) noexcept {
    if (!std::isfinite(bulkWaterWeightPercent) || !(bulkWaterWeightPercent > 0.0)) {
        return 0.0;
    }
    const double clampedMeltFraction =
        std::isfinite(partialMeltFraction) ? std::clamp(partialMeltFraction, 0.0, 1.0) : 0.0;
    const double partitionDenominator =
        waterBulkPartitionCoefficient + (clampedMeltFraction * (1.0 - waterBulkPartitionCoefficient));
    return bulkWaterWeightPercent / partitionDenominator;
}

// Evaluates Katz, Spiegelman & Langmuir (2003, Eq. 16) hydrous solidus depression [K] from dissolved melt water
// weight percent. When pressureGigaPascals > 0, enforces Katz et al. (2003, Eq. 17) pressure-dependent melt water
// saturation X_melt <= X_sat(P) = 12 * P^0.60 + P without an arbitrary fixed 380 K cap; when pressureGigaPascals <= 0
// (unpressurized call), falls back to the legacy 380 K ceiling (Grove et al. 2006).
// Returns exact 0.0 K whenever meltWaterWeightPercent <= 0.0.
[[nodiscard]] inline double evaluateMeltHydrousSolidusDepressionKelvin(double meltWaterWeightPercent,
                                                                       double pressureGigaPascals = 0.0) noexcept {
    if (!std::isfinite(meltWaterWeightPercent) || !(meltWaterWeightPercent > 0.0)) {
        return 0.0;
    }
    if (std::isfinite(pressureGigaPascals) && pressureGigaPascals > 0.0) {
        const double saturatedMeltWaterWeightPercent =
            std::min(meltWaterWeightPercent, computeMeltWaterSaturationWeightPercent(pressureGigaPascals));
        if (!(saturatedMeltWaterWeightPercent > 0.0)) {
            return 0.0;
        }
        const double rawDepressionKelvin = hydrousSolidusDepressionCoefficientKelvin *
                                           std::pow(saturatedMeltWaterWeightPercent, hydrousSolidusDepressionExponent);
        return std::isfinite(rawDepressionKelvin) ? std::max(0.0, rawDepressionKelvin) : 0.0;
    }
    const double rawDepressionKelvin =
        hydrousSolidusDepressionCoefficientKelvin * std::pow(meltWaterWeightPercent, hydrousSolidusDepressionExponent);
    if (!std::isfinite(rawDepressionKelvin)) {
        return maximumHydrousSolidusDepressionKelvin;
    }
    return std::clamp(rawDepressionKelvin, 0.0, maximumHydrousSolidusDepressionKelvin);
}

// Evaluates effective hydrous solidus depression [K] directly from bulk rock bound-water concentration [wt%]
// by composing Katz et al. (2003) Eq. 18 batch partitioning, Eq. 17 pressure-dependent saturation (when
// pressureGigaPascals > 0), and Eq. 16 solidus depression.
// At P = 0.75 GPa, 2.0 wt% bulk H2O, F = 0.15: X_melt = 12.618 wt% saturates at X_sat = 10.848 wt% -> ~257.0 K
// (vs ~287.9 K unsaturated).
[[nodiscard]] inline double evaluateBulkRockHydrousSolidusDepressionKelvin(
    double bulkWaterWeightPercent, double partialMeltFraction = referenceHydrousPartialMeltFraction,
    double pressureGigaPascals = 0.0) noexcept {
    if (!std::isfinite(bulkWaterWeightPercent) || !(bulkWaterWeightPercent > 0.0)) {
        return 0.0;
    }
    const double meltWaterWeightPercent =
        computeMeltWaterWeightPercentFromBulkRock(bulkWaterWeightPercent, partialMeltFraction);
    return evaluateMeltHydrousSolidusDepressionKelvin(meltWaterWeightPercent, pressureGigaPascals);
}

} // namespace derivean::simulation::thermodynamics
