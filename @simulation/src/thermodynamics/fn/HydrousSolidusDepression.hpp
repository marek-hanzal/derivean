#pragma once

#include <algorithm>
#include <cmath>

namespace derivean::simulation::thermodynamics {

// Katz, Spiegelman & Langmuir (2003, Geochemistry, Geophysics, Geosystems 4(9), 1073, Table 2 & Eqs. 16-17)
// and Grove, Chatterjee, Parman & Medard (2006, Earth and Planetary Science Letters 249, 74-89):
//   Delta T_solidus(X_melt) = min(Delta T_maximum, K * X_melt^gamma)
// where X_melt is dissolved H2O in weight percent in the partial melt (batch incompatible partitioning
// X_melt = X_bulk / (D_water + F * (1 - D_water)), D_water = 0.01, reference extraction melt fraction F = 0.15).
inline constexpr double hydrousSolidusDepressionCoefficientKelvin = 43.0;
inline constexpr double hydrousSolidusDepressionExponent = 0.75;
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

// Evaluates dissolved melt water weight percent from bulk rock water weight percent via Katz et al. (2003, Eq. 17)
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
// weight percent, capped at maximumHydrousSolidusDepressionKelvin (~380 K; Grove et al. 2006).
// Returns exact 0.0 K whenever meltWaterWeightPercent <= 0.0.
[[nodiscard]] inline double evaluateMeltHydrousSolidusDepressionKelvin(double meltWaterWeightPercent) noexcept {
    if (!std::isfinite(meltWaterWeightPercent) || !(meltWaterWeightPercent > 0.0)) {
        return 0.0;
    }
    const double rawDepressionKelvin =
        hydrousSolidusDepressionCoefficientKelvin * std::pow(meltWaterWeightPercent, hydrousSolidusDepressionExponent);
    if (!std::isfinite(rawDepressionKelvin)) {
        return maximumHydrousSolidusDepressionKelvin;
    }
    return std::clamp(rawDepressionKelvin, 0.0, maximumHydrousSolidusDepressionKelvin);
}

// Evaluates effective hydrous solidus depression [K] directly from bulk rock bound-water concentration [wt%]
// by composing Katz et al. (2003) Eq. 17 batch partitioning with Eq. 16 solidus depression.
// Yields exact 0.0 K when dry (0 wt%), ~102 K at 0.5 wt%, ~171 K at 1.0 wt%, ~288 K at 2.0 wt%, and
// saturates cleanly at 380 K above ~2.9 wt% bulk H2O.
[[nodiscard]] inline double evaluateBulkRockHydrousSolidusDepressionKelvin(
    double bulkWaterWeightPercent, double partialMeltFraction = referenceHydrousPartialMeltFraction) noexcept {
    if (!std::isfinite(bulkWaterWeightPercent) || !(bulkWaterWeightPercent > 0.0)) {
        return 0.0;
    }
    const double meltWaterWeightPercent =
        computeMeltWaterWeightPercentFromBulkRock(bulkWaterWeightPercent, partialMeltFraction);
    return evaluateMeltHydrousSolidusDepressionKelvin(meltWaterWeightPercent);
}

} // namespace derivean::simulation::thermodynamics
