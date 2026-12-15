#pragma once

#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::render::world {

inline constexpr double solarDisplayAngularScale = 2.8;
inline constexpr double lunarEqualScaleMaximumRatio = 1.5;
inline constexpr double lunarTaperEndRatio = 5.0;
inline constexpr double maximumDisplayAngularRadiusRadians = 0.49 * std::numbers::pi;

struct SolarLunarDisplayRadii {
    double solarDisplayScale = solarDisplayAngularScale;
    double lunarDisplayScale = solarDisplayAngularScale;
    double displaySolarAngularRadiusRadians = 0.0;
    double displayLunarAngularRadiusRadians = 0.0;
};

[[nodiscard]] inline double computeLunarDisplayAngularScale(double lunarToSolarRadiusRatio) noexcept {
    if (!(lunarToSolarRadiusRatio > lunarEqualScaleMaximumRatio)) {
        return solarDisplayAngularScale;
    }
    if (lunarToSolarRadiusRatio >= lunarTaperEndRatio) {
        return 1.0;
    }
    const double normalizedTransition =
        (lunarTaperEndRatio - lunarToSolarRadiusRatio) / (lunarTaperEndRatio - lunarEqualScaleMaximumRatio);
    const double smoothWeight = normalizedTransition * normalizedTransition * (3.0 - 2.0 * normalizedTransition);
    return 1.0 + (solarDisplayAngularScale - 1.0) * smoothWeight;
}

[[nodiscard]] inline SolarLunarDisplayRadii computeSolarLunarDisplayRadii(
    double trueSolarAngularRadiusRadians, double trueLunarAngularRadiusRadians) noexcept {
    const double safeSolarRadians = std::max(0.0, trueSolarAngularRadiusRadians);
    const double safeLunarRadians = std::max(0.0, trueLunarAngularRadiusRadians);
    const double lunarToSolarRatio = safeSolarRadians > 0.0 ? (safeLunarRadians / safeSolarRadians) : 0.0;
    const double lunarScale = computeLunarDisplayAngularScale(lunarToSolarRatio);
    return {
        .solarDisplayScale = solarDisplayAngularScale,
        .lunarDisplayScale = lunarScale,
        .displaySolarAngularRadiusRadians =
            std::min(safeSolarRadians * solarDisplayAngularScale, maximumDisplayAngularRadiusRadians),
        .displayLunarAngularRadiusRadians = std::min(safeLunarRadians * lunarScale, maximumDisplayAngularRadiusRadians),
    };
}

[[nodiscard]] inline bool isDisplayedSolarDiscTotallyOcculted(
    const ::derivean::simulation::math::Vector3Double& sunDirectionUnit,
    const ::derivean::simulation::math::Vector3Double& moonDirectionUnit, double displaySolarAngularRadiusRadians,
    double displayLunarAngularRadiusRadians) noexcept {
    if (!(displaySolarAngularRadiusRadians > 0.0) || !(displayLunarAngularRadiusRadians > 0.0)) {
        return false;
    }
    const double centerCosine =
        std::clamp(::derivean::simulation::math::computeDotProduct(sunDirectionUnit, moonDirectionUnit), -1.0, 1.0);
    const double angularSeparationRadians = std::acos(centerCosine);
    return displayLunarAngularRadiusRadians >= angularSeparationRadians + displaySolarAngularRadiusRadians;
}

} // namespace derivean::render::world
