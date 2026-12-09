#pragma once

#include <numbers>

namespace derivean::simulation::astronomy {

// NASA NSSDCA Moon Fact Sheet and the original DeRivean mean elements (Meeus chapter 47).
inline constexpr double lunarMeanRadiusMeters = 1'737'400.0;
inline constexpr double lunarOrbitEccentricity = 0.0549;
inline constexpr double lunarOrbitInclinationRadians = 5.145 * std::numbers::pi / 180.0;
inline constexpr double referenceLunarNodalPeriodDays = 6798.38;
inline constexpr double referenceLunarApsidalPeriodDays = 3231.50;
inline constexpr double initialLunarMeanLongitudeDegrees = 218.3164477;
inline constexpr double initialLunarMeanAnomalyDegrees = 134.9633964;
inline constexpr double initialLunarArgumentOfLatitudeDegrees = 93.2720950;

} // namespace derivean::simulation::astronomy
