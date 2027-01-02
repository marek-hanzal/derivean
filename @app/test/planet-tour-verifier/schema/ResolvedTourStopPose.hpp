#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <string>

namespace derivean::application::planetTour {

enum class TourSolarLightingTarget : std::uint8_t {
    PolarMaximumSun = 0U,
    Morning = 1U,
    Noon = 2U,
    GoldenHour = 3U,
    DeepNight = 4U,
};

struct ResolvedTourStopPose {
    std::uint32_t stopIndex = 0U;
    std::string stableIdentifier{};
    std::string displayTitle{};
    TourSolarLightingTarget solarLightingTarget = TourSolarLightingTarget::Morning;
    core::Vector3Double landingDirectionUnit{0.0, 0.0, 1.0};
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    double groundElevationMeters = 0.0;
    double waterDepthMeters = 0.0;
    double localElapsedSeconds = 0.0;
    double solarElevationDegrees = 0.0;
    double yawRadians = 0.0;
    double pitchRadians = -0.16;
    double scenicAltitudeMeters = 28.0;
    bool scenicFlying = true;
    std::string resolutionSummary{};
};

} // namespace derivean::application::planetTour
