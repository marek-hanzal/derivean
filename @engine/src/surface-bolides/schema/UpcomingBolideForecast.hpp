#pragma once

#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "surface-bolides/schema/BolideMeteoriteClass.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::engine::surfaceBolides {

// Deterministic upcoming physical bolide arrival forecast shared by the 2:1 flat map, orbital globe,
// 3D HUD countdown, and Watch Impact (T-25s) lookout jump.
struct UpcomingBolideForecast {
    std::uint64_t eventIdentifier = 0U;
    ExactBolideTimestamp impactTimestamp{};
    double impactTimeSeconds = 0.0;
    core::Vector3Double impactDirectionUnit{0.0, 1.0, 0.0};
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    double projectileDiameterMeters = 0.0;
    double projectileMassKilograms = 0.0;
    double projectileDensityKilogramsPerCubicMeter = 3300.0;
    std::uint8_t projectileSpeciesKey = 0U;
    bool isMetallicIron = false;
    BolideMeteoriteClass meteoriteClass = BolideMeteoriteClass::OrdinaryChondrite;
    bool isMacroStreamEvent = false;
    double impactSpeedMetersPerSecond = 17'000.0;
    double surfaceImpactSpeedMetersPerSecond = 17'000.0;
    double impactAngleRadians = 0.7853981633974483;
    double impactAzimuthRadians = 0.0;
    double kineticEnergyJoules = 0.0;
    double surfaceDeliveredKineticEnergyJoules = 0.0;
    double predictedSeismicRadiatedEnergyJoules = 0.0;
    double predictedShockThermalEnergyJoules = 0.0;
    double predictedAccretedVolumeCubicMeters = 0.0;
    simulation::crustalImpacts::ImpactCraterRecord predictedCrater{};
    double predictedPeakShockFloorTemperatureKelvin = 1800.0;
    double predictedImpactMeltVolumeCubicMeters = 0.0;
    double predictedMeltFraction = 0.0;
    core::Vector3Double safeLookoutDirectionUnit{0.0, 1.0, 0.0};
    double recommendedLookoutYawRadians = 0.0;
    double recommendedLookoutPitchRadians = 0.25;
    bool hitsSolidCrust = true;
    bool atmosphericEntryEvaluated = false;
    bool airburstOccurred = false;
    double airburstAltitudeMeters = 0.0;
    double atmosphericScaleHeightMeters = 0.0;

    [[nodiscard]] bool operator==(const UpcomingBolideForecast&) const = default;
};

} // namespace derivean::engine::surfaceBolides
