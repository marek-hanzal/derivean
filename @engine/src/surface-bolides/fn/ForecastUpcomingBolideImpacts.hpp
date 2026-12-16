#pragma once

#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "surface-bolides/schema/UpcomingBolideForecast.hpp"

#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>

namespace derivean::engine::surfaceBolides {

struct BolideForecastQuery {
    std::uint64_t planetSeed = 0U;
    ExactBolideTimestamp startTimestamp{};
    double lookaheadDurationSeconds = localBolideDefaultForecastHorizonSeconds;
    std::size_t maximumForecastCount = 8U;
    double planetRadiusMeters = 6.371e6;
    double surfaceGravityMetersPerSecondSquared = 9.81;
    double escapeVelocityMetersPerSecond = 11'186.0;
    simulation::crustalImpacts::BolideSpeciesCatalog speciesCatalog{};
    simulation::crustalImpacts::LocalImpactTargetProperties defaultTargetProperties{};
    std::function<simulation::crustalImpacts::LocalImpactTargetProperties(const core::Vector3Double&)>
        sampleTargetAtDirection{};
    bool filterByObserverRange = false;
    core::Vector3Double observerDirectionUnit{0.0, 1.0, 0.0};
    double maximumObserverSurfaceRangeMeters = 0.0;
    std::uint64_t forcedWatchEventIdentifier = 0U;
};

struct LocalBolideArrivalEvent {
    ExactBolideTimestamp impactTimestamp{};
    simulation::crustalImpacts::PhysicalBolideImpactEvent impactEvent{};

    [[nodiscard]] bool operator==(const LocalBolideArrivalEvent&) const = default;
};

// Dimensionless Neukum, Ivanov & Hartmann (2001) + Marchi et al. (2014) impactor flux enhancement factor relative to
// modern 4.568 Gyr Earth (= 1.0x at t -> infinity; ~20,000x at t = 0 Hadean).
[[nodiscard]] double computeImpactorFluxRateFactor(double planetAgeSeconds) noexcept;

// Analytical expected count of local-scale physical bolides (0.5 m - 12.0 m) arriving planet-wide across
// [beginSeconds, endSeconds), scaled by Brown et al. (2002) modern Earth flux, surface area, and chronology.
[[nodiscard]] double integrateExpectedLocalBolideCount(double beginSeconds, double endSeconds,
                                                       double planetRadiusMeters) noexcept;

// Generates the exact chronologically sorted stream of local-scale physical bolides arriving in [beginTimestamp,
// endTimestamp) using fixed 600 s integer absolute-time buckets seeded solely from (planetSeed, bucketIndex) for
// strict dt-invariance and sub-nanosecond precision even at 4.568 Gyr.
[[nodiscard]] std::vector<LocalBolideArrivalEvent> generateLocalBolideImpactsInInterval(
    std::uint64_t planetSeed, const ExactBolideTimestamp& beginTimestamp, const ExactBolideTimestamp& endTimestamp,
    double planetRadiusMeters, double escapeVelocityMetersPerSecond,
    const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog);

// Forecasts the next upcoming physical bolides (both local 0.5-12 m Day-Time bolides and any macro bolide from
// generateBolideImpactStream falling within the horizon), computing crater morphometry and safe lookout framing.
[[nodiscard]] std::vector<UpcomingBolideForecast> forecastUpcomingBolideImpacts(const BolideForecastQuery& query);

// Computes deterministic safe lookout position max(120 m, 2.8 * semiMajorRimRadius) perpendicular-uprange from the
// impact site plus recommended yaw and pitch framing both the impact ground point and incoming sky trajectory.
void computeBolideSafeLookoutFraming(const core::Vector3Double& impactDirectionUnit, double impactAngleRadians,
                                     double impactAzimuthRadians, double rimRadiusMeters, double planetRadiusMeters,
                                     core::Vector3Double& safeLookoutDirectionUnitOut,
                                     double& recommendedLookoutYawRadiansOut,
                                     double& recommendedLookoutPitchRadiansOut) noexcept;

// Computes physical shock-heated crater floor peak temperature [K] from vertical impact speed and shock pressure.
[[nodiscard]] double computePeakShockCraterFloorTemperatureKelvin(
    const simulation::crustalImpacts::PhysicalBolideImpactEvent& bolide,
    const simulation::crustalImpacts::BolideImpactSurfaceResponse& response,
    const simulation::crustalImpacts::LocalImpactTargetProperties& target) noexcept;

// Builds a deterministic unique 64-bit event identifier from an incoming physical bolide event.
[[nodiscard]] std::uint64_t computeBolideEventIdentifier(
    std::uint64_t planetSeed, const ExactBolideTimestamp& impactTimestamp,
    const simulation::crustalImpacts::PhysicalBolideImpactEvent& bolide, bool isMacroStreamEvent) noexcept;

} // namespace derivean::engine::surfaceBolides
