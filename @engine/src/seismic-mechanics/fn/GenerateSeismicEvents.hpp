#pragma once

#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "seismic-mechanics/schema/SeismicWaveEvent.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <optional>
#include <vector>

namespace derivean::engine::seismicMechanics {

// Kanamori (1977) moment magnitude Mw = (2/3) * (log10(M0) - 9.1).
[[nodiscard]] double computeKanamoriMomentMagnitude(double seismicMomentNewtonMeters) noexcept;

// Inverse Kanamori (1977) seismic moment M0 = 10^(1.5 * Mw + 9.1) [N*m].
[[nodiscard]] double computeSeismicMomentFromMagnitude(double momentMagnitude) noexcept;

// Kostrov (1974) seismic moment release rate [N*m/s] for one crustal cell: 2 * mu * V * eps_dot * brittleCoupling.
[[nodiscard]] double computeKostrovCellMomentRateNewtonMetersPerSecond(double shearModulusPascals,
                                                                       double cellAreaSquareMeters,
                                                                       double seismogenicThicknessMeters,
                                                                       double strainRateInvariantPerSecond,
                                                                       double plasticDamage) noexcept;

// Exact analytical expected seismic moment E[M_0] [N*m] for exact truncated Gutenberg-Richter sampling.
[[nodiscard]] double computeTruncatedGutenbergRichterMeanMomentNewtonMeters(
    double minimumMomentMagnitude, double minimumUniformTailProbability,
    double gutenbergRichterSlopeValue = 1.0) noexcept;

// Neutral impact-source payload for seismic wave construction without bolide header coupling.
struct ImpactSeismicSourceDescriptor {
    std::uint64_t eventIdentifier = 0U;
    liveSurfaceTime::ExactLiveSurfaceTimestamp impactTimestamp{};
    core::Vector3Double impactDirectionUnit{0.0, 1.0, 0.0};
    double impactAzimuthRadians = 0.0;
    double kineticEnergyJoules = 0.0;
    double surfaceDeliveredKineticEnergyJoules = 0.0;
    double predictedSeismicRadiatedEnergyJoules = 0.0;
    double craterRimRadiusMeters = 0.0;
    double craterExcavationDepthMeters = 0.0;
    bool atmosphericEntryEvaluated = false;
    bool airburstOccurred = false;
};

// Read-only locator for the nearest active brittle crustal fault and next deterministic natural tectonic earthquake.
struct ActiveFaultForecast {
    bool foundActiveFault = false;
    std::uint32_t surfaceCellIndex = 0U;
    glm::dvec3 unitDirection{0.0, 1.0, 0.0};
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    double greatCircleDistanceMeters = 0.0;
    double strainRatePerSecond = 0.0;
    double plasticDamage = 0.0;
    bool hasUpcomingNaturalQuake = false;
    double nextNaturalQuakeEtaSeconds = 0.0;
    double nextNaturalQuakeMomentMagnitude = 0.0;
    liveSurfaceTime::ExactLiveSurfaceTimestamp nextNaturalQuakeTimestamp{};
};

// Pure read-only query finding the nearest active brittle fault cell and scanning future deterministic 60 s buckets.
[[nodiscard]] ActiveFaultForecast findNearestActiveFaultAndNaturalQuakeForecast(
    const planetRun::Snapshot* snapshot, const surfaceExplorer::SurfaceRelief* relief, std::uint64_t planetSeed,
    double planetRadiusMeters, const glm::dvec3& referenceDirectionUnit,
    const liveSurfaceTime::ExactLiveSurfaceTimestamp& currentTimestamp,
    double maximumLookaheadSeconds = 86'400.0) noexcept;

// Builds an authoritative physical seismic wave source from a neutral impact descriptor (Teanby & Wookey 2011).
[[nodiscard]] SeismicWaveEvent buildSeismicWaveFromImpactSource(const ImpactSeismicSourceDescriptor& impactSource,
                                                                const LocalCrustalElasticProperties& elasticProperties,
                                                                double planetRadiusMeters,
                                                                double surfaceGravityMetersPerSecondSquared) noexcept;

// Compatibility adapter accepting any impact forecast payload exposing the impact seismic fields.
template <typename ImpactForecast>
    requires requires(const ImpactForecast& forecast) {
        forecast.eventIdentifier;
        forecast.impactTimestamp;
        forecast.impactDirectionUnit;
        forecast.impactAzimuthRadians;
        forecast.kineticEnergyJoules;
        forecast.surfaceDeliveredKineticEnergyJoules;
        forecast.predictedSeismicRadiatedEnergyJoules;
        forecast.predictedCrater.rimRadiusMeters;
        forecast.predictedCrater.excavationDepthMeters;
        forecast.atmosphericEntryEvaluated;
        forecast.airburstOccurred;
    }
[[nodiscard]] inline SeismicWaveEvent buildSeismicWaveFromBolideImpact(
    const ImpactForecast& forecast, const LocalCrustalElasticProperties& elasticProperties, double planetRadiusMeters,
    double surfaceGravityMetersPerSecondSquared) noexcept {
    return buildSeismicWaveFromImpactSource(
        ImpactSeismicSourceDescriptor{
            .eventIdentifier = forecast.eventIdentifier,
            .impactTimestamp = forecast.impactTimestamp,
            .impactDirectionUnit = forecast.impactDirectionUnit,
            .impactAzimuthRadians = forecast.impactAzimuthRadians,
            .kineticEnergyJoules = forecast.kineticEnergyJoules,
            .surfaceDeliveredKineticEnergyJoules = forecast.surfaceDeliveredKineticEnergyJoules,
            .predictedSeismicRadiatedEnergyJoules = forecast.predictedSeismicRadiatedEnergyJoules,
            .craterRimRadiusMeters = static_cast<double>(forecast.predictedCrater.rimRadiusMeters),
            .craterExcavationDepthMeters = static_cast<double>(forecast.predictedCrater.excavationDepthMeters),
            .atmosphericEntryEvaluated = forecast.atmosphericEntryEvaluated,
            .airburstOccurred = forecast.airburstOccurred,
        },
        elasticProperties, planetRadiusMeters, surfaceGravityMetersPerSecondSquared);
}

// Builds an explicit physical tectonic fault rupture event at epicenterDirectionUnit with moment magnitude Mw.
[[nodiscard]] SeismicWaveEvent buildTectonicSeismicWaveEvent(
    std::uint64_t eventIdentifier, const liveSurfaceTime::ExactLiveSurfaceTimestamp& originTimestamp,
    const glm::dvec3& epicenterDirectionUnit, const glm::dvec3& strikeAxisUnit, double momentMagnitude,
    double hypocenterDepthMeters, const LocalCrustalElasticProperties& elasticProperties,
    double planetRadiusMeters) noexcept;

// Deterministically schedules tectonic earthquakes inside [windowStart, windowEnd) within the observer's 250 km
// seismic horizon strictly from authoritative L_surface strainRate, plasticDamage, and EOS shear modulus mu.
[[nodiscard]] std::vector<SeismicWaveEvent> generateTectonicSeismicEventsInInterval(
    std::uint64_t planetSeed, const liveSurfaceTime::ExactLiveSurfaceTimestamp& windowStart,
    const liveSurfaceTime::ExactLiveSurfaceTimestamp& windowEnd, const planetRun::Snapshot* snapshot,
    const surfaceExplorer::SurfaceRelief* relief, const glm::dvec3& observerDirectionUnit, double planetRadiusMeters);

// Deterministically finds the earliest tectonic earthquake inside [windowStart, windowEnd) without allocating an event
// list.
[[nodiscard]] std::optional<SeismicWaveEvent> findEarliestTectonicSeismicEventInInterval(
    std::uint64_t planetSeed, const liveSurfaceTime::ExactLiveSurfaceTimestamp& windowStart,
    const liveSurfaceTime::ExactLiveSurfaceTimestamp& windowEnd, const planetRun::Snapshot* snapshot,
    const surfaceExplorer::SurfaceRelief* relief, const glm::dvec3& observerDirectionUnit, double planetRadiusMeters);

} // namespace derivean::engine::seismicMechanics
