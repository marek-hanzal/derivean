#pragma once

#include "history/constant/HistoryConstants.hpp"
#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::seismicMechanics {

enum class SeismicEventSourceKind : std::uint8_t {
    TectonicFaultRupture = 0U,
    BolideImpact = 1U,
};

// Authoritative physical seismic wave source propagating P, S, and Rayleigh waves across the planetary crust.
struct SeismicWaveEvent {
    std::uint64_t eventIdentifier = 0U;
    std::uint64_t historyEventIdentifier = simulation::history::invalidHistoryEventIdentifier;
    std::uint64_t causeHistoryEventIdentifier = simulation::history::invalidHistoryEventIdentifier;
    SeismicEventSourceKind sourceKind = SeismicEventSourceKind::TectonicFaultRupture;
    liveSurfaceTime::ExactLiveSurfaceTimestamp originTimestamp{};
    glm::dvec3 epicenterDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 strikeAxisUnit{1.0, 0.0, 0.0};
    double planetRadiusMeters = 6.371e6;
    double hypocenterDepthMeters = 2'000.0;
    double seismicMomentNewtonMeters = 0.0;
    double momentMagnitude = 0.0;
    double radiatedSeismicEnergyJoules = 0.0;
    double primaryWaveSpeedMetersPerSecond = 6'000.0;
    double shearWaveSpeedMetersPerSecond = 3'500.0;
    double rayleighWaveSpeedMetersPerSecond = 3'200.0;
    double crustDensityKilogramsPerCubicMeter = 2'950.0;
    double dominantFrequencyHertz = 2.4;
    double sourceDurationSeconds = 1.6;
    double qualityFactorPrimary = 450.0;
    double qualityFactorShear = 220.0;
    double qualityFactorRayleigh = 140.0;
    double coseismicVerticalOffsetMeters = 0.0;
    double faultLengthMeters = 120.0;
    double faultWidthMeters = 60.0;
    double maximumPropagationLifetimeSeconds = 35.0;
    std::uint32_t sourceSurfaceCellIndex = 0U;
    bool hasSourceSurfaceCellIndex = false;
    bool triggeredNearFieldFissure = false;
    bool triggeredNearFieldRockfall = false;
    double highestEvaluatedRockfallAccelerationMetersPerSecondSquared = 0.0;
    bool injectedSeabedTsunami = false;
};

// Instantaneous physical seismic ground motion at an observation point in local chart (east, up, south) axes.
struct SeismicGroundMotionSample {
    glm::dvec3 displacementChartMeters{0.0, 0.0, 0.0};
    glm::dvec3 velocityChartMetersPerSecond{0.0, 0.0, 0.0};
    glm::dvec3 accelerationChartMetersPerSecondSquared{0.0, 0.0, 0.0};
    double peakGroundAccelerationMetersPerSecondSquared = 0.0;
    double peakGroundVelocityMetersPerSecond = 0.0;
    double dynamicShearStressPascals = 0.0;
    bool primaryWaveArrived = false;
    bool shearWaveArrived = false;
    bool rayleighWaveArrived = false;
};

} // namespace derivean::engine::seismicMechanics
