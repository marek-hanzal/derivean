#pragma once

#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"
#include "seismic-mechanics/schema/SeismicWaveEvent.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <optional>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Immutable permanent bolide impact record observed during a DayTime session so newly entered or
// restored StratifiedMatterVolumeTile instances replay its excavation idempotently at the exact quantum.
struct RecordedBolideCraterHazardEvent {
    std::uint64_t eventIdentifier = 0U;
    std::uint64_t firstObservedQuantumIndex = 0U;
    glm::dvec3 centerDirectionUnit{0.0, 1.0, 0.0};
    double rimRadiusMeters = 0.0;
    double excavationDepthMeters = 0.0;
    double impactThermalHeatingKelvin = 0.0;
};

// Deterministic forcing snapshot captured for one canonical DayTime physical quantum so any lagging
// StratifiedMatterVolumeTile can catch up bit-identically regardless of explorer route or camera motion.
struct RecordedDaytimeQuantumEntry {
    std::uint64_t quantumIndex = 0U;
    double effectivePhysicalEndSeconds = 0.0;
    double surfaceGravityMetersPerSecondSquared = 9.81;
    std::optional<double> overridePrecipitationFluxMetersPerSecond{};
    std::optional<glm::dvec2> overrideWindVelocityEastNorthMetersPerSecond{};
    liveSurfaceTime::ExactLiveSurfaceTimestamp seismicTimestamp{};
    std::vector<seismicMechanics::SeismicWaveEvent> activeSeismicWaves{};
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
