#pragma once

#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"
#include "seismic-mechanics/schema/SeismicWaveEvent.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <span>

namespace derivean::engine::seismicMechanics {

// Evaluates exact causal P-wave, S-wave, and Rayleigh surface wave ground motion (displacement, velocity,
// acceleration, and dynamic shear stress) at observerDirectionUnit from one seismic wave source.
[[nodiscard]] SeismicGroundMotionSample evaluateSingleSeismicWaveMotion(
    const SeismicWaveEvent& waveEvent, const liveSurfaceTime::ExactLiveSurfaceTimestamp& currentTimestamp,
    const glm::dvec3& observerDirectionUnit, const glm::dvec3& chartEastUnit, const glm::dvec3& chartUpUnit,
    const glm::dvec3& chartSouthUnit) noexcept;

// Linearly superposes all active physical seismic waves at the observer in chart (east, up, south) coordinates.
[[nodiscard]] SeismicGroundMotionSample evaluateSuperposedSeismicGroundMotion(
    std::span<const SeismicWaveEvent> activeWaves, const liveSurfaceTime::ExactLiveSurfaceTimestamp& currentTimestamp,
    const surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters) noexcept;

// Computes exact arrival times [s] for P, S, and Rayleigh waves at a given epicentral arc distance [m].
struct SeismicWaveArrivalTimesSeconds {
    double primaryWaveSeconds = 0.0;
    double shearWaveSeconds = 0.0;
    double rayleighWaveSeconds = 0.0;
};

[[nodiscard]] SeismicWaveArrivalTimesSeconds computeSeismicWaveArrivalTimesSeconds(
    const SeismicWaveEvent& waveEvent, double epicentralDistanceMeters) noexcept;

} // namespace derivean::engine::seismicMechanics
