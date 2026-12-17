#pragma once

#include "seismic-mechanics/schema/SeismicWaveEvent.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <span>

namespace derivean::engine::seismicMechanics {

// Evaluates exact causal P-wave, S-wave, and Rayleigh surface wave ground motion (displacement, velocity,
// acceleration, and dynamic shear stress) at observerDirectionUnit from one seismic wave source.
[[nodiscard]] SeismicGroundMotionSample evaluateSingleSeismicWaveMotion(
    const SeismicWaveEvent& waveEvent, const surfaceBolides::ExactBolideTimestamp& currentTimestamp,
    const glm::dvec3& observerDirectionUnit, const glm::dvec3& chartEastUnit, const glm::dvec3& chartUpUnit,
    const glm::dvec3& chartSouthUnit) noexcept;

// Linearly superposes all active physical seismic waves at the observer in chart (east, up, south) coordinates.
[[nodiscard]] SeismicGroundMotionSample evaluateSuperposedSeismicGroundMotion(
    std::span<const SeismicWaveEvent> activeWaves, const surfaceBolides::ExactBolideTimestamp& currentTimestamp,
    const surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters) noexcept;

// Computes exact arrival times [s] for P, S, and Rayleigh waves at a given epicentral arc distance [m].
struct SeismicWaveArrivalTimesSeconds {
    double primaryWaveSeconds = 0.0;
    double shearWaveSeconds = 0.0;
    double rayleighWaveSeconds = 0.0;
};

[[nodiscard]] SeismicWaveArrivalTimesSeconds computeSeismicWaveArrivalTimesSeconds(
    const SeismicWaveEvent& waveEvent, double epicentralDistanceMeters) noexcept;

// Deterministically evaluates peak near-field acceleration and dynamic shear stress at the wave's own world-fixed
// epicenter (zero dependence on observer position or simulation substep size).
struct EpicenterNearFieldPeakMotion {
    double peakGroundAccelerationMetersPerSecondSquared = 0.0;
    double peakDynamicShearStressPascals = 0.0;
};

[[nodiscard]] EpicenterNearFieldPeakMotion evaluateNearFieldEpicenterPeakMotion(
    const SeismicWaveEvent& waveEvent) noexcept;

} // namespace derivean::engine::seismicMechanics
