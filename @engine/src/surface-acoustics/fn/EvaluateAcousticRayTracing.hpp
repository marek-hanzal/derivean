#pragma once

#include "surface-acoustics/schema/AcousticEarlyReflectionTap.hpp"
#include "surface-acoustics/schema/AcousticEnvironmentSnapshot.hpp"
#include "surface-acoustics/schema/AcousticRayTracingConfiguration.hpp"
#include "surface-occlusion/schema/SignedDistanceFieldQuery.hpp"

#include <cstddef>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::engine::surfaceAcoustics {

// Traces 16-32 stratified antipodal 3D signed-distance acoustic rays around the listener's ears to synthesize early
// reflection taps and position-invariant Eyring Auto-RT60 late reverberation parameters without manual reverb boxes
// (#809). References: Eyring (1930); Schissler & Manocha (2016); Kuttruff (2017) (docs/credits.md).
[[nodiscard]] AcousticEnvironmentSnapshot evaluateAcousticRayTracing(
    const surfaceOcclusion::SignedDistanceFieldQuery& query, glm::dvec3 listenerPositionChartMeters,
    glm::dvec3 listenerRightChartUnit, glm::dvec3 listenerUpChartUnit, glm::dvec3 listenerForwardChartUnit,
    const AcousticRayTracingConfiguration& configuration = {}) noexcept;

// Mirrors an external point sound source across the dominant boundary planes discovered in environmentSnapshot
// (Allen & Berkley 1979 image-source method), validating each reflection path against the 3D signed-distance field.
[[nodiscard]] std::size_t evaluatePointSourceImageReflections(
    const surfaceOcclusion::SignedDistanceFieldQuery& query, const AcousticEnvironmentSnapshot& environmentSnapshot,
    glm::dvec3 sourcePositionChartMeters, glm::dvec3 listenerPositionChartMeters, glm::dvec3 listenerRightChartUnit,
    glm::dvec3 listenerUpChartUnit, glm::dvec3 listenerForwardChartUnit,
    std::span<AcousticEarlyReflectionTap> outputTaps, double atmosphericPressureScale = 1.0) noexcept;

// Exponentially smooths scalar acoustic parameters across frames so walking across overhangs or enclosure portals
// produces click-free continuous transitions.
[[nodiscard]] AcousticEnvironmentSnapshot smoothAcousticEnvironmentSnapshot(
    const AcousticEnvironmentSnapshot& previousSnapshot, const AcousticEnvironmentSnapshot& targetSnapshot,
    double deltaSeconds, double smoothingTimeConstantSeconds = 0.14) noexcept;

} // namespace derivean::engine::surfaceAcoustics
