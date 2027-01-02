#pragma once

#include "surface-acoustics/constant/AcousticPropagationConstants.hpp"
#include "surface-acoustics/schema/AcousticDopplerSample.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceAcoustics {

// Evaluates exact classical acoustic Doppler pitch ratio, Mach-cone onset, propagation delay, spherical spreading,
// high-frequency atmospheric absorption, and stereo panning for a moving source and listener in a moving medium (#809).
[[nodiscard]] AcousticDopplerSample evaluateAcousticDoppler(
    glm::dvec3 sourcePositionChartMeters, glm::dvec3 sourceVelocityChartMetersPerSecond,
    glm::dvec3 listenerPositionChartMeters, glm::dvec3 listenerVelocityChartMetersPerSecond,
    glm::dvec3 listenerRightChartUnit, glm::dvec3 mediumWindVelocityChartMetersPerSecond,
    double speedOfSoundMetersPerSecond = standardSeaLevelSpeedOfSoundMetersPerSecond,
    double atmosphericPressureScale = 1.0, double referenceDistanceMeters = 1.5) noexcept;

} // namespace derivean::engine::surfaceAcoustics
