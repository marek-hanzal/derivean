#pragma once

#include "horizon-envelope-pyramid/constant/HorizonEnvelopeConstants.hpp"
#include "horizon-envelope-pyramid/schema/HorizonElevationConeSample.hpp"
#include "horizon-envelope-pyramid/schema/HorizonEnvelopeCell.hpp"
#include "horizon-envelope-pyramid/schema/HorizonEnvelopePyramid.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::horizonEnvelopePyramid {

// Sample one cell from a chosen pyramid reduction level by chart coordinates (eastMeters, southMeters).
[[nodiscard]] HorizonEnvelopeCell sampleHorizonEnvelopeCell(const HorizonEnvelopePyramid& pyramid, double eastMeters,
                                                            double southMeters, std::uint32_t levelIndex) noexcept;

// Evaluate ridge-and-breakline-preserving elevation at distanceFromObserverMeters (65,536..262,144 m), selecting the
// distance-appropriate pyramid level while retaining sharp peak silhouettes instead of box-averaging them to zero.
[[nodiscard]] double sampleRidgePreservingElevationMeters(const HorizonEnvelopePyramid& pyramid, double eastMeters,
                                                          double southMeters,
                                                          double distanceFromObserverMeters) noexcept;

// March a directional horizon elevation-angle cone outward from (observerEastMeters, observerSouthMeters,
// observerElevationMeters) along azimuthRadians (0 = +east, pi/2 = +south) up to maximumRangeMeters.
// Monotonically non-decreasing with maximumRangeMeters.
[[nodiscard]] HorizonElevationConeSample evaluateDirectionalHorizonCone(
    const HorizonEnvelopePyramid& pyramid, double observerEastMeters, double observerSouthMeters,
    double observerElevationMeters, double azimuthRadians, double maximumRangeMeters) noexcept;

// Evaluate distant-ridge solar cast-shadow visibility in [0, 1] at (sampleEastMeters, sampleSouthMeters,
// sampleElevationMeters) for solarDirectionUnit (east, up, south) using the curved horizon envelope up to
// maximumRangeMeters.
[[nodiscard]] double evaluateDistantRidgeShadowVisibility(
    const HorizonEnvelopePyramid& pyramid, double sampleEastMeters, double sampleSouthMeters,
    double sampleElevationMeters, glm::dvec3 solarDirectionUnit, double maximumRangeMeters,
    double solarAngularRadiusRadians = defaultSolarDiscAngularRadiusRadians) noexcept;

} // namespace derivean::engine::horizonEnvelopePyramid
