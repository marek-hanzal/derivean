#pragma once

#include "surface-relief/fn/InternalFluvialValleyProfile.hpp"

#include <cstdint>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer::detail::fluvial {

// Tier 3 Péclet-gated hillslope gully and badland rill incision (Perron et al. 2008; Roering et al. 1999): damped by
// badlandGullyRetention on soil-mantled vegetated hillslopes while retaining sharp rills on bare arid badlands.
[[nodiscard]] inline DualScalar evaluateFluvialHillslopeGully(
    const FluvialFlowMeanderFrame& meander, const StreamPowerActivitySample& power, ScalarSlopePair depthHead,
    DualScalar activeDepth, DualScalar profile, glm::dvec2 gradient, double regionalSlope, double aridClimate,
    double glacial, double badlandGullyRetention, std::uint64_t seed) noexcept {
    using namespace fluvialCanyon;
    const double regionalGate =
        smoothStep(gullyRegionalSlopeLowerGradient, gullyRegionalSlopeUpperGradient, regionalSlope);
    const DualScalar regimeGate =
        (1.0 - regionalGate) *
            (aridClimate * smoothStep(gullyAridCanyonDepthLowerMeters, gullyAridCanyonDepthUpperMeters, activeDepth)) +
        regionalGate;
    if (!(activeDepth.value > gullyDepthLowerMeters && regimeGate.value > 0.0 && profile.value > 0.0) ||
        !(power.rawPower * (5.50 * profile.value * (1.0 - profile.value) + 3.50 * regionalSlope) >
          gullyPecletLowerThreshold)) {
        return {};
    }
    const DualScalar peclet = DualScalar{power.rawPower, power.powerSlope * gradient} *
                              (5.50 * profile * (1.0 - profile) + 3.50 * regionalSlope);
    const DualScalar activity = (1.0 - 0.75 * glacial) * regimeGate *
                                smoothStep(gullyDepthLowerMeters, gullyDepthUpperMeters, activeDepth) *
                                smoothStep(gullyPecletLowerThreshold, gullyPecletUpperThreshold, peclet);
    const ScalarSlopePair cap = smoothCapPowerFourScalar(
        {gullyMaximumRelativeDepth * depthHead.value, gullyMaximumRelativeDepth * depthHead.slope},
        gullyMaximumAbsoluteDepthMeters);
    const DualScalar distance =
        evaluateCrease(sampleQuinticNoise(meander.warpedPoint, inverseGullyWavelength, seed ^ gullySeedSalt),
                       gullyCreaseFloor, inverseGullyHalfWidth);
    const DualScalar gully =
        profile * DualScalar{cap.value, cap.slope * gradient} * activity * (1.0 - smoothStep(0.05, 0.90, distance));
    return badlandGullyRetention < 1.0 ? (badlandGullyRetention * gully) : gully;
}

} // namespace derivean::engine::surfaceExplorer::detail::fluvial
