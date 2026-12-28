#pragma once

#include "brittle-discontinuity/schema/JointCleavageTensor.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::brittleDiscontinuity {

// Computes a 3D bed-thickness- and competence-scaled joint and bedding cleavage tensor
// (Ladeira & Price 1981, J. Struct. Geol. 3(2):179-183, DOI 10.1016/0191-8141(81)90013-4; docs/credits.md).
// Thin mechanical beds follow linear spacing S proportional to H_bed while thick beds saturate asymptotically.
[[nodiscard]] JointCleavageTensor evaluateJointCleavageTensor(
    double bedThicknessMeters, double competenceFraction, double brittleDamageFraction, double fabricCoherenceFraction,
    const glm::dvec3& beddingNormalUnit, const glm::dvec3& strikeUnit, double signedHorizontalConvergencePerSecond,
    double coolingContractionFraction) noexcept;

} // namespace derivean::engine::brittleDiscontinuity
