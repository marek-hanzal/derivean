#pragma once

#include "floating-elastic-strip/schema/FloatingElasticStripGeometry.hpp"
#include "floating-elastic-strip/schema/FloatingElasticStripResponse.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::floatingElasticStrip {

// Static deflection of a free-ended, cylindrically bending strip on hydrostatic support.
// The pressure input is upward-positive and excludes the reference weight and buoyancy.
// Optional scales multiply the flexural stiffness at the cell's curvature sample.
// An open face index separates its preceding and following cells with free ends.
[[nodiscard]] std::optional<FloatingElasticStripResponse> evaluateFloatingElasticStrip(
    const FloatingElasticStripGeometry& geometry, std::span<const double> thicknessesMeters,
    std::span<const double> appliedPressuresPascals, std::span<const double> bendingStiffnessScales = {},
    std::optional<std::size_t> openFaceIndex = std::nullopt);

} // namespace derivean::simulation::floatingElasticStrip
