#pragma once

#include "floating-elastic-strip/schema/FloatingElasticStripGeometry.hpp"
#include "floating-elastic-strip/schema/FloatingElasticStripResponse.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::floatingElasticStrip {

// Static deflection of a free-ended, cylindrically bending strip on hydrostatic support.
// The pressure input is upward-positive and excludes the reference weight and buoyancy.
[[nodiscard]] std::optional<FloatingElasticStripResponse> evaluateFloatingElasticStrip(
    const FloatingElasticStripGeometry& geometry, std::span<const double> thicknessesMeters,
    std::span<const double> appliedPressuresPascals);

} // namespace derivean::simulation::floatingElasticStrip
