#pragma once

#include "floating-crack-growth/schema/FloatingCrackGrowthResult.hpp"
#include "floating-crack-growth/schema/FloatingCrackSpecimen.hpp"
#include "floating-elastic-strip/schema/FloatingElasticStripGeometry.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::floatingCrackGrowth {

// Controlled quasistatic advance of one existing upper-face edge flaw at fixed wave pressure.
// Optional scales describe other fixed, open flaws. The advancing cell supplies its own scale.
[[nodiscard]] std::optional<FloatingCrackGrowthResult> evaluateFloatingCrackGrowth(
    const floatingElasticStrip::FloatingElasticStripGeometry& geometry, std::span<const double> thicknessesMeters,
    std::span<const double> appliedPressuresPascals, const FloatingCrackSpecimen& specimen,
    std::span<const double> fixedBendingStiffnessScales = {});

} // namespace derivean::simulation::floatingCrackGrowth
