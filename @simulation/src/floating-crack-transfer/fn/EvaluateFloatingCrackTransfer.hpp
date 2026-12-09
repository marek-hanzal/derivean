#pragma once

#include "floating-crack-growth/schema/FloatingCrackSpecimen.hpp"
#include "floating-crack-transfer/schema/FloatingCrackTransferResult.hpp"
#include "floating-elastic-strip/schema/FloatingElasticStripGeometry.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::floatingCrackTransfer {

// Two open upper-face flaws. Advance the first while the second is held, then allow the second to advance.
[[nodiscard]] std::optional<FloatingCrackTransferResult> evaluateFloatingCrackTransfer(
    const floatingElasticStrip::FloatingElasticStripGeometry& geometry, std::span<const double> thicknessesMeters,
    std::span<const double> appliedPressuresPascals, const floatingCrackGrowth::FloatingCrackSpecimen& firstFlaw,
    const floatingCrackGrowth::FloatingCrackSpecimen& secondFlaw);

} // namespace derivean::simulation::floatingCrackTransfer
