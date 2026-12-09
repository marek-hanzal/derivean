#pragma once

#include <optional>

namespace derivean::simulation::edgeCrackBending {

// Depth of a sharp edge flaw at the mode I growth threshold, measured from the tensile face.
// Empty for invalid inputs, zero opening load or a threshold outside the calibrated range.
[[nodiscard]] std::optional<double> criticalBendingCrackDepthMeters(double surfaceTensionPascals,
    double thicknessMeters, double toughnessPascalRootMeters) noexcept;

} // namespace derivean::simulation::edgeCrackBending
