#pragma once

namespace derivean::simulation::postImpact {

// Sakamaki et al. (2010), dry peridotite at 2100 K. See the covered melt release in docs/architecture.md.
inline constexpr double dryPeridotiteMeltBulkModulusAtZeroPressurePascals = 24e9;
inline constexpr double dryPeridotiteMeltBulkModulusPressureDerivative = 7.3;
inline constexpr double dryPeridotiteMeltMeasuredPressureLimitPascals = 2.5e9;
inline constexpr double coveredMeltControlMassFraction = 1e-5;

} // namespace derivean::simulation::postImpact
