#pragma once

namespace derivean::simulation::olivineFracture {

// Olivine sensitivity bounds from the 0.6 ± 0.3 MPa sqrt(m) estimate discussed by
// Neveu et al. (2015), §3.2, based on deMartin et al. (2004). See docs/credits.md.
inline constexpr double lowerOpeningToughnessPascalRootMeters = 0.3e6;
inline constexpr double upperOpeningToughnessPascalRootMeters = 0.9e6;

} // namespace derivean::simulation::olivineFracture
