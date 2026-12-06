#pragma once

#include "geomorphology/fn/CascadeBuild.hpp"

namespace derivean::geomorphology {

// Milankovitch orbital glacial-cycle ELA excursion (m) driven by 41 kyr obliquity and
// 100 kyr eccentricity pacing (Laskar et al. 2004; Huybers 2006, docs/credits/ice.md).
double milankovitchElaOffsetM(double ageYears) noexcept;

// Authoritative ground surface temperature estimate (K) on the sphere from latitude (unitDir.z),
// elevation above sea level (6.5 K/km lapse rate), and Milankovitch glacial-cycle pacing.
double estimateGroundTemperatureK(geometry::Vec3 unitDir, double elevAboveSeaM,
                                  double ageYears) noexcept;

// Active-layer freeze-thaw sorting intensity in [0, 1] for subaerial permafrost patterned ground
// (Kessler & Werner 2003, Science 299; peaks in seasonal-thaw permafrost 256..273 K, strictly zero
// under standing water (> 0.05 m), thick glacier ice (>= 5 m), arid ground, or warm unfrozen ground).
double freezeThawSortingIndex(double groundTempK, double iceThicknessM,
                              double waterDepthM = 0.0, double poreMoisture = 1.0) noexcept;

namespace detail {

void applyPeriglacialPatternedGround(CascadeTile& tile, const CascadeBuildScratch& scratch,
                                     core::Workers* workers);

// Sphere-native Milankovitch glacial & periglacial refinement pass:
//   1. Mass-conserving snow shedding off > 40 deg headwalls onto valley glaciers (Gruber 2007).
//   2. Hallet (1979) / MacGregor et al. (2000) / Herman et al. (2015) sliding-speed^2 abrasion
//      carving flat-floored U-shaped glacial troughs (Harbor 1992), cirques, aretes, horns,
//      hanging valleys, and Boulton & Hindmarsh (1987) lateral/terminal moraines.
//   3. Kessler & Werner (2003) freeze-thaw sorting encoding stone circles, stripes, and blockfields
//      directly into authoritative surface lithology and regolith fields.
void runCascadeGlacialPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                           const CascadeBuildOptions& options, core::Workers* workers);

} // namespace detail
} // namespace derivean::geomorphology
