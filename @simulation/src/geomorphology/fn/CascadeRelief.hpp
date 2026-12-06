#pragma once

#include "geomorphology/fn/CascadeBuild.hpp"

namespace derivean::geomorphology {

// Lithology-controlled bedrock erodibility relative to reference crystalline rock
// (Sklar & Dietrich 2001, Geology 29, K proportional to tensile strength^-2;
// Stock & Montgomery 1999, docs/credits/landscape.md).
double lithologyErodibility(const CascadeLithology& lith) noexcept;

// Whipple & Tucker (1999) / Howard (1994) stream-power bedrock incision rate factor
// E = K(lith) * Q_norm^0.45 * S^1.0 (concavity theta = m/n = 0.45).
double streamPowerIncisionFactor(double dischargeM3Yr, double slope,
                                 const CascadeLithology& lith) noexcept;

namespace detail {

// Authoritative tectonic/structural sub-grid relief synthesis for real planetary tiles
// (collisional strike ridges, Andersonian fault-block escarpments + facets, volcanic edifices).
void applyStructuralTectonicRelief(CascadeTile& tile, const CascadeBuildScratch& scratch,
                                   const CascadeBuildOptions& options, core::Workers* workers);

// Sphere-native mountain relief, fault-block range front sharpening (straight escarpments,
// perpendicular mountain-front catchments, triangular facets, coalescing alluvial fans),
// differential lithologic erosion, and Roering et al. (1999) nonlinear hillslope creep
// on old crystalline uplands.
void runCascadeReliefPass(CascadeTile& tile, const CascadeBuildScratch& scratch,
                          const CascadeBuildOptions& options, core::Workers* workers);

} // namespace detail
} // namespace derivean::geomorphology
