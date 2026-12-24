#pragma once

#include "column-tectonics/schema/CellDeformationStencilSample.hpp"
#include "column-tectonics/schema/ColumnDeformationFieldSnapshot.hpp"
#include "column-tectonics/schema/StaticStrainRateGeometry.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cmath>
#include <span>

namespace derivean::simulation::columnTectonics::detail {

[[nodiscard]] inline double sanitizeFiniteDouble(double value) noexcept {
    return std::isfinite(value) ? value : 0.0;
}

// Builds one column's double-angle nematic strike tensor (Bigun & Granlund 1987) and signed cross-strike asymmetry
// guide from local Killing-invariant strain rates, crustal/topographic gradients, slab-pull vergence, and fabric.
void buildCellNematicAndAsymmetryGuide(const CellDeformationStencilSample& sample, double& rawNematicOneOut,
                                       double& rawNematicTwoOut, double& asymmetryGuideEastOut,
                                       double& asymmetryGuideNorthOut) noexcept;

// Smooths per-column nematic orientation tensors across Voronoi neighbors using exact isometric Levi-Civita parallel
// transport on S^2, resolves canonical unit strike sign without cardinal-axis jitter, and projects cross-strike
// asymmetry onto the right-hand cross-strike normal.
void resolveCoherentPrincipalStrikeAndPolarity(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                               const StaticStrainRateGeometry& strainRateGeometry,
                                               std::span<const double> rawNematicOne,
                                               std::span<const double> rawNematicTwo,
                                               std::span<const double> asymmetryGuideEast,
                                               std::span<const double> asymmetryGuideNorth,
                                               ColumnDeformationFieldSnapshot& snapshot) noexcept;

} // namespace derivean::simulation::columnTectonics::detail
