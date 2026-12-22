#pragma once

#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "column-flexure/schema/TrenchFlexuralLoadWorkspace.hpp"
#include "column-flexure/schema/TrenchStencilCell.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>

namespace derivean::simulation::columnFlexure {

// Distributes one active subduction trench column's vertical shear load V_0 * L_strike and plastic-collapse-capped
// seaward bending moment M_0 * L_strike over a deterministic resolution-independent flexural neighborhood on the
// trench and subducting oceanic plate. Guarantees exact shear-force conservation (sum w_k = 1), exact zero net force
// of the moment dipole (sum d_k = 0), and exact first moment (sum d_k * s_k = 1) across all Voronoi resolutions.
void accumulateResolutionIndependentTrenchLoad(const planetColumns::PlanetColumns& columns,
                                               const world::voronoiSphere::VoronoiSphereGrid& grid,
                                               const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                               std::uint32_t trenchCell, double trenchElasticThicknessMeters,
                                               double gravityMetersPerSecondSquared, double planetRadiusMeters,
                                               TrenchFlexuralLoadWorkspace& workspace,
                                               std::span<double> trenchDownwardForceNewtons);

} // namespace derivean::simulation::columnFlexure
