#pragma once

#include "column-flexure/schema/TrenchFlexuralLoadWorkspace.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>

namespace derivean::simulation::columnFlexure::detail {

void gatherTrenchStencilAndDistributeShear(const planetColumns::PlanetColumns& columns,
                                           const world::voronoiSphere::VoronoiSphereGrid& grid,
                                           const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                           std::uint32_t trenchCell, double trenchArea, double physicalSigmaMeters,
                                           double supportRadiusMeters, double planetRadiusMeters,
                                           bool hasSeawardDirection, const core::Vector3Double& seawardDirection,
                                           double totalShearForceNewtons, TrenchFlexuralLoadWorkspace& workspace,
                                           std::span<double> trenchDownwardForceNewtons);

} // namespace derivean::simulation::columnFlexure::detail
