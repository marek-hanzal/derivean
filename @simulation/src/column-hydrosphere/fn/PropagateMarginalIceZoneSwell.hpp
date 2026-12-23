#pragma once

#include "column-hydrosphere/schema/ColumnOceanWindWaveState.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>

namespace derivean::simulation::columnHydrosphere {

// Deterministic multi-source Dijkstra propagation of incident open-ocean swell and marginal-ice-zone penetration
// distance inward from open water into sea-ice columns, plus Timco & Weeks (2010) flexural breakup evaluation.
void propagateMarginalIceZoneSwell(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                   const planetColumns::PlanetColumns& columns,
                                   std::span<const std::uint8_t> openWaterMask,
                                   PlanetaryOceanWindWaveField& fieldInOut);

} // namespace derivean::simulation::columnHydrosphere
