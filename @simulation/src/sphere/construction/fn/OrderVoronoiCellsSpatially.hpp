#pragma once

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::simulation::sphere {

struct VoronoiSphereGrid;

void orderVoronoiCellsSpatially(VoronoiSphereGrid& grid,
                                std::vector<std::array<std::uint32_t, 6>>& orderedIncidentTriangles);

} // namespace derivean::simulation::sphere
