#pragma once

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::world::voronoiSphere {

struct VoronoiSphereGrid;

void populateVoronoiGeometry(VoronoiSphereGrid& grid,
                             const std::vector<std::array<std::uint32_t, 6>>& orderedIncidentTriangles);

} // namespace derivean::world::voronoiSphere
