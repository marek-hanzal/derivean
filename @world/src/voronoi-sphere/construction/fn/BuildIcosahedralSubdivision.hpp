#pragma once

#include <cstdint>

namespace derivean::world::voronoiSphere {

struct VoronoiSphereGrid;

void buildIcosahedralSubdivision(VoronoiSphereGrid& grid, std::uint32_t refinementPasses);

} // namespace derivean::world::voronoiSphere
