#pragma once

#include <cstdint>

namespace derivean::simulation::sphere {

struct VoronoiSphereGrid;

void buildIcosahedralSubdivision(VoronoiSphereGrid& grid, std::uint32_t refinementPasses);

} // namespace derivean::simulation::sphere
