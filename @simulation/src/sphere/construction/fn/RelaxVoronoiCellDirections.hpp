#pragma once

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::simulation::sphere {

struct VoronoiSphereGrid;

std::vector<std::array<std::uint32_t, 6>> relaxVoronoiCellDirections(VoronoiSphereGrid& grid,
                                                                     std::uint32_t lloydRelaxationIterations);

} // namespace derivean::simulation::sphere
