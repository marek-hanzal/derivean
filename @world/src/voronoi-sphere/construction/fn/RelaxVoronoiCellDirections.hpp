#pragma once

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::core {
class WorkQueue;
}

namespace derivean::world::voronoiSphere {

struct VoronoiSphereGrid;

std::vector<std::array<std::uint32_t, 6>> relaxVoronoiCellDirections(VoronoiSphereGrid& grid,
                                                                     std::uint32_t lloydRelaxationIterations,
                                                                     core::WorkQueue* workQueue = nullptr);

} // namespace derivean::world::voronoiSphere
