#pragma once

#include <cstdint>

namespace derivean::core {
class WorkQueue;
}

namespace derivean::world::voronoiSphere {

struct VoronoiSphereGrid;

void buildIcosahedralSubdivision(VoronoiSphereGrid& grid, std::uint32_t refinementPasses,
                                 core::WorkQueue* workQueue = nullptr);

} // namespace derivean::world::voronoiSphere
