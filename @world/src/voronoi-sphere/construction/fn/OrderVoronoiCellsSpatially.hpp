#pragma once

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::core {
class WorkQueue;
}

namespace derivean::world::voronoiSphere {

struct VoronoiSphereGrid;

void orderVoronoiCellsSpatially(VoronoiSphereGrid& grid,
                                std::vector<std::array<std::uint32_t, 6>>& orderedIncidentTriangles,
                                core::WorkQueue* workQueue = nullptr);

} // namespace derivean::world::voronoiSphere
