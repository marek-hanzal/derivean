#pragma once

namespace derivean::core {
class WorkQueue;
}

namespace derivean::world::voronoiSphere {

struct VoronoiSphereGrid;

void populateVoronoiDualEdges(VoronoiSphereGrid& grid, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::world::voronoiSphere
