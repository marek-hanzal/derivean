#pragma once

#include "camera/type/CameraState.hpp"
#include "camera/type/ViewMode.hpp"
#include "fluid/service/FluidWorkerPool.hpp"
#include "fluid/type/NestedFluidCascade.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "voxel/type/SurfaceMeshData.hpp"

#include <cstdint>
#include <memory>

namespace derivean::engine::world {

struct SimulationWorldState {
    simulation::planet::PlanetConfiguration planetConfiguration;
    simulation::sphere::VoronoiSphereGrid planetGrid;
    simulation::planet::PlanetState planetState;

    voxel::SurfaceAnchor surfaceAnchor;
    fluid::NestedFluidCascade fluidCascade;
    std::unique_ptr<fluid::FluidWorkerPool> fluidWorkerPool;

    voxel::SurfaceMeshData surfaceVoxelMesh;
    voxel::SurfaceMeshData orbitalGlobeMesh;

    camera::CameraState cameraState;
    camera::ViewMode activeViewMode = camera::ViewMode::OrbitalGlobe;

    bool isSimulationPaused = false;
    std::uint32_t pendingSingleStepCount = 0U;

    double lastSimulationStepMilliseconds = 0.0;
    double lastMeshBuildMilliseconds = 0.0;
    bool meshesRequireUpload = true;
};

} // namespace derivean::engine::world
