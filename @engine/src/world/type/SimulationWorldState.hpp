#pragma once

#include "camera/type/CameraState.hpp"
#include "camera/type/DiagnosticRenderMode.hpp"
#include "camera/type/ViewMode.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "voxel/type/LocalVoxelPatch.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "voxel/type/SurfaceMeshData.hpp"

#include <cstdint>

namespace derivean::engine::world {

struct SimulationWorldState {
    simulation::planet::PlanetConfiguration planetConfiguration;
    simulation::sphere::VoronoiSphereGrid planetGrid;
    simulation::planet::PlanetState planetState;

    voxel::SurfaceAnchor surfaceAnchor;
    voxel::LocalVoxelPatch localVoxelPatch;
    voxel::SurfaceMeshData surfaceVoxelMesh;
    voxel::SurfaceMeshData orbitalGlobeMesh;

    camera::CameraState cameraState;
    camera::ViewMode activeViewMode = camera::ViewMode::OrbitalGlobe;
    camera::DiagnosticRenderMode activeRenderMode = camera::DiagnosticRenderMode::PhysicalBlackbody;

    bool isSimulationPaused = false;
    double timeScaleMultiplier = 1.0;
    std::uint32_t pendingSingleStepCount = 0;

    double lastSimulationStepMilliseconds = 0.0;
    double lastMeshBuildMilliseconds = 0.0;
    bool meshesRequireUpload = true;
};

} // namespace derivean::engine::world
