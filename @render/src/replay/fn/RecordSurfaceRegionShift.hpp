#pragma once

#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include <glm/vec4.hpp>

namespace derivean::render::simulation {

// Records an incremental kinematic shift (e.g. player walking or flying) into the active region's history.
void recordActiveRegionShift(
    SurfaceRegionPersistenceState& persistence,
    const engine::voxel::SurfaceAnchor& updatedAnchor,
    double shiftDeltaEastMeters,
    double shiftDeltaNorthMeters,
    const glm::vec4& planetFallbackState,
    double planetFallbackSpecificEnthalpyEquivalentKelvin,
    double planetThermalColumnDepthMeters,
    const SurfaceAnchorInteriorColumn& targetInteriorColumn,
    bool updatesInteriorColumn,
    std::uint64_t planetSnapshotEpoch,
    derivean::simulation::material::MaterialIdentifier primaryFluidMaterial,
    bool hasSpatialPatch,
    const std::array<double, engine::gpu::gpuSurfaceDomainCount>& postShiftRemainderEastMeters,
    const std::array<double, engine::gpu::gpuSurfaceDomainCount>& postShiftRemainderNorthMeters
);

} // namespace derivean::render::simulation
