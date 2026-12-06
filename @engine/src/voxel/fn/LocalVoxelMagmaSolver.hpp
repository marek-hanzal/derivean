#pragma once

#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "voxel/type/LocalVoxelPatch.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "voxel/type/VoxelColumnSample.hpp"

namespace derivean::engine::voxel {

// Initializes the authoritative 0.125 m local voxel magma field at the landed SurfaceAnchor,
// inheriting mean temperature, elevation datum, and flow momentum from the hosting Voronoi cell.
LocalVoxelPatch initializeLocalVoxelPatch(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& planetState,
    const SurfaceAnchor& surfaceAnchor,
    std::uint32_t columnCountEast = 64U,
    std::uint32_t columnCountNorth = 64U
);

// Shifts the sliding fine-scale voxel patch by integer column offsets as the player walks across the planet.
void shiftLocalVoxelPatchColumns(
    LocalVoxelPatch& patch,
    std::int32_t shiftColumnsEast,
    std::int32_t shiftColumnsNorth
);

// Advances the local 0.125 m magma field using conservative finite-volume Rusanov shallow-water
// waves, conservative upwind enthalpy transport, and implicit Giordano-Russell-Dingwell viscous drag,
// then quantizes physical height into 1/8 m voxels and 1/16 (7.8125 mm) vertical surface layers.
void advanceLocalVoxelPatch(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& planetState,
    const SurfaceAnchor& surfaceAnchor,
    LocalVoxelPatch& patch,
    double requestedDeltaSeconds
);

VoxelColumnSample sampleLocalVoxelColumn(
    const LocalVoxelPatch& patch,
    std::uint32_t columnEastIndex,
    std::uint32_t columnNorthIndex
) noexcept;

} // namespace derivean::engine::voxel
