#pragma once

#include "fluid/type/FluidRingState.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "voxel/type/SurfaceMeshData.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::fluid {

// Multi-scale nested conservative finite-volume fluid cascade spanning 12 resolution rings
// from 0.125 m voxels (8 m) out to 256 m cells (16.384 km) across the curved planetary horizon.
struct NestedFluidCascade {
    static constexpr std::uint32_t activeFluidRingCount = 12U;
    static constexpr std::uint32_t totalRenderedRingCount = 17U;
    static constexpr std::uint32_t ringColumnCount = 64U;

    std::vector<FluidRingState> rings;
    double maximumRelativeVolumeDrift = 0.0;
    double maximumCourantNumber = 0.0;

    // Reusable Ring-0 mesh scratch buffers for 0.125 m voxels + 1/16 vertical surface layers.
    std::vector<std::int32_t> fineIntegerVoxelTopIndex;
    std::vector<std::uint8_t> fineSurfaceLayerSixteenths;
    std::vector<simulation::material::MaterialIdentifier> fineMaterialIdentifiers;
    std::vector<float> scratchFineTopHeightMeters;
    std::vector<float> scratchFineTemperatureKelvin;
    std::vector<float> scratchFineFlowSpeed;

    // Persistent per-ring mesh slices for lock-free parallel surface meshing across worker threads.
    std::vector<voxel::SurfaceMeshData> scratchPerRingMeshes;
};

} // namespace derivean::engine::fluid
