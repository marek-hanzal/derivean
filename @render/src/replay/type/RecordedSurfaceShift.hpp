#pragma once

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include <array>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::simulation {

// Single kinematic shift recorded for a surface region at a specific committed timeline index.
// planetFallbackState = {depthAnomalyMeters, specificEnthalpyEquivalentKelvin, gpuMaterialIndex, bedrockMeters}.
// Planetary Delaunay spatial patches are reconstructed on demand from deduplicated epoch-keyed vertex
// snapshots on SurfaceRegionPersistenceState rather than copying 6 KB per shift (#107).
struct RecordedSurfaceShift {
    std::uint64_t eventIndex = 0ULL;
    double deltaEastMeters = 0.0;
    double deltaNorthMeters = 0.0;
    glm::vec4 planetFallbackState{0.0f, 2583.3333f, 83.0f, 0.0f};
    double planetFallbackSpecificEnthalpyEquivalentKelvin = 2583.3333333333335; // Full FP64 fallback enthalpy (#86)
    double planetThermalColumnDepthMeters = 0.0;
    engine::voxel::SurfaceAnchor targetAnchor{};
    SurfaceAnchorInteriorColumn targetInteriorColumn{};
    std::uint64_t planetSnapshotEpoch = 0ULL;
    derivean::simulation::material::MaterialIdentifier primaryFluidMaterial =
        derivean::simulation::material::MaterialIdentifier::SilicateMagma;
    std::array<double, engine::gpu::gpuSurfaceDomainCount> postShiftRemainderEastMeters{};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> postShiftRemainderNorthMeters{};
    bool updatesInteriorColumn = false;
    bool hasSpatialPatch = false;
};

} // namespace derivean::render::simulation
