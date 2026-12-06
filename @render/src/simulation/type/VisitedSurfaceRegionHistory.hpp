#pragma once

#include "gpu/type/SurfacePlanetSpatialPatch.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include "voxel/type/SurfaceAnchor.hpp"

#include <cstdint>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::simulation {

// Single kinematic shift recorded for a surface region at a specific committed timeline index.
// planetFallbackState = {depthAnomalyMeters, specificEnthalpyEquivalentKelvin, gpuMaterialIndex, bedrockMeters}.
struct RecordedSurfaceShift {
    std::uint64_t eventIndex = 0ULL;
    double deltaEastMeters = 0.0;
    double deltaNorthMeters = 0.0;
    glm::vec4 planetFallbackState{0.0f, 2583.3333f, 83.0f, 0.0f};
    double planetFallbackSpecificEnthalpyEquivalentKelvin = 2583.3333333333335; // Full FP64 fallback enthalpy (#86)
    double planetThermalColumnDepthMeters = 0.0;
    engine::voxel::SurfaceAnchor targetAnchor{};
    SurfaceAnchorInteriorColumn targetInteriorColumn{};
    bool updatesInteriorColumn = false;
    engine::gpu::SurfacePlanetSpatialPatch planetSpatialPatch{};
};

// Compact deterministic origin + shift journal retained for every visited region so even after
// hot 50 MB RAM LRU cache eviction, returning to any visited site reconstructs its exact state bit-identically.
struct VisitedSurfaceRegionHistory {
    engine::voxel::SurfaceAnchor currentAnchor{};
    engine::voxel::SurfaceAnchor creationAnchor{};
    std::uint64_t creationEventIndex = 0ULL;
    double creationElapsedTimeSeconds = 0.0;
    double creationAnchorSpecificEnthalpyEquivalentKelvin = 2583.3333333333335;
    double creationThermalColumnDepthMeters = 0.0;
    derivean::simulation::material::MaterialIdentifier creationPrimaryMaterial =
        derivean::simulation::material::MaterialIdentifier::SilicateMagma;
    SurfaceAnchorInteriorColumn creationInteriorColumn{};
    engine::gpu::SurfacePlanetSpatialPatch creationSpatialPatch{};
    std::vector<RecordedSurfaceShift> appliedShifts;
};

} // namespace derivean::render::simulation
