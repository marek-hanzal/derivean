#pragma once

#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "archetype-instances/schema/CompiledTileArchetypeInstances.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"
#include "terrain-tile-manager/schema/CdlodTerrainGpuVertex.hpp"
#include "terrain-tile-manager/schema/TerrainTileBoundsKey.hpp"
#include "terrain-tile-manager/schema/TerrainTileContentRevision.hpp"
#include "terrain-tile-manager/schema/TerrainTileRepresentationKind.hpp"
#include "terrain-tile-manager/schema/VolumetricSolidSubDraw.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::terrainTileManager {

// Single atomic CPU-compiled terrain tile payload owning solid terrain (65x65 CDLOD heightfield OR near-field 3D Dual
// Contouring sub-bricks) plus companion FluidChannel geometry for one spatial footprint.
struct CompiledTerrainTile {
    TerrainTileBoundsKey boundsKey{};
    TerrainTileContentRevision contentRevision{};
    TerrainTileRepresentationKind representationKind = TerrainTileRepresentationKind::CdlodHeightfield;

    std::vector<CdlodTerrainGpuVertex> cdlodSolidVertices;

    std::vector<world::VolumetricTerrainGpuVertex> volumetricSolidVertices;
    std::vector<std::uint16_t> volumetricSolidPaddedIndices;
    std::vector<VolumetricSolidSubDraw> volumetricSolidSubDraws;

    archetypeFluid::CompiledArchetypeFluidTile fluidTile{};
    archetypeInstances::CompiledTileArchetypeInstances archetypeInstances{};

    glm::vec3 minimumCurvedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 maximumCurvedMeters{0.0f, 0.0f, 0.0f};
    bool hasSolidGeometry = false;
    bool hasFluidGeometry = false;
    bool hasArchetypeInstances = false;
    bool hasCurvedBounds = false;
    bool cpuGeometryReleasedAfterUpload = false;
    bool valid = false;

    void releaseUploadedCpuGeometry() noexcept {
        std::vector<CdlodTerrainGpuVertex>{}.swap(cdlodSolidVertices);
        std::vector<world::VolumetricTerrainGpuVertex>{}.swap(volumetricSolidVertices);
        std::vector<std::uint16_t>{}.swap(volumetricSolidPaddedIndices);
        std::vector<archetypeFluid::ArchetypeFluidGpuVertex>{}.swap(fluidTile.vertices);
        cpuGeometryReleasedAfterUpload = true;
    }
};

} // namespace derivean::render::terrainTileManager
