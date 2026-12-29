#pragma once

#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"
#include "terrain-tile-manager/schema/TerrainTileKey.hpp"
#include "terrain-tile-manager/schema/VolumetricSolidSubDraw.hpp"
#include "three-band-terrain/schema/BreaklineMeshletGpuVertex.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::terrainTileManager {

// Single atomic CPU-compiled tile payload owning both solid terrain geometry (VolumetricDualContouring or
// SurfaceMeshlet) and companion FluidChannel geometry for one (westMeters, northMeters, edgeMeters) footprint.
struct CompiledTerrainTile {
    TerrainTileKey key{};

    std::vector<world::VolumetricTerrainGpuVertex> volumetricSolidVertices;
    std::vector<std::uint16_t> volumetricSolidPaddedIndices;
    std::vector<VolumetricSolidSubDraw> volumetricSolidSubDraws;

    std::vector<world::BreaklineMeshletGpuVertex> meshletSolidVertices;
    std::vector<std::uint16_t> meshletSolidPaddedIndices;
    std::uint32_t meshletSolidTriangleIndexCount = 0U;
    engine::breaklineMeshlets::CompiledStratigraphicShellBlock stratigraphicShellBlock{};
    bool hasActiveShellBlock = false;

    archetypeFluid::CompiledArchetypeFluidTile fluidTile{};

    glm::vec3 minimumCurvedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 maximumCurvedMeters{0.0f, 0.0f, 0.0f};
    bool hasSolidGeometry = false;
    bool hasFluidGeometry = false;
    bool hasCurvedBounds = false;
    bool valid = false;
};

} // namespace derivean::render::terrainTileManager
