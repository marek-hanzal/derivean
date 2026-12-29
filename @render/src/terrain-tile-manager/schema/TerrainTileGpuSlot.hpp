#pragma once

#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/schema/TerrainTileKey.hpp"
#include "terrain-tile-manager/schema/VolumetricSolidSubDraw.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::terrainTileManager {

// Single GPU residency descriptor per TerrainTileKey; atomicallyResident is true ONLY when every non-empty
// sub-payload (solid AND fluid) resides at valid offsets inside the unified GPU arenas.
struct TerrainTileGpuSlot {
    struct VolumetricSolidSlot {
        std::uint32_t firstVertex = 0U;
        std::uint32_t vertexCount = 0U;
        std::uint32_t firstIndex = 0U;
        std::uint32_t paddedIndexCount = 0U;
        std::vector<VolumetricSolidSubDraw> subDraws;
        bool resident = false;
    };

    struct MeshletSolidSlot {
        std::uint32_t firstVertex = 0U;
        std::uint32_t vertexCount = 0U;
        std::uint32_t firstIndex = 0U;
        std::uint32_t triangleIndexCount = 0U;
        std::uint32_t paddedIndexCount = 0U;
        std::uint32_t shellBlockIndex = meshletInvalidShellBlockIndex;
        bool hasActiveShellBlock = false;
        bool resident = false;
    };

    struct FluidSlot {
        archetypeFluid::ArchetypeFluidPassKind passKind = archetypeFluid::ArchetypeFluidPassKind::Empty;
        std::uint32_t firstVertex = 0U;
        std::uint32_t vertexCount = 0U;
        bool resident = false;
    };

    TerrainTileKey key{};
    VolumetricSolidSlot volumetricSolidSlot{};
    MeshletSolidSlot meshletSolidSlot{};
    FluidSlot fluidSlot{};
    glm::vec3 minimumCurvedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 maximumCurvedMeters{0.0f, 0.0f, 0.0f};
    bool hasCurvedBounds = false;
    bool atomicallyResident = false;
    std::uint64_t lastUsedFrame = 0U;
};

} // namespace derivean::render::terrainTileManager
