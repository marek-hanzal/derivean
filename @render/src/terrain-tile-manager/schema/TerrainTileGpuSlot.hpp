#pragma once

#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "terrain-tile-manager/schema/TerrainTileBoundsKey.hpp"
#include "terrain-tile-manager/schema/TerrainTileContentRevision.hpp"
#include "terrain-tile-manager/schema/TerrainTileRepresentationKind.hpp"
#include "terrain-tile-manager/schema/VolumetricSolidSubDraw.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::terrainTileManager {

// Single GPU residency descriptor keyed strictly by spatial TerrainTileBoundsKey (never by liveOverlayRevision).
// atomicallyResident is true ONLY when every non-empty sub-payload (solid AND companion fluid) resides in GPU arenas.
struct TerrainTileGpuSlot {
    struct CdlodSolidSlot {
        std::uint32_t firstVertex = 0U;
        std::uint32_t vertexCount = 0U;
        bool resident = false;
    };

    struct VolumetricSolidSlot {
        std::uint32_t firstVertex = 0U;
        std::uint32_t vertexCount = 0U;
        std::uint32_t firstIndex = 0U;
        std::uint32_t paddedIndexCount = 0U;
        std::vector<VolumetricSolidSubDraw> subDraws;
        bool resident = false;
    };

    struct FluidSlot {
        archetypeFluid::ArchetypeFluidPassKind passKind = archetypeFluid::ArchetypeFluidPassKind::Empty;
        std::uint32_t firstVertex = 0U;
        std::uint32_t vertexCount = 0U;
        bool resident = false;
    };

    TerrainTileBoundsKey boundsKey{};
    TerrainTileContentRevision contentRevision{};
    TerrainTileRepresentationKind representationKind = TerrainTileRepresentationKind::CdlodHeightfield;
    CdlodSolidSlot cdlodSolidSlot{};
    VolumetricSolidSlot volumetricSolidSlot{};
    FluidSlot fluidSlot{};
    glm::vec3 minimumCurvedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 maximumCurvedMeters{0.0f, 0.0f, 0.0f};
    bool hasCurvedBounds = false;
    bool atomicallyResident = false;
    std::uint64_t lastUsedFrame = 0U;
};

} // namespace derivean::render::terrainTileManager
