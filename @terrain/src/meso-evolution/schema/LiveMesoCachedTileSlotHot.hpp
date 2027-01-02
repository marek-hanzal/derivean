#pragma once

#include "meso-evolution/schema/PlanetaryMesoTileKey.hpp"

#include <cstdint>
#include <type_traits>

namespace derivean::terrain::meso_evolution {

// Compact 56-byte hot tile metadata for LiveMesoSurfaceTilePool per-frame quadrant matching, eviction planning,
// uniform binding refreshes, and async readback generation validation (zero cold recipe or 64 KiB envelope bytes).
struct LiveMesoCachedTileSlotHot {
    PlanetaryMesoTileKey tileKey{};
    std::uint64_t lastUsedFrame = 0U;
    std::uint64_t activeGeneration = 0U;
    bool valid = false;
    bool hasCompiledRecipe = false;
    bool hasSubaerialEvolution = false;
    bool hasCpuElevation = false;
    bool hasGpuReadback = false;
    bool bakedInCurrentUnsubmittedFrame = false;
    bool pendingDownload = false;
};

static_assert(sizeof(LiveMesoCachedTileSlotHot) == 56U);
static_assert(sizeof(LiveMesoCachedTileSlotHot) <= 64U);
static_assert(std::is_trivially_copyable_v<LiveMesoCachedTileSlotHot>);

} // namespace derivean::terrain::meso_evolution
