#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::application::catalog {

struct CatalogMatterOpticalDefaults {
    glm::vec3 primaryLinearAlbedoRgb{0.24f, 0.255f, 0.275f};
    float primaryRoughness = 0.78f;
};

// Matches SurfaceMatterClassTable.slang (Kokaly et al. 2017 USGS Spectral Library v7).
inline constexpr std::array<CatalogMatterOpticalDefaults, 13U> catalogMatterOpticalDefaults{{
    {{0.240f, 0.255f, 0.275f}, 0.70f}, // 0: IgneousGranite
    {{0.420f, 0.230f, 0.140f}, 0.86f}, // 1: SandstoneSedimentary
    {{0.058f, 0.056f, 0.055f}, 0.78f}, // 2: MaficCrystalline
    {{0.620f, 0.600f, 0.540f}, 0.78f}, // 3: CarbonateLimestone
    {{0.310f, 0.220f, 0.190f}, 0.84f}, // 4: ShaleFine
    {{0.760f, 0.740f, 0.700f}, 0.50f}, // 5: EvaporiteSalt
    {{0.240f, 0.220f, 0.200f}, 0.88f}, // 6: TalusScree
    {{0.095f, 0.074f, 0.052f}, 0.89f}, // 7: SoilClayLoam
    {{0.540f, 0.440f, 0.300f}, 0.88f}, // 8: SandAeolian
    {{0.068f, 0.128f, 0.044f}, 0.92f}, // 9: OrganicTurfMoss
    {{0.820f, 0.850f, 0.900f}, 0.52f}, // 10: SnowFirn
    {{0.620f, 0.740f, 0.840f}, 0.42f}, // 11: GlacialBlueIce
    {{0.068f, 0.064f, 0.060f}, 0.42f}, // 12: MoltenSilicateCrust
}};

[[nodiscard]] inline CatalogMatterOpticalDefaults lookupCatalogMatterOpticalDefaults(
    std::uint32_t matterClass) noexcept {
    return catalogMatterOpticalDefaults[std::min<std::uint32_t>(matterClass, 12U)];
}

} // namespace derivean::application::catalog
