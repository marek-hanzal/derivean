#pragma once

#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Canonical 28-row physical/optical material property row synced 1:1 with SurfaceMatterClassTable.slang.
// References: Kokaly et al. (2017) USGS Spectral Library v7; Wiscombe & Warren (1980); Warren (1982);
// Burley (2012); Karis (2013); Johnson & Christy (1972) (docs/credits.md).
struct SurfaceMatterOpticalPropertyRow {
    glm::vec3 primaryLinearAlbedoRgb{0.240f, 0.255f, 0.275f};
    glm::vec3 secondaryLinearAlbedoRgb{0.130f, 0.140f, 0.155f};
    float primaryRoughness = 0.70f;
    float secondaryRoughness = 0.78f;
    float metallic = 0.0f;
    float organicCoverAffinity = 0.0f;
    float granularClastAffinity = 0.0f;
    float cryosphereCoverFlag = 0.0f;
    std::uint32_t fallbackMicrostructureLane = 0U;
};

inline constexpr std::array<SurfaceMatterOpticalPropertyRow, surfaceMatterClassCount> surfaceMatterOpticalPropertyTable{
    {
        // 0: IgneousGranite
        {{0.240f, 0.255f, 0.275f}, {0.130f, 0.140f, 0.155f}, 0.84f, 0.88f, 0.00f, 0.00f, 0.00f, 0.0f, 0U},
        // 1: SandstoneSedimentary
        {{0.420f, 0.230f, 0.140f}, {0.540f, 0.450f, 0.310f}, 0.88f, 0.87f, 0.00f, 0.00f, 0.00f, 0.0f, 1U},
        // 2: MaficCrystalline
        {{0.058f, 0.056f, 0.055f}, {0.135f, 0.105f, 0.088f}, 0.85f, 0.89f, 0.00f, 0.00f, 0.00f, 0.0f, 2U},
        // 3: CarbonateLimestone
        {{0.620f, 0.600f, 0.540f}, {0.440f, 0.450f, 0.460f}, 0.85f, 0.88f, 0.00f, 0.00f, 0.00f, 0.0f, 3U},
        // 4: ShaleFine
        {{0.310f, 0.220f, 0.190f}, {0.140f, 0.145f, 0.150f}, 0.88f, 0.88f, 0.00f, 0.00f, 0.00f, 0.0f, 1U},
        // 5: EvaporiteSalt
        {{0.760f, 0.740f, 0.700f}, {0.680f, 0.655f, 0.615f}, 0.66f, 0.72f, 0.00f, 0.00f, 0.00f, 0.0f, 4U},
        // 6: TalusScree
        {{0.240f, 0.220f, 0.200f}, {0.240f, 0.220f, 0.200f}, 0.89f, 0.89f, 0.00f, 0.00f, 0.65f, 0.0f, 5U},
        // 7: SoilClayLoam
        {{0.095f, 0.074f, 0.052f}, {0.070f, 0.056f, 0.032f}, 0.92f, 0.93f, 0.00f, 0.16f, 0.00f, 0.0f, 6U},
        // 8: SandAeolian
        {{0.540f, 0.440f, 0.300f}, {0.540f, 0.440f, 0.300f}, 0.89f, 0.89f, 0.00f, 0.00f, 0.65f, 0.0f, 7U},
        // 9: OrganicTurfMoss
        {{0.068f, 0.128f, 0.044f}, {0.048f, 0.104f, 0.030f}, 0.94f, 0.92f, 0.00f, 0.42f, 0.00f, 0.0f, 8U},
        // 10: SnowFirn
        {{0.820f, 0.850f, 0.900f}, {0.840f, 0.880f, 0.940f}, 0.62f, 0.62f, 0.00f, 0.00f, 0.00f, 1.0f, 9U},
        // 11: GlacialBlueIce
        {{0.620f, 0.740f, 0.840f}, {0.260f, 0.520f, 0.700f}, 0.42f, 0.26f, 0.00f, 0.00f, 0.00f, 1.0f, 10U},
        // 12: MoltenSilicateCrust
        {{0.068f, 0.064f, 0.060f}, {0.760f, 0.820f, 0.880f}, 0.56f, 0.30f, 0.00f, 0.00f, 0.00f, 0.0f, 2U},
        // 13: MetamorphicGneiss
        {{0.195f, 0.200f, 0.215f}, {0.095f, 0.098f, 0.108f}, 0.82f, 0.86f, 0.00f, 0.00f, 0.00f, 0.0f, 0U},
        // 14: MetamorphicMarble
        {{0.710f, 0.700f, 0.670f}, {0.520f, 0.525f, 0.515f}, 0.54f, 0.62f, 0.00f, 0.00f, 0.00f, 0.0f, 3U},
        // 15: MetamorphicQuartzite
        {{0.560f, 0.540f, 0.505f}, {0.455f, 0.435f, 0.410f}, 0.72f, 0.78f, 0.00f, 0.00f, 0.00f, 0.0f, 0U},
        // 16: DarkSlate
        {{0.115f, 0.125f, 0.142f}, {0.072f, 0.078f, 0.090f}, 0.78f, 0.82f, 0.00f, 0.00f, 0.00f, 0.0f, 1U},
        // 17: PeatHumus
        {{0.048f, 0.036f, 0.025f}, {0.034f, 0.026f, 0.018f}, 0.93f, 0.90f, 0.00f, 0.35f, 0.00f, 0.0f, 8U},
        // 18: CarbonaceousCoalSeam
        {{0.028f, 0.027f, 0.030f}, {0.045f, 0.044f, 0.048f}, 0.52f, 0.60f, 0.04f, 0.00f, 0.00f, 0.0f, 2U},
        // 19: FerruginousLaterite
        {{0.365f, 0.155f, 0.072f}, {0.255f, 0.105f, 0.052f}, 0.89f, 0.91f, 0.00f, 0.00f, 0.18f, 0.0f, 6U},
        // 20: IronOxideHematite
        {{0.245f, 0.155f, 0.145f}, {0.165f, 0.105f, 0.100f}, 0.46f, 0.54f, 0.45f, 0.00f, 0.00f, 0.0f, 2U},
        // 21: CrystallineQuartzVein
        {{0.780f, 0.775f, 0.760f}, {0.640f, 0.650f, 0.665f}, 0.38f, 0.48f, 0.00f, 0.00f, 0.00f, 0.0f, 0U},
        // 22: CopperSulfideOre
        {{0.520f, 0.380f, 0.195f}, {0.210f, 0.340f, 0.250f}, 0.40f, 0.54f, 0.58f, 0.00f, 0.00f, 0.0f, 2U},
        // 23: NativeMetalQuartzVein
        {{0.850f, 0.670f, 0.280f}, {0.740f, 0.720f, 0.680f}, 0.32f, 0.42f, 0.85f, 0.00f, 0.00f, 0.0f, 0U},
        // 24: RiverCobbleGravel
        {{0.285f, 0.268f, 0.238f}, {0.175f, 0.160f, 0.140f}, 0.82f, 0.86f, 0.00f, 0.00f, 0.72f, 0.0f, 5U},
        // 25: ChalkTravertine
        {{0.735f, 0.715f, 0.650f}, {0.640f, 0.610f, 0.535f}, 0.87f, 0.89f, 0.00f, 0.00f, 0.00f, 0.0f, 3U},
        // 26: VolcanicTuffScoria
        {{0.115f, 0.088f, 0.078f}, {0.215f, 0.200f, 0.190f}, 0.90f, 0.92f, 0.02f, 0.00f, 0.25f, 0.0f, 2U},
        // 27: DesiccatedClayCrust
        {{0.435f, 0.355f, 0.265f}, {0.340f, 0.270f, 0.205f}, 0.91f, 0.93f, 0.00f, 0.00f, 0.10f, 0.0f, 6U},
    }};

[[nodiscard]] inline const SurfaceMatterOpticalPropertyRow& lookupSurfaceMatterOpticalPropertyRow(
    std::uint32_t matterClass) noexcept {
    return surfaceMatterOpticalPropertyTable[std::min<std::uint32_t>(matterClass, surfaceMatterClassCount - 1U)];
}

} // namespace derivean::engine::surfaceExplorer
