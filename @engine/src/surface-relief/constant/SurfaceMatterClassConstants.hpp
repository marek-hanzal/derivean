#pragma once

#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Authoritative per-surface 5-bit matter class identifiers (0..27, <= 31) synced 1:1 with
// SurfaceMatterOpticalTable.hpp and SurfaceMatterClassTable.slang.
inline constexpr std::uint8_t surfaceMatterClassIgneousGranite = 0U;
inline constexpr std::uint8_t surfaceMatterClassSandstoneSedimentary = 1U;
inline constexpr std::uint8_t surfaceMatterClassMaficCrystalline = 2U;
inline constexpr std::uint8_t surfaceMatterClassCarbonateLimestone = 3U;
inline constexpr std::uint8_t surfaceMatterClassShaleFine = 4U;
inline constexpr std::uint8_t surfaceMatterClassEvaporiteSalt = 5U;
inline constexpr std::uint8_t surfaceMatterClassTalusScree = 6U;
inline constexpr std::uint8_t surfaceMatterClassSoilClayLoam = 7U;
inline constexpr std::uint8_t surfaceMatterClassSandAeolian = 8U;
inline constexpr std::uint8_t surfaceMatterClassOrganicTurfMoss = 9U;
inline constexpr std::uint8_t surfaceMatterClassSnowFirn = 10U;
inline constexpr std::uint8_t surfaceMatterClassGlacialBlueIce = 11U;
inline constexpr std::uint8_t surfaceMatterClassMoltenSilicateCrust = 12U;
inline constexpr std::uint8_t surfaceMatterClassMetamorphicGneiss = 13U;
inline constexpr std::uint8_t surfaceMatterClassMetamorphicMarble = 14U;
inline constexpr std::uint8_t surfaceMatterClassMetamorphicQuartzite = 15U;
inline constexpr std::uint8_t surfaceMatterClassDarkSlate = 16U;
inline constexpr std::uint8_t surfaceMatterClassPeatHumus = 17U;
inline constexpr std::uint8_t surfaceMatterClassCarbonaceousCoalSeam = 18U;
inline constexpr std::uint8_t surfaceMatterClassFerruginousLaterite = 19U;
inline constexpr std::uint8_t surfaceMatterClassIronOxideHematite = 20U;
inline constexpr std::uint8_t surfaceMatterClassCrystallineQuartzVein = 21U;
inline constexpr std::uint8_t surfaceMatterClassCopperSulfideOre = 22U;
inline constexpr std::uint8_t surfaceMatterClassNativeMetalQuartzVein = 23U;
inline constexpr std::uint8_t surfaceMatterClassRiverCobbleGravel = 24U;
inline constexpr std::uint8_t surfaceMatterClassChalkTravertine = 25U;
inline constexpr std::uint8_t surfaceMatterClassVolcanicTuffScoria = 26U;
inline constexpr std::uint8_t surfaceMatterClassDesiccatedClayCrust = 27U;

inline constexpr std::uint32_t surfaceMatterClassCount = 28U;
inline constexpr std::uint32_t surfaceMatterClassBitMask = 0x1FU;
static_assert(surfaceMatterClassCount <= 32U);

inline constexpr float surfaceConsolidatedSeaIceThreshold = 0.50f;
inline constexpr std::uint64_t surfaceDefaultPlanetSeed = 0x564F4C5445525241ULL;
inline constexpr double surfaceAbyssalSeabedBlendStartDepthMeters = 40.0;
inline constexpr double surfaceOpaqueSeabedMaximumDepthMeters = 64.0;
inline constexpr double surfaceAbyssalExclusionDepthMeters = 72.0;
inline constexpr glm::vec3 surfaceDeepOceanAbyssalScatterRgb{0.0022f, 0.0105f, 0.0260f};

[[nodiscard]] inline double clampSurfaceSubmergedBedElevationMeters(double trueBedElevationMeters,
                                                                    double stillWaterReferenceElevationMeters,
                                                                    double liquidWaterElevationMeters) noexcept {
    return clampQuantizedSubmergedBedElevationMeters(trueBedElevationMeters, stillWaterReferenceElevationMeters,
                                                     liquidWaterElevationMeters);
}

[[nodiscard]] inline double clampSurfaceSubmergedBedElevationMeters(
    double trueBedElevationMeters, double stillWaterReferenceElevationMeters) noexcept {
    return clampSurfaceSubmergedBedElevationMeters(trueBedElevationMeters, stillWaterReferenceElevationMeters,
                                                   stillWaterReferenceElevationMeters);
}

} // namespace derivean::engine::surfaceExplorer
