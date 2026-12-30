#pragma once

#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Authoritative per-surface 4-bit matter class identifiers (0..12) indexing SurfaceMicrostructureTable.slang.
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
