#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBedrockLithology.hpp"
#include "terrain-archetypes/fn/InternalSurficialHydrologyAndSoilOperators.hpp"
#include "terrain-archetypes/fn/InternalSurficialSubstrateOperators.hpp"
#include "terrain-archetypes/schema/ArchetypeSurfaceMatterSample.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

struct MultiScaleSurfaceNoiseSample {
    double coarse = 0.5;
    double medium = 0.5;
    double fine = 0.5;
};

// Shared 3-octave [0, 1] isotropic world-space surface texture sample used across all regional matter projections.
[[nodiscard]] inline MultiScaleSurfaceNoiseSample sampleThreeScaleSurfaceNoise(
    const core::Vector3Double& queryWorldPositionMeters, std::uint64_t seed, double coarseWavelengthMeters,
    double mediumWavelengthMeters, double fineWavelengthMeters, std::uint64_t coarseSalt, std::uint64_t mediumSalt,
    std::uint64_t fineSalt) noexcept {
    return MultiScaleSurfaceNoiseSample{
        .coarse = 0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, coarseWavelengthMeters,
                                                               seed ^ coarseSalt),
        .medium = 0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, mediumWavelengthMeters,
                                                               seed ^ mediumSalt),
        .fine = 0.5 +
                0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, fineWavelengthMeters, seed ^ fineSalt),
    };
}

// Shared anisotropic vertical streak noise (stretched along planetary Y) for runoff patina, varnish, and joints.
[[nodiscard]] inline double sampleVerticalStreakNoise(const core::Vector3Double& queryWorldPositionMeters,
                                                      double verticalCompressionFactor, double wavelengthMeters,
                                                      std::uint64_t seed) noexcept {
    return 0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(
                           core::Vector3Double{queryWorldPositionMeters.coordinateX,
                                               queryWorldPositionMeters.coordinateY * verticalCompressionFactor,
                                               queryWorldPositionMeters.coordinateZ},
                           wavelengthMeters, seed);
}

// Evaluates a uniform Layer 4 gravitational debris cover in a single compact call.
inline void overlayGravitationalDebris(ArchetypeSurfaceMatterSample& surfaceInOut, double coverWeight,
                                       const glm::vec3& debrisAlbedoLinear, float debrisRoughness,
                                       std::uint8_t secondaryMatterClass, double albedoBlendScale = 1.0,
                                       double classOverrideThreshold = 0.45, bool allowClassOverride = true,
                                       bool useExplicitSecondaryBlend = false, float explicitSecondaryBlend = 0.35f,
                                       bool suppressSnowIceCover = false) noexcept {
    applyGravitationalDebrisMantle(surfaceInOut, DebrisMantleCoverSpecification{
                                                     .coverWeight = coverWeight,
                                                     .albedoBlendScale = albedoBlendScale,
                                                     .debrisAlbedoLinear = debrisAlbedoLinear,
                                                     .debrisRoughness = debrisRoughness,
                                                     .allowClassOverride = allowClassOverride,
                                                     .classOverrideThreshold = classOverrideThreshold,
                                                     .secondaryMatterClass = secondaryMatterClass,
                                                     .useExplicitSecondaryBlend = useExplicitSecondaryBlend,
                                                     .explicitSecondaryBlend = explicitSecondaryBlend,
                                                     .suppressSnowIceCover = suppressSnowIceCover,
                                                 });
}

// Evaluates a uniform Layer 4 biosphere groundcover mantle in a single compact call.
inline void overlayBiosphereGroundcover(ArchetypeSurfaceMatterSample& surfaceInOut, double coverWeight,
                                        double vegetationSupplyFraction, const glm::vec3& vegetatedAlbedoLinear,
                                        float vegetatedRoughness, std::uint8_t vegetatedSecondaryMatterClass,
                                        double albedoBlendScale = 1.0, double classOverrideThreshold = 0.45,
                                        bool allowClassOverride = true, bool useExplicitSecondaryBlend = false,
                                        float explicitSecondaryBlend = 0.30f) noexcept {
    applyBiosphereGroundcoverMantle(surfaceInOut, BiosphereMantleCoverSpecification{
                                                      .coverWeight = coverWeight,
                                                      .albedoBlendScale = albedoBlendScale,
                                                      .vegetationSupplyFraction = vegetationSupplyFraction,
                                                      .vegetatedAlbedoLinear = vegetatedAlbedoLinear,
                                                      .vegetatedRoughness = vegetatedRoughness,
                                                      .allowClassOverride = allowClassOverride,
                                                      .classOverrideThreshold = classOverrideThreshold,
                                                      .vegetatedSecondaryMatterClass = vegetatedSecondaryMatterClass,
                                                      .useExplicitSecondaryBlend = useExplicitSecondaryBlend,
                                                      .explicitSecondaryBlend = explicitSecondaryBlend,
                                                  });
}

// Evaluates a uniform Layer 4 wet channel, damp cobble bar, mirror pool, or aerated waterfall foam overlay.
inline void overlaySurficialWetZone(ArchetypeSurfaceMatterSample& surfaceInOut, double coverWeight,
                                    const glm::vec3& surfaceAlbedoLinear, float targetRoughness,
                                    float targetWetnessFraction, bool useMaximumWetness = false,
                                    bool overrideMatterClasses = false,
                                    std::uint8_t primaryMatterClass = surfaceExplorer::surfaceMatterClassTalusScree,
                                    std::uint8_t secondaryMatterClass = surfaceExplorer::surfaceMatterClassSoilClayLoam,
                                    float secondaryMatterBlend = 0.20f) noexcept {
    applySurficialWetZoneOverlay(surfaceInOut, SurficialWetZoneSpecification{
                                                   .coverWeight = coverWeight,
                                                   .surfaceAlbedoLinear = surfaceAlbedoLinear,
                                                   .targetRoughness = targetRoughness,
                                                   .targetWetnessFraction = targetWetnessFraction,
                                                   .useMaximumWetness = useMaximumWetness,
                                                   .overrideMatterClasses = overrideMatterClasses,
                                                   .primaryMatterClass = primaryMatterClass,
                                                   .secondaryMatterClass = secondaryMatterClass,
                                                   .secondaryMatterBlend = secondaryMatterBlend,
                                               });
}

} // namespace derivean::engine::terrainArchetypes::detail
