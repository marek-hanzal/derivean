#pragma once

#include "branchless-math/fn/BranchlessSelection.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/BedrockLithologyOpticsRecipe.hpp"
#include "terrain-archetypes/schema/BedrockMineralogyShares.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

// Standard tropospheric lapse rate used consistently across all regional archetype surface evaluations (K/m).
inline constexpr double standardAtmosphericLapseRateKelvinPerMeter = 0.0065;

// Layer 1 (Bedrock / Lithology): extracts normalized felsic, mafic, and carbonate shares from authoritative crust
// state.
[[nodiscard]] inline BedrockMineralogyShares extractNormalizedBedrockMineralogy(
    const WorldArchetypeContext& worldContext, double fallbackFelsic = 0.55, double fallbackMafic = 0.30,
    double fallbackCarbonate = 0.15,
    std::uint8_t tieBreakDominantClass = surfaceExplorer::surfaceMatterClassIgneousGranite) noexcept {
    using namespace surfaceExplorer;

    const double rawFelsic = sanitizeClampedUnitDouble(worldContext.felsicFraction);
    const double rawMafic = sanitizeClampedUnitDouble(worldContext.basaltFraction);
    const double rawCarbonate = sanitizeClampedUnitDouble(worldContext.carbonateFraction);
    const double rawTotal = rawFelsic + rawMafic + rawCarbonate;

    double normalizedFelsic = fallbackFelsic;
    double normalizedMafic = fallbackMafic;
    double normalizedCarbonate = fallbackCarbonate;
    if (rawTotal > 1.0e-6) {
        const double inverseTotal = 1.0 / rawTotal;
        normalizedFelsic = rawFelsic * inverseTotal;
        normalizedMafic = rawMafic * inverseTotal;
        normalizedCarbonate = rawCarbonate * inverseTotal;
    } else {
        const double fallbackTotal = fallbackFelsic + fallbackMafic + fallbackCarbonate;
        if (fallbackTotal > 1.0e-6) {
            const double inverseFallback = 1.0 / fallbackTotal;
            normalizedFelsic = fallbackFelsic * inverseFallback;
            normalizedMafic = fallbackMafic * inverseFallback;
            normalizedCarbonate = fallbackCarbonate * inverseFallback;
        }
    }

    const bool carbonateDominant = (normalizedCarbonate >= normalizedFelsic) & (normalizedCarbonate >= normalizedMafic);
    const bool felsicDominant = (normalizedFelsic >= normalizedMafic) & (normalizedFelsic >= normalizedCarbonate);
    const bool maficDominant = (normalizedMafic >= normalizedFelsic) & (normalizedMafic >= normalizedCarbonate);
    const std::uint8_t maficTieBreakClass = branchlessMath::selectBranchlessUint8(
        carbonateDominant, surfaceMatterClassCarbonateLimestone,
        branchlessMath::selectBranchlessUint8(felsicDominant, surfaceMatterClassIgneousGranite, tieBreakDominantClass));
    const std::uint8_t defaultTieBreakClass = branchlessMath::selectBranchlessUint8(
        carbonateDominant, surfaceMatterClassCarbonateLimestone,
        branchlessMath::selectBranchlessUint8(maficDominant, surfaceMatterClassMaficCrystalline,
                                              surfaceMatterClassIgneousGranite));
    const std::uint8_t dominantClass = branchlessMath::selectBranchlessUint8(
        tieBreakDominantClass == surfaceMatterClassMaficCrystalline, maficTieBreakClass, defaultTieBreakClass);

    return BedrockMineralogyShares{
        .normalizedFelsic = normalizedFelsic,
        .normalizedMafic = normalizedMafic,
        .normalizedCarbonate = normalizedCarbonate,
        .dominantVolumetricBedrockClass = dominantClass,
    };
}

// Layer 1 (Bedrock / Thermal Environment): evaluates surface temperature at query elevation via linear lapse rate.
[[nodiscard]] inline double evaluateLapseRateTemperatureKelvin(
    const WorldArchetypeContext& worldContext, double queryElevationMeters,
    double fallbackTemperatureKelvin = defaultSurfaceTemperatureKelvin) noexcept {
    const double baseTemperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, fallbackTemperatureKelvin);
    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    return baseTemperatureKelvin -
           standardAtmosphericLapseRateKelvinPerMeter * (queryElevationMeters - baseElevationMeters);
}

// Layer 1 (Bedrock / Lithology): mixes per-mineralogy linear albedos by normalized crust shares.
[[nodiscard]] inline glm::vec3 blendBedrockMineralogyAlbedoLinear(const BedrockMineralogyShares& shares,
                                                                  const glm::vec3& felsicAlbedoLinear,
                                                                  const glm::vec3& maficAlbedoLinear,
                                                                  const glm::vec3& carbonateAlbedoLinear,
                                                                  float brightnessScale = 1.0f) noexcept {
    return sanitizeLinearAlbedoRgb((felsicAlbedoLinear * static_cast<float>(shares.normalizedFelsic) +
                                    maficAlbedoLinear * static_cast<float>(shares.normalizedMafic) +
                                    carbonateAlbedoLinear * static_cast<float>(shares.normalizedCarbonate)) *
                                   brightnessScale);
}

// Layer 1 (Bedrock / Lithology): computes uniform mineralogy-weighted linear albedo with bedding and slope contrast.
[[nodiscard]] inline glm::vec3 evaluateBedrockMineralogyAlbedoLinear(const BedrockMineralogyShares& shares,
                                                                     const BedrockLithologyOpticsRecipe& recipe,
                                                                     double bandPhase, double upwardNormalCosine,
                                                                     double extraBrightnessScale = 1.0) noexcept {
    const float clampedBandPhase = static_cast<float>(std::clamp(bandPhase, 0.0, 1.0));
    const float clampedUpwardCosine = static_cast<float>(std::clamp(upwardNormalCosine, 0.0, 1.0));
    const float bandScale = recipe.bandContrastBase + recipe.bandContrastAmplitude * clampedBandPhase;
    const float slopeScale = recipe.slopeDarkeningFloor + recipe.slopeDarkeningRange * clampedUpwardCosine;
    return blendBedrockMineralogyAlbedoLinear(shares, recipe.felsicAlbedoLinear, recipe.maficAlbedoLinear,
                                              recipe.carbonateAlbedoLinear,
                                              bandScale * slopeScale * static_cast<float>(extraBrightnessScale));
}

} // namespace derivean::engine::terrainArchetypes::detail
