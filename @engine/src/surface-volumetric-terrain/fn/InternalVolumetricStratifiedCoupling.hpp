#pragma once

#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolumeTile.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainMatterSample.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <memory>
#include <span>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

inline void expandEnvelopeForStratifiedTile(const stratifiedContinuum::StratifiedMatterVolumeTile* tile,
                                            double& minimumEnvelopeMetersInOut,
                                            double& maximumEnvelopeMetersInOut) noexcept {
    if (tile == nullptr || !tile->active) {
        return;
    }
    minimumEnvelopeMetersInOut = std::min(minimumEnvelopeMetersInOut, tile->minimumElevationMeters - 2.0);
    maximumEnvelopeMetersInOut = std::max(maximumEnvelopeMetersInOut, tile->maximumElevationMeters + 2.0);
}

inline void expandColumnExtentsForStratifiedTile(const stratifiedContinuum::StratifiedMatterVolumeTile* tile,
                                                 double solidBedElevationMeters, double& undercutExtentMetersInOut,
                                                 double& overhangExtentMetersInOut) noexcept {
    if (tile == nullptr || !tile->active) {
        return;
    }
    undercutExtentMetersInOut = std::max(undercutExtentMetersInOut,
                                         std::max(0.0, solidBedElevationMeters - tile->minimumElevationMeters) + 2.0);
    overhangExtentMetersInOut = std::max(overhangExtentMetersInOut,
                                         std::max(0.0, tile->maximumElevationMeters - solidBedElevationMeters) + 2.0);
}

[[nodiscard]] inline std::shared_ptr<const stratifiedContinuum::StratifiedMatterVolumeTile>
resolveBestStratifiedTileForDirection(
    std::span<const std::shared_ptr<const stratifiedContinuum::StratifiedMatterVolumeTile>> candidates,
    const glm::dvec3& directionUnit) noexcept {
    std::shared_ptr<const stratifiedContinuum::StratifiedMatterVolumeTile> bestTile{};
    double bestWeight = 0.0;
    for (const auto& candidate : candidates) {
        glm::dvec2 localMeters{0.0, 0.0};
        double blendWeight = 0.0;
        if (candidate &&
            stratifiedContinuum::projectDirectionToStratifiedTileMeters(*candidate, directionUnit, localMeters,
                                                                        blendWeight) &&
            blendWeight > bestWeight) {
            bestWeight = blendWeight;
            bestTile = candidate;
        }
    }
    return bestTile;
}

// Blends the macro volumetric scalar field smoothly with an active planet-anchored StratifiedMatterVolumeTile using
// the tile's C2 quintic outer-perimeter weight so multi-span arches, pillars, alcoves, and smooth compiled slopes
// integrate seamlessly with zero outer boundary seam step.
[[nodiscard]] inline double blendSignedDistanceWithStratifiedTile(
    const stratifiedContinuum::StratifiedMatterVolumeTile* tile, const glm::dvec3& surfaceDirectionUnit,
    double elevationMeters, double macroSignedDistanceMeters) noexcept {
    if (tile == nullptr || !tile->active) {
        return macroSignedDistanceMeters;
    }
    double perimeterBlendWeight = 0.0;
    const double tileSignedDistanceMeters = stratifiedContinuum::evaluateStratifiedTileSignedDistanceMeters(
        *tile, surfaceDirectionUnit, elevationMeters, &perimeterBlendWeight);
    if (perimeterBlendWeight <= 1.0e-6) {
        return macroSignedDistanceMeters;
    }
    if (perimeterBlendWeight >= 1.0 - 1.0e-6) {
        return tileSignedDistanceMeters;
    }
    return (1.0 - perimeterBlendWeight) * macroSignedDistanceMeters + perimeterBlendWeight * tileSignedDistanceMeters;
}

// Evaluates 100% data-driven solid/precipitate optical properties and Lekner & Dorf (1988) pore-fluid wet darkening
// uniformly with zero per-material or per-lithology branches.
inline void applyStratifiedTileMaterialAttribution(const stratifiedContinuum::StratifiedMatterVolumeTile* tile,
                                                   const glm::dvec3& surfaceDirectionUnit, double elevationMeters,
                                                   VolumetricTerrainMatterSample& sampleInOut) noexcept {
    using namespace stratifiedContinuum;
    if (tile == nullptr || !tile->active) {
        return;
    }
    const StratifiedContinuumVolumeSample volumeSample =
        sampleStratifiedTileMatterAtPoint(*tile, surfaceDirectionUnit, elevationMeters);
    if (!volumeSample.hasCoveringSpan || volumeSample.blendWeight <= 1.0e-5) {
        return;
    }

    const float blendWeight = static_cast<float>(std::clamp(volumeSample.blendWeight, 0.0, 1.0));
    const float cementFraction = static_cast<float>(std::clamp(volumeSample.cementationFraction, 0.0, 1.0));
    const float damageFraction = static_cast<float>(std::clamp(volumeSample.brittleDamageFraction, 0.0, 1.0));
    const float precipitateBlend =
        std::clamp(cementFraction * static_cast<float>(volumeSample.precipitateAlbedoBlendScale), 0.0f, 0.85f);

    const glm::vec3 matrixAlbedoRgb{
        static_cast<float>(volumeSample.dryDiffuseAlbedoRgb[0U]),
        static_cast<float>(volumeSample.dryDiffuseAlbedoRgb[1U]),
        static_cast<float>(volumeSample.dryDiffuseAlbedoRgb[2U]),
    };
    const glm::vec3 precipitateAlbedoRgb{
        static_cast<float>(volumeSample.precipitateAlbedoRgb[0U]),
        static_cast<float>(volumeSample.precipitateAlbedoRgb[1U]),
        static_cast<float>(volumeSample.precipitateAlbedoRgb[2U]),
    };
    const float damageDarkeningFactor = 1.0f - 0.14f * damageFraction * (1.0f - cementFraction);
    const glm::vec3 dryMineralAlbedoRgb =
        glm::mix(matrixAlbedoRgb, precipitateAlbedoRgb, precipitateBlend) * damageDarkeningFactor;

    const float leknerDorfFactor =
        static_cast<float>(std::clamp(volumeSample.wetDarkeningReflectanceFactor, 0.18, 1.0));
    const glm::vec3 wettedMineralAlbedoRgb =
        glm::clamp(dryMineralAlbedoRgb * leknerDorfFactor, glm::vec3{0.015f}, glm::vec3{0.92f});

    const float poreWetness = static_cast<float>(std::clamp(volumeSample.saturationFraction, 0.0, 1.0));
    const float dryRoughness =
        std::clamp(static_cast<float>(volumeSample.drySurfaceRoughness) +
                       cementFraction * static_cast<float>(volumeSample.precipitateRoughnessDelta) +
                       0.06f * damageFraction * (1.0f - cementFraction),
                   0.25f, 0.96f);
    const float wettedRoughness = std::clamp(dryRoughness * (1.0f - 0.42f * poreWetness), 0.18f, 0.96f);

    sampleInOut.mineralogyAlbedoRgb = glm::mix(sampleInOut.mineralogyAlbedoRgb, wettedMineralAlbedoRgb, blendWeight);
    sampleInOut.roughness = glm::mix(sampleInOut.roughness, wettedRoughness, blendWeight);
    sampleInOut.wetness = std::max(sampleInOut.wetness, poreWetness * blendWeight);
    sampleInOut.surfaceTemperatureKelvin =
        glm::mix(sampleInOut.surfaceTemperatureKelvin, static_cast<float>(volumeSample.temperatureKelvin), blendWeight);
    if (blendWeight >= 0.5f) {
        const bool isUnconsolidatedFragmented =
            volumeSample.cementationFraction <= 1.0e-9 && volumeSample.brittleDamageFraction >= 0.95;
        const std::uint8_t resolvedMatterClass =
            isUnconsolidatedFragmented ? volumetricMatterTalusScree : volumeSample.volumetricMatterClassTag;
        sampleInOut.primaryMatterClass = resolvedMatterClass;
        sampleInOut.secondaryMatterClass = resolvedMatterClass;
        sampleInOut.secondaryMatterBlend = 0.0f;
    }
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
