#pragma once

#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/schema/StratifiedTileOverlapSet.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainMatterSample.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <memory>
#include <span>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

using StratifiedTilePointerArray = std::array<const stratifiedContinuum::StratifiedMatterVolumeTile*,
                                              stratifiedContinuum::maximumOverlappingStratifiedTiles>;

inline void mergeStratifiedTilePointers(StratifiedTilePointerArray& destinationInOut,
                                        std::uint8_t& destinationCountInOut, const StratifiedTilePointerArray& source,
                                        std::uint8_t sourceCount) noexcept {
    for (std::uint8_t sourceIndex = 0U; sourceIndex < sourceCount; ++sourceIndex) {
        const auto* candidate = source[sourceIndex];
        if (candidate == nullptr || !candidate->active) {
            continue;
        }
        bool present = false;
        for (std::uint8_t index = 0U; index < destinationCountInOut; ++index) {
            if (destinationInOut[index] == candidate) {
                present = true;
                break;
            }
        }
        if (!present && destinationCountInOut < stratifiedContinuum::maximumOverlappingStratifiedTiles) {
            destinationInOut[destinationCountInOut++] = candidate;
        }
    }
}

inline void expandEnvelopeForStratifiedTiles(const stratifiedContinuum::StratifiedTileOverlapSet& tiles,
                                             double& minimumEnvelopeMetersInOut,
                                             double& maximumEnvelopeMetersInOut) noexcept {
    for (std::uint8_t index = 0U; index < tiles.tileCount; ++index) {
        const auto& tile = tiles.tiles[index];
        if (tile && tile->active) {
            minimumEnvelopeMetersInOut = std::min(minimumEnvelopeMetersInOut, tile->minimumElevationMeters - 2.0);
            maximumEnvelopeMetersInOut = std::max(maximumEnvelopeMetersInOut, tile->maximumElevationMeters + 2.0);
        }
    }
}

inline void expandColumnExtentsForStratifiedTiles(const StratifiedTilePointerArray& tiles, std::uint8_t tileCount,
                                                  double solidBedElevationMeters, double& undercutExtentMetersInOut,
                                                  double& overhangExtentMetersInOut) noexcept {
    for (std::uint8_t index = 0U; index < tileCount; ++index) {
        const auto* tile = tiles[index];
        if (tile == nullptr || !tile->active) {
            continue;
        }
        undercutExtentMetersInOut = std::max(
            undercutExtentMetersInOut, std::max(0.0, solidBedElevationMeters - tile->minimumElevationMeters) + 2.0);
        overhangExtentMetersInOut = std::max(
            overhangExtentMetersInOut, std::max(0.0, tile->maximumElevationMeters - solidBedElevationMeters) + 2.0);
    }
}

[[nodiscard]] inline stratifiedContinuum::StratifiedTileOverlapSet resolveCoveringStratifiedTilesForDirection(
    std::span<const std::shared_ptr<const stratifiedContinuum::StratifiedMatterVolumeTile>> candidates,
    const glm::dvec3& directionUnit) noexcept {
    stratifiedContinuum::StratifiedTileOverlapSet overlap{};
    std::array<double, stratifiedContinuum::maximumOverlappingStratifiedTiles> weights{};
    for (const auto& candidate : candidates) {
        glm::dvec2 localMeters{0.0, 0.0};
        double blendWeight = 0.0;
        if (!candidate || !candidate->active ||
            !stratifiedContinuum::projectDirectionToStratifiedTileMeters(*candidate, directionUnit, localMeters,
                                                                         blendWeight) ||
            blendWeight <= 1.0e-6) {
            continue;
        }
        std::size_t insertSlot = overlap.tileCount;
        if (insertSlot < stratifiedContinuum::maximumOverlappingStratifiedTiles) {
            ++overlap.tileCount;
        } else if (blendWeight <= weights[stratifiedContinuum::maximumOverlappingStratifiedTiles - 1U]) {
            continue;
        } else {
            insertSlot = stratifiedContinuum::maximumOverlappingStratifiedTiles - 1U;
        }
        for (; insertSlot > 0U && blendWeight > weights[insertSlot - 1U]; --insertSlot) {
            overlap.tiles[insertSlot] = overlap.tiles[insertSlot - 1U];
            weights[insertSlot] = weights[insertSlot - 1U];
        }
        overlap.tiles[insertSlot] = candidate;
        weights[insertSlot] = blendWeight;
    }
    return overlap;
}

// Partition-of-unity blend across all overlapping active StratifiedMatterVolumeTiles at surfaceDirectionUnit.
// Across shared tile aprons where sum(w_k) >= 1.0, macroBlend == 1.0 continuously with zero drop back to macro SDF.
[[nodiscard]] inline double blendSignedDistanceWithStratifiedTiles(
    const StratifiedTilePointerArray& tiles, std::uint8_t tileCount, const glm::dvec3& surfaceDirectionUnit,
    double elevationMeters, double macroSignedDistanceMeters, double* totalBlendWeightOut = nullptr) noexcept {
    if (tileCount == 0U) {
        if (totalBlendWeightOut != nullptr) {
            *totalBlendWeightOut = 0.0;
        }
        return macroSignedDistanceMeters;
    }
    double weightSum = 0.0;
    double weightedDistanceSum = 0.0;
    for (std::uint8_t index = 0U; index < tileCount; ++index) {
        const auto* tile = tiles[index];
        if (tile == nullptr || !tile->active) {
            continue;
        }
        double perimeterBlendWeight = 0.0;
        const double tileDistanceMeters = stratifiedContinuum::evaluateStratifiedTileSignedDistanceMeters(
            *tile, surfaceDirectionUnit, elevationMeters, &perimeterBlendWeight);
        if (perimeterBlendWeight > 1.0e-6) {
            weightSum += perimeterBlendWeight;
            weightedDistanceSum += perimeterBlendWeight * tileDistanceMeters;
        }
    }
    const double macroBlend = std::clamp(weightSum, 0.0, 1.0);
    if (totalBlendWeightOut != nullptr) {
        *totalBlendWeightOut = macroBlend;
    }
    if (weightSum <= 1.0e-6) {
        return macroSignedDistanceMeters;
    }
    const double blendedTileDistanceMeters = weightedDistanceSum / weightSum;
    return macroBlend >= 1.0 - 1.0e-6
               ? blendedTileDistanceMeters
               : ((1.0 - macroBlend) * macroSignedDistanceMeters + macroBlend * blendedTileDistanceMeters);
}

// Evaluates 100% data-driven solid/precipitate optical properties and Lekner & Dorf (1988) pore-fluid wet darkening
// uniformly with partition-of-unity blending across overlapping active tiles and zero per-lithology branches.
inline void applyStratifiedTileMaterialAttribution(const StratifiedTilePointerArray& tiles, std::uint8_t tileCount,
                                                   const glm::dvec3& surfaceDirectionUnit, double elevationMeters,
                                                   VolumetricTerrainMatterSample& sampleInOut) noexcept {
    using namespace stratifiedContinuum;
    if (tileCount == 0U) {
        return;
    }
    double weightSum = 0.0;
    glm::vec3 weightedAlbedo{0.0f};
    double weightedRoughness = 0.0;
    double weightedWetness = 0.0;
    double weightedTemperature = 0.0;
    double dominantWeight = 0.0;
    std::uint8_t dominantMatterClass = sampleInOut.primaryMatterClass;

    for (std::uint8_t index = 0U; index < tileCount; ++index) {
        const auto* tile = tiles[index];
        if (tile == nullptr || !tile->active) {
            continue;
        }
        const StratifiedContinuumVolumeSample volumeSample =
            sampleStratifiedTileMatterAtPoint(*tile, surfaceDirectionUnit, elevationMeters);
        if (!volumeSample.hasCoveringSpan || volumeSample.blendWeight <= 1.0e-5) {
            continue;
        }
        const double tileWeight = volumeSample.blendWeight;
        const float cementFraction = static_cast<float>(std::clamp(volumeSample.cementationFraction, 0.0, 1.0));
        const float damageFraction = static_cast<float>(std::clamp(volumeSample.brittleDamageFraction, 0.0, 1.0));
        const float precipitateBlend =
            std::clamp(cementFraction * static_cast<float>(volumeSample.precipitateAlbedoBlendScale), 0.0f, 0.85f);
        const glm::vec3 matrixAlbedoRedGreenBlue{static_cast<float>(volumeSample.dryDiffuseAlbedoRedGreenBlue[0U]),
                                                 static_cast<float>(volumeSample.dryDiffuseAlbedoRedGreenBlue[1U]),
                                                 static_cast<float>(volumeSample.dryDiffuseAlbedoRedGreenBlue[2U])};
        const glm::vec3 precipitateAlbedoRedGreenBlue{
            static_cast<float>(volumeSample.precipitateAlbedoRedGreenBlue[0U]),
            static_cast<float>(volumeSample.precipitateAlbedoRedGreenBlue[1U]),
            static_cast<float>(volumeSample.precipitateAlbedoRedGreenBlue[2U])};
        const float damageDarkeningFactor = 1.0f - 0.14f * damageFraction * (1.0f - cementFraction);
        const glm::vec3 dryMineralAlbedoRedGreenBlue =
            glm::mix(matrixAlbedoRedGreenBlue, precipitateAlbedoRedGreenBlue, precipitateBlend) * damageDarkeningFactor;
        const float leknerDorfFactor =
            static_cast<float>(std::clamp(volumeSample.wetDarkeningReflectanceFactor, 0.18, 1.0));
        const glm::vec3 wettedAlbedo =
            glm::clamp(dryMineralAlbedoRedGreenBlue * leknerDorfFactor, glm::vec3{0.015f}, glm::vec3{0.92f});
        const float poreWetness = static_cast<float>(std::clamp(volumeSample.saturationFraction, 0.0, 1.0));
        const float dryRoughness =
            std::clamp(static_cast<float>(volumeSample.drySurfaceRoughness) +
                           cementFraction * static_cast<float>(volumeSample.precipitateRoughnessDelta) +
                           0.06f * damageFraction * (1.0f - cementFraction),
                       0.25f, 0.96f);
        const float wettedRoughness = std::clamp(dryRoughness * (1.0f - 0.42f * poreWetness), 0.18f, 0.96f);

        weightSum += tileWeight;
        weightedAlbedo += static_cast<float>(tileWeight) * wettedAlbedo;
        weightedRoughness += tileWeight * static_cast<double>(wettedRoughness);
        weightedWetness += tileWeight * static_cast<double>(poreWetness);
        weightedTemperature += tileWeight * volumeSample.temperatureKelvin;
        if (tileWeight > dominantWeight) {
            dominantWeight = tileWeight;
            const bool unconsolidatedFragmented =
                volumeSample.cementationFraction <= 1.0e-9 && volumeSample.brittleDamageFraction >= 0.95;
            dominantMatterClass =
                unconsolidatedFragmented ? volumetricMatterTalusScree : volumeSample.volumetricMatterClassTag;
        }
    }
    if (weightSum <= 1.0e-5) {
        return;
    }
    const float inverseWeight = static_cast<float>(1.0 / weightSum);
    const float macroBlend = static_cast<float>(std::clamp(weightSum, 0.0, 1.0));
    sampleInOut.mineralogyAlbedoRgb =
        glm::mix(sampleInOut.mineralogyAlbedoRgb, weightedAlbedo * inverseWeight, macroBlend);
    sampleInOut.roughness =
        glm::mix(sampleInOut.roughness, static_cast<float>(weightedRoughness / weightSum), macroBlend);
    sampleInOut.wetness = std::max(sampleInOut.wetness, static_cast<float>(weightedWetness / weightSum) * macroBlend);
    sampleInOut.surfaceTemperatureKelvin =
        glm::mix(sampleInOut.surfaceTemperatureKelvin, static_cast<float>(weightedTemperature / weightSum), macroBlend);
    if (macroBlend >= 0.5f) {
        sampleInOut.primaryMatterClass = dominantMatterClass;
        sampleInOut.secondaryMatterClass = dominantMatterClass;
        sampleInOut.secondaryMatterBlend = 0.0f;
    }
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
