#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::engine::regionalCrustCascade {

[[nodiscard]] inline std::uint64_t advanceOutcropSplitMix64(std::uint64_t state) noexcept {
    state += 0x9E3779B97F4A7C15ULL;
    state = (state ^ (state >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    state = (state ^ (state >> 27U)) * 0x94D049BB133111EBULL;
    return state ^ (state >> 31U);
}

[[nodiscard]] inline float outcropHashToUnitFloat(std::uint64_t hashBits) noexcept {
    return static_cast<float>(hashBits >> 40U) * (1.0f / 16777216.0f);
}

[[nodiscard]] inline float smoothRampZeroOne(float value, float edgeStart, float edgeEnd) noexcept {
    if (!(edgeEnd > edgeStart)) {
        return value >= edgeEnd ? 1.0f : 0.0f;
    }
    const float fraction = std::clamp((value - edgeStart) / (edgeEnd - edgeStart), 0.0f, 1.0f);
    return fraction * fraction * (3.0f - 2.0f * fraction);
}

// Evaluates one sparse Poisson sub-resolution simple impact-pit band (Neukum, Ivanov & Hartmann 2001; Pike 1977).
// Wide [0.08, 0.92] center jitter and low occupancy (pitThreshold <= 0.18) prevent any regular grid periodicity while
// guaranteeing that (0.5 + 0.08) * blockStrideMeters exceeds 1.45 * 0.5 * maximumDiameterMeters so a 2x2 neighborhood
// lookup is strictly exact across every block and Stage C tile boundary.
inline void accumulateSimpleImpactPitScale(double globalMetersX, double globalMetersY, double blockStrideMeters,
                                           double phaseOffsetX, double phaseOffsetY, std::uint64_t scaleSeed,
                                           float minimumDiameterMeters, float maximumDiameterMeters, float pitThreshold,
                                           float amplitudeScale, double& totalElevationDeltaMetersInOut,
                                           float& extraExhumationMetersInOut,
                                           float& extraGranularMetersInOut) noexcept {
    if (!(pitThreshold > 0.0f) || !(amplitudeScale > 0.0f)) {
        return;
    }

    const double inverseBlockStride = 1.0 / blockStrideMeters;
    const double blockCoordinateX = globalMetersX * inverseBlockStride + phaseOffsetX;
    const double blockCoordinateY = globalMetersY * inverseBlockStride + phaseOffsetY;
    const std::int64_t baseBlockX = static_cast<std::int64_t>(std::floor(blockCoordinateX - 0.5));
    const std::int64_t baseBlockY = static_cast<std::int64_t>(std::floor(blockCoordinateY - 0.5));
    const float inverseMinimumDiameterSquared = 1.0f / (minimumDiameterMeters * minimumDiameterMeters);
    const float inverseMaximumDiameterSquared = 1.0f / (maximumDiameterMeters * maximumDiameterMeters);

    for (std::int64_t offsetY = 0; offsetY <= 1; ++offsetY) {
        const std::int64_t blockY = baseBlockY + offsetY;
        for (std::int64_t offsetX = 0; offsetX <= 1; ++offsetX) {
            const std::int64_t blockX = baseBlockX + offsetX;
            const std::uint64_t blockKey = scaleSeed ^ (static_cast<std::uint64_t>(blockX) * 0x9E3779B97F4A7C15ULL) ^
                                           (static_cast<std::uint64_t>(blockY) * 0xBF58476D1CE4E5B9ULL);
            const std::uint64_t hash0 = advanceOutcropSplitMix64(blockKey);
            const float pitArrival = outcropHashToUnitFloat(hash0);
            if (!(pitArrival < pitThreshold)) {
                continue;
            }

            const std::uint64_t hash1 = advanceOutcropSplitMix64(hash0);
            const std::uint64_t hash2 = advanceOutcropSplitMix64(hash1);
            const std::uint64_t hash3 = advanceOutcropSplitMix64(hash2);
            const float pitCenterX = 0.08f + 0.84f * outcropHashToUnitFloat(hash1);
            const float pitCenterY = 0.08f + 0.84f * outcropHashToUnitFloat(hash2);
            const float offsetMetersX = static_cast<float>(
                (blockCoordinateX - (static_cast<double>(blockX) + static_cast<double>(pitCenterX))) *
                blockStrideMeters);
            const float offsetMetersY = static_cast<float>(
                (blockCoordinateY - (static_cast<double>(blockY) + static_cast<double>(pitCenterY))) *
                blockStrideMeters);
            const float uniformDiameter = std::clamp(outcropHashToUnitFloat(hash3), 0.0f, 0.9999f);
            // Power-law N(>D) ~ D^-2 across [minimumDiameterMeters, maximumDiameterMeters].
            const float diameterMeters =
                1.0f / std::sqrt(inverseMinimumDiameterSquared +
                                 uniformDiameter * (inverseMaximumDiameterSquared - inverseMinimumDiameterSquared));
            const float rimRadiusMeters = 0.5f * diameterMeters;
            const float outerRadiusMeters = 1.45f * rimRadiusMeters;
            const float distanceSquared = offsetMetersX * offsetMetersX + offsetMetersY * offsetMetersY;
            if (!(distanceSquared < outerRadiusMeters * outerRadiusMeters)) {
                continue;
            }

            const float radialRatio = std::sqrt(distanceSquared) / rimRadiusMeters;
            const float smoothActivation = amplitudeScale * smoothRampZeroOne(pitThreshold - pitArrival, 0.0f, 0.04f);
            const float bowlDepthMeters = 0.20f * diameterMeters * smoothActivation;
            const float rimHeightMeters = 0.042f * diameterMeters * smoothActivation;
            if (radialRatio < 1.0f) {
                const float radialRatioSquared = radialRatio * radialRatio;
                const float elevationDeltaMeters =
                    -bowlDepthMeters * (1.0f - radialRatioSquared) + rimHeightMeters * radialRatioSquared;
                totalElevationDeltaMetersInOut += static_cast<double>(elevationDeltaMeters);
                if (elevationDeltaMeters < 0.0f) {
                    extraExhumationMetersInOut = std::max(extraExhumationMetersInOut, -elevationDeltaMeters);
                }
            } else {
                const float outsideFraction = (radialRatio - 1.0f) / 0.45f;
                const float decay = 1.0f - outsideFraction;
                const float rimApronMeters = rimHeightMeters * decay * decay * (1.0f + 2.0f * outsideFraction);
                totalElevationDeltaMetersInOut += static_cast<double>(rimApronMeters);
                extraGranularMetersInOut += 0.65f * rimApronMeters;
            }
        }
    }
}

// Deterministic world-fixed sub-2m fluence-driven simple impact micro-pits (0.6-3.6 m; Neukum, Ivanov & Hartmann 2001;
// Pike 1977) evaluated inside Stage C point readout so Explorer, Jolt, FluidBed, 0.25 m voxel chunks, and near
// heightfields share exact 0.000000 m unity and < 1 mm tile seams. Strictly 0.000000000 m on unbombarded (t = 0) or
// freshly molten surfaces; generation-aware across remelt episodes with dual-scale sparse Poisson blocks and zero
// periodic boulder stamps.
inline void applyStageCSubMeterOutcropDetail(const RegionalCrustTile& tile, double scaledU, double scaledV,
                                             RegionalCrustTileSample& sampleInOut) noexcept {
    if (tile.key.stage != RegionalCrustTileStage::StageCOutcrop || tile.isTriviallyFlat || !sampleInOut.valid ||
        tile.faceGridResolution == 0U) {
        return;
    }

    const float moltenThermalSuppression =
        1.0f - smoothRampZeroOne(sampleInOut.radiantTemperatureOverrideKelvin, 1'050.0f, 1'200.0f);
    const float moltenFluidSuppression = 1.0f - smoothRampZeroOne(sampleInOut.mobileFluidThicknessMeters, 0.02f, 0.18f);
    const float solidSurfaceFactor = moltenThermalSuppression * moltenFluidSuppression;
    if (!(solidSurfaceFactor > 1.0e-4f)) {
        return;
    }

    const float coreFractionX = static_cast<float>(std::clamp(scaledU - static_cast<double>(tile.key.tileX), 0.0, 1.0));
    const float coreFractionY = static_cast<float>(std::clamp(scaledV - static_cast<double>(tile.key.tileY), 0.0, 1.0));
    const float cornerWeight00 = (1.0f - coreFractionX) * (1.0f - coreFractionY);
    const float cornerWeight10 = coreFractionX * (1.0f - coreFractionY);
    const float cornerWeight01 = (1.0f - coreFractionX) * coreFractionY;
    const float cornerWeight11 = coreFractionX * coreFractionY;

    const float localImpactFluence =
        std::max(0.0f, cornerWeight00 * tile.cornerImpactFluencePerSquareKilometer[0U] +
                           cornerWeight10 * tile.cornerImpactFluencePerSquareKilometer[1U] +
                           cornerWeight01 * tile.cornerImpactFluencePerSquareKilometer[2U] +
                           cornerWeight11 * tile.cornerImpactFluencePerSquareKilometer[3U]);

    // Fluence is in authoritative cumulative N(>1 km)/km^2 units (Neukum, Ivanov & Hartmann 2001): meter-scale
    // micro-pits reach equilibrium saturation near 0.0055 / km^2 (rational Michaelis-Menten saturation remains
    // C^infinity smooth and strictly 0.0 at zero fluence).
    const float pitActivity = localImpactFluence > 0.0f ? (localImpactFluence / (localImpactFluence + 0.0055f)) : 0.0f;
    if (!(pitActivity > 1.0e-4f)) {
        return;
    }

    // Collect distinct remelt surface generations weighted bilinearly across the 4 shared tile corners (exact C^0
    // continuity across remelt boundaries and tile seams; fast single-entry path on homogeneous plates).
    std::array<std::uint32_t, 4U> uniqueGenerations{};
    std::array<float, 4U> uniqueGenerationWeights{};
    std::uint32_t uniqueGenerationCount = 0U;
    const std::array<float, 4U> cornerWeights{cornerWeight00, cornerWeight10, cornerWeight01, cornerWeight11};
    for (std::size_t cornerSlot = 0U; cornerSlot < 4U; ++cornerSlot) {
        const float weight = cornerWeights[cornerSlot];
        if (!(weight > 1.0e-5f)) {
            continue;
        }
        const std::uint32_t generation = tile.cornerSurfaceGenerationId[cornerSlot];
        bool merged = false;
        for (std::uint32_t existing = 0U; existing < uniqueGenerationCount; ++existing) {
            if (uniqueGenerations[existing] == generation) {
                uniqueGenerationWeights[existing] += weight;
                merged = true;
                break;
            }
        }
        if (!merged) {
            uniqueGenerations[uniqueGenerationCount] = generation;
            uniqueGenerationWeights[uniqueGenerationCount] = weight;
            ++uniqueGenerationCount;
        }
    }

    const double globalMetersX =
        scaledU * static_cast<double>(regionalTileCoreSideCells) * targetStageCCellSpacingMeters;
    const double globalMetersY =
        scaledV * static_cast<double>(regionalTileCoreSideCells) * targetStageCCellSpacingMeters;
    const std::uint64_t faceSeed =
        tile.outcropRandomSeed ^ (static_cast<std::uint64_t>(tile.key.faceIndex + 1U) * 0xD1B54A32D192ED03ULL);

    double totalElevationDeltaMeters = 0.0;
    float extraExhumationMeters = 0.0f;
    float extraGranularMeters = 0.0f;

    for (std::uint32_t generationSlot = 0U; generationSlot < uniqueGenerationCount; ++generationSlot) {
        const std::uint32_t generation = uniqueGenerations[generationSlot];
        const float generationWeight = uniqueGenerationWeights[generationSlot];
        const std::uint64_t generationSeed =
            generation == 0U ? faceSeed : (faceSeed ^ (static_cast<std::uint64_t>(generation) * 0xBF58476D1CE4E5B9ULL));

        // Coarse sparse Poisson scale: 1.6-3.6 m simple impact pits (support <= 2.61 m < 0.58 * 7.2 m = 4.18 m).
        accumulateSimpleImpactPitScale(globalMetersX, globalMetersY, 7.2, 0.0, 0.0, generationSeed, 1.6f, 3.6f,
                                       0.14f * pitActivity, generationWeight, totalElevationDeltaMeters,
                                       extraExhumationMeters, extraGranularMeters);
        // Fine shifted incommensurate scale: 0.6-1.6 m simple impact pits (support <= 1.16 m < 0.58 * 3.1 m = 1.80 m).
        accumulateSimpleImpactPitScale(globalMetersX, globalMetersY, 3.1, 0.37, 0.61,
                                       generationSeed ^ 0xA24BAED4963EE407ULL, 0.6f, 1.6f, 0.16f * pitActivity,
                                       generationWeight, totalElevationDeltaMeters, extraExhumationMeters,
                                       extraGranularMeters);
    }

    const double solidFactorDouble = static_cast<double>(solidSurfaceFactor);
    sampleInOut.elevationMeters += solidFactorDouble * totalElevationDeltaMeters;
    sampleInOut.exhumationDepthMeters += solidSurfaceFactor * extraExhumationMeters;
    sampleInOut.granularThicknessMeters =
        std::max(0.0f, sampleInOut.granularThicknessMeters + solidSurfaceFactor * extraGranularMeters);
}

} // namespace derivean::engine::regionalCrustCascade
