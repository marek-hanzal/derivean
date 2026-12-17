#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>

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
    const float span = edgeEnd - edgeStart;
    if (!(span > 0.0f)) {
        return value >= edgeEnd ? 1.0f : 0.0f;
    }
    const float fraction = std::clamp((value - edgeStart) / span, 0.0f, 1.0f);
    return fraction * fraction * (3.0f - 2.0f * fraction);
}

// Sparse Poisson sub-resolution simple impact-pit band: steep D^-3 size spectrum (Neukum, Ivanov & Hartmann 2001),
// diffusive degradation variance (Pike 1977; Fassett & Thomson 2014), Shoemaker (1962) / Gault & Wedekind (1978)
// oblique grazing ellipticity (< 15 deg), and broken asymmetric rims. Requires 0.58 * blockStrideMeters > maxReach.
template <float minimumDiameterMeters, float maximumDiameterMeters>
inline void accumulateSimpleImpactPitScale(double eastMeters, double southMeters, double blockStrideMeters,
                                           double phaseEast, double phaseSouth, std::uint64_t scaleSeed,
                                           float pitThreshold, float amplitudeScale, double& totalDeltaMetersInOut,
                                           float& extraExhumationMetersInOut,
                                           float& extraGranularMetersInOut) noexcept {
    if (!(pitThreshold > 0.0f) || !(amplitudeScale > 0.0f)) {
        return;
    }
    constexpr float maximumReachFactor = 1.29f * 1.12f * 1.48f;
    constexpr float maximumScaleReachMeters = 0.5f * maximumDiameterMeters * maximumReachFactor;
    constexpr float maximumScaleReachSquared = maximumScaleReachMeters * maximumScaleReachMeters;
    constexpr float inverseMinimumCubed =
        1.0f / (minimumDiameterMeters * minimumDiameterMeters * minimumDiameterMeters);
    constexpr float inverseMaximumCubed =
        1.0f / (maximumDiameterMeters * maximumDiameterMeters * maximumDiameterMeters);

    const double inverseBlockStride = 1.0 / blockStrideMeters;
    const double blockEastCoordinate = eastMeters * inverseBlockStride + phaseEast;
    const double blockSouthCoordinate = southMeters * inverseBlockStride + phaseSouth;
    const auto baseEast = static_cast<std::int64_t>(std::floor(blockEastCoordinate - 0.5));
    const auto baseSouth = static_cast<std::int64_t>(std::floor(blockSouthCoordinate - 0.5));
    for (std::int64_t offsetSouth = 0; offsetSouth <= 1; ++offsetSouth) {
        const std::int64_t blockSouth = baseSouth + offsetSouth;
        for (std::int64_t offsetEast = 0; offsetEast <= 1; ++offsetEast) {
            const std::int64_t blockEast = baseEast + offsetEast;
            const std::uint64_t arrivalHash =
                advanceOutcropSplitMix64(scaleSeed ^ (static_cast<std::uint64_t>(blockEast) * 0x9E3779B97F4A7C15ULL) ^
                                         (static_cast<std::uint64_t>(blockSouth) * 0xBF58476D1CE4E5B9ULL));
            const float pitArrival = outcropHashToUnitFloat(arrivalHash);
            if (!(pitArrival < pitThreshold)) {
                continue;
            }
            const std::uint64_t centerEastHash = advanceOutcropSplitMix64(arrivalHash);
            const std::uint64_t centerSouthHash = advanceOutcropSplitMix64(centerEastHash);
            const float deltaEast = static_cast<float>(
                (blockEastCoordinate - (static_cast<double>(blockEast) + 0.08 +
                                        0.84 * static_cast<double>(outcropHashToUnitFloat(centerEastHash)))) *
                blockStrideMeters);
            const float deltaSouth = static_cast<float>(
                (blockSouthCoordinate - (static_cast<double>(blockSouth) + 0.08 +
                                         0.84 * static_cast<double>(outcropHashToUnitFloat(centerSouthHash)))) *
                blockStrideMeters);
            const float distanceSquared = deltaEast * deltaEast + deltaSouth * deltaSouth;
            if (!(distanceSquared < maximumScaleReachSquared)) {
                continue;
            }
            const std::uint64_t diameterHash = advanceOutcropSplitMix64(centerSouthHash);
            const float diameterSample = std::clamp(outcropHashToUnitFloat(diameterHash), 0.0f, 0.9999f);
            const float diameterMeters =
                1.0f / std::cbrt(inverseMinimumCubed + diameterSample * (inverseMaximumCubed - inverseMinimumCubed));
            const float rimRadiusMeters = 0.5f * diameterMeters;
            const float boundingRadiusMeters = rimRadiusMeters * maximumReachFactor;
            if (!(distanceSquared < boundingRadiusMeters * boundingRadiusMeters)) {
                continue;
            }
            const std::uint64_t degradationHash = advanceOutcropSplitMix64(diameterHash);
            const std::uint64_t obliquityHash = advanceOutcropSplitMix64(degradationHash);
            const std::uint64_t azimuthHash = advanceOutcropSplitMix64(obliquityHash);
            const std::uint64_t harmonicHash = advanceOutcropSplitMix64(azimuthHash);
            const float freshnessSample = outcropHashToUnitFloat(degradationHash);
            const float freshnessFactor = freshnessSample * std::sqrt(freshnessSample);
            const float degradationFactor = 1.0f - freshnessFactor;

            // Shoemaker (1962) / Gault & Wedekind (1978): sin^2(15 deg) = 6.7% grazing impacts are elliptical;
            // steeper impacts (> 15 deg) produce circular craters (aspectRatio == 1.0).
            constexpr float shoemakerGrazingProbability = 0.067f;
            const float obliquitySample = outcropHashToUnitFloat(obliquityHash);
            float aspectRatio = 1.0f;
            float butterflyWeight = 0.0f;
            if (obliquitySample < shoemakerGrazingProbability) {
                const float grazing = 1.0f - (obliquitySample / shoemakerGrazingProbability);
                aspectRatio = 1.15f + 0.50f * grazing;
                butterflyWeight = 0.35f + 0.45f * grazing;
            }
            const float majorScale = std::sqrt(aspectRatio);
            const float minorScale = 1.0f / majorScale;
            const float azimuthRadians = outcropHashToUnitFloat(azimuthHash) * (2.0f * std::numbers::pi_v<float>);
            const float cosineAzimuth = std::cos(azimuthRadians);
            const float sineAzimuth = std::sin(azimuthRadians);
            const float downrange = (cosineAzimuth * deltaEast + sineAzimuth * deltaSouth) * minorScale;
            const float crossrange = (-sineAzimuth * deltaEast + cosineAzimuth * deltaSouth) * majorScale;
            const float ellipticalMeters = std::sqrt(downrange * downrange + crossrange * crossrange);
            const float inverseElliptical = ellipticalMeters > 1.0e-5f ? (1.0f / ellipticalMeters) : 0.0f;
            const float unitDownrange = inverseElliptical > 0.0f ? (downrange * inverseElliptical) : 1.0f;
            const float unitCrossrange = inverseElliptical > 0.0f ? (crossrange * inverseElliptical) : 0.0f;
            const float cosineTwo = unitDownrange * unitDownrange - unitCrossrange * unitCrossrange;
            const float sineTwo = 2.0f * unitDownrange * unitCrossrange;
            const float cosineThree = unitDownrange * (4.0f * unitDownrange * unitDownrange - 3.0f);
            const float sineThree = unitCrossrange * (3.0f - 4.0f * unitCrossrange * unitCrossrange);
            const float phaseTwo = 2.0f * outcropHashToUnitFloat(harmonicHash) - 1.0f;
            const float phaseThree = 2.0f * outcropHashToUnitFloat(advanceOutcropSplitMix64(harmonicHash)) - 1.0f;
            const float planformScale =
                std::clamp(1.0f +
                               (0.045f + 0.035f * degradationFactor) *
                                   (phaseTwo * cosineTwo + (1.0f - std::abs(phaseTwo)) * sineTwo) +
                               0.055f * (phaseThree * cosineThree + (1.0f - std::abs(phaseThree)) * sineThree),
                           0.88f, 1.12f);

            const float radialRatio = ellipticalMeters / (rimRadiusMeters * planformScale);
            const float apronWidth = 0.36f + 0.12f * degradationFactor;
            if (!(radialRatio < 1.0f + apronWidth)) {
                continue;
            }
            const float activation = amplitudeScale * smoothRampZeroOne(pitThreshold - pitArrival, 0.0f, 0.04f);
            const float bowlDepthMeters = (0.055f + 0.145f * freshnessFactor) * diameterMeters * activation;
            // Exact integral volume conservation between excavated bowl and rim/apron ejecta (zero net mass bias
            // between Stage C and Stage B; azimuthal harmonics integrate to zero over [0, 2*pi]).
            const float bowlVolumeFactor = 0.5f - (0.28f * degradationFactor) / 6.0f;
            const float rimVolumeFactor = (1.0f / 3.0f) + apronWidth + 0.30f * apronWidth * apronWidth;
            const float conservedRimMeters = bowlDepthMeters * (bowlVolumeFactor / rimVolumeFactor);
            const float brokenRim = 0.32f * (phaseTwo * cosineTwo - (1.0f - std::abs(phaseTwo)) * sineTwo) +
                                    0.28f * (phaseThree * sineThree - (1.0f - std::abs(phaseThree)) * cosineThree) +
                                    butterflyWeight * (0.24f * unitDownrange - 0.28f * cosineTwo);
            const float rimHeightMeters = conservedRimMeters * std::clamp(1.0f + brokenRim, 0.35f, 1.65f);
            if (radialRatio < 1.0f) {
                const float ratioSquared = radialRatio * radialRatio;
                const float bowlShape = (1.0f - ratioSquared) * (1.0f - 0.28f * degradationFactor * ratioSquared);
                const float elevationDelta =
                    -bowlDepthMeters * bowlShape + rimHeightMeters * ratioSquared * ratioSquared;
                totalDeltaMetersInOut += static_cast<double>(elevationDelta);
                if (elevationDelta < 0.0f) {
                    extraExhumationMetersInOut = std::max(extraExhumationMetersInOut, -elevationDelta);
                }
            } else {
                const float outside = (radialRatio - 1.0f) / apronWidth;
                const float decay = 1.0f - outside;
                const float apronMeters = rimHeightMeters * decay * decay * (1.0f + 2.0f * outside);
                totalDeltaMetersInOut += static_cast<double>(apronMeters);
                extraGranularMetersInOut += 0.65f * apronMeters;
            }
        }
    }
}

// Deterministic world-fixed sub-2m fluence-driven irregular simple impact micro-pits (0.45-4.2 m; Neukum, Ivanov &
// Hartmann 2001; Pike 1977; Shoemaker 1962; Fassett & Thomson 2014). Strictly 0.0 m on unbombarded or molten surfaces.
inline void applyStageCSubMeterOutcropDetail(const RegionalCrustTile& tile, double scaledU, double scaledV,
                                             RegionalCrustTileSample& sampleInOut) noexcept {
    if (tile.key.stage != RegionalCrustTileStage::StageCOutcrop || tile.isTriviallyFlat || !sampleInOut.valid ||
        tile.faceGridResolution == 0U) {
        return;
    }

    const float solidSurfaceFactor =
        (1.0f - smoothRampZeroOne(sampleInOut.radiantTemperatureOverrideKelvin, 1'050.0f, 1'200.0f)) *
        (1.0f - smoothRampZeroOne(sampleInOut.mobileFluidThicknessMeters, 0.02f, 0.18f));
    if (!(solidSurfaceFactor > 1.0e-4f)) {
        return;
    }
    const float eastFraction = static_cast<float>(std::clamp(scaledU - static_cast<double>(tile.key.tileX), 0.0, 1.0));
    const float southFraction = static_cast<float>(std::clamp(scaledV - static_cast<double>(tile.key.tileY), 0.0, 1.0));
    const std::array<float, 4U> cornerWeights{(1.0f - eastFraction) * (1.0f - southFraction),
                                              eastFraction * (1.0f - southFraction),
                                              (1.0f - eastFraction) * southFraction, eastFraction * southFraction};
    float localImpactFluence = 0.0f;
    std::array<std::uint32_t, 4U> uniqueGenerations{};
    std::array<float, 4U> uniqueGenerationWeights{};
    std::uint32_t uniqueGenerationCount = 0U;
    for (std::size_t cornerSlot = 0U; cornerSlot < 4U; ++cornerSlot) {
        const float weight = cornerWeights[cornerSlot];
        localImpactFluence += weight * tile.cornerImpactFluencePerSquareKilometer[cornerSlot];
        if (!(weight > 1.0e-5f)) {
            continue;
        }
        const std::uint32_t generation = tile.cornerSurfaceGenerationId[cornerSlot];
        std::uint32_t slot = 0U;
        while (slot < uniqueGenerationCount && uniqueGenerations[slot] != generation) {
            ++slot;
        }
        if (slot == uniqueGenerationCount) {
            uniqueGenerations[uniqueGenerationCount++] = generation;
        }
        uniqueGenerationWeights[slot] += weight;
    }

    const float pitActivity = localImpactFluence > 0.0f ? (localImpactFluence / (localImpactFluence + 0.0055f)) : 0.0f;
    if (!(pitActivity > 1.0e-4f)) {
        return;
    }

    const double globalCoordinateEastMeters =
        scaledU * static_cast<double>(regionalTileCoreSideCells) * targetStageCCellSpacingMeters;
    const double globalCoordinateSouthMeters =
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
        accumulateSimpleImpactPitScale<1.4f, 4.2f>(
            globalCoordinateEastMeters, globalCoordinateSouthMeters, 8.4, 0.0, 0.0, generationSeed, 0.15f * pitActivity,
            generationWeight, totalElevationDeltaMeters, extraExhumationMeters, extraGranularMeters);
        accumulateSimpleImpactPitScale<0.45f, 1.5f>(globalCoordinateEastMeters, globalCoordinateSouthMeters, 3.2, 0.37,
                                                    0.61, generationSeed ^ 0xA24BAED4963EE407ULL, 0.18f * pitActivity,
                                                    generationWeight, totalElevationDeltaMeters, extraExhumationMeters,
                                                    extraGranularMeters);
    }

    sampleInOut.elevationMeters += static_cast<double>(solidSurfaceFactor) * totalElevationDeltaMeters;
    sampleInOut.exhumationDepthMeters += solidSurfaceFactor * extraExhumationMeters;
    sampleInOut.granularThicknessMeters =
        std::max(0.0f, sampleInOut.granularThicknessMeters + solidSurfaceFactor * extraGranularMeters);
}

} // namespace derivean::engine::regionalCrustCascade
