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

// Deterministic world-fixed sub-2m outcrop micro-relief evaluated inside Stage C point readout so Explorer, Jolt,
// FluidBed, 0.25 m voxel chunks, and near heightfields share exact 0.000000 m unity and < 1 mm tile seams:
// - 0.6-3.6 m sub-resolution simple impact pits (Neukum, Ivanov & Hartmann 2001; Pike 1977) driven strictly by
//   committed planetary impact fluence (zero on unbombarded t = 0 or freshly molten surfaces).
// - 0.25-2.5 m angular cleaved polyhedron ejecta & cliff-spall boulders (Bart & Melosh 2010) bounded within 2.88 m
//   support so an O(1) 2x2 world-fixed block lookup is exact across all tile boundaries (~20 ns per query).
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
    const float localThermalContraction = std::max(0.0f, cornerWeight00 * tile.cornerThermalContractionRatio[0U] +
                                                             cornerWeight10 * tile.cornerThermalContractionRatio[1U] +
                                                             cornerWeight01 * tile.cornerThermalContractionRatio[2U] +
                                                             cornerWeight11 * tile.cornerThermalContractionRatio[3U]);

    // Fluence is in authoritative cumulative N(>1 km)/km^2 units (Neukum, Ivanov & Hartmann 2001): meter-scale
    // micro-pits reach equilibrium saturation near 0.004-0.0055 / km^2 (rational Michaelis-Menten saturation avoids
    // transcendental exp overhead while remaining C^infinity smooth and strictly 0.0 at zero fluence).
    const float ejectaSupply = localImpactFluence > 0.0f ? (localImpactFluence / (localImpactFluence + 0.0040f)) : 0.0f;
    const float thermalFractureSupply = smoothRampZeroOne(localThermalContraction, 0.5f, 4.0f);
    const float cliffSpallSupply =
        smoothRampZeroOne(sampleInOut.granularThicknessMeters, 0.20f, 2.2f) * (0.40f + 0.60f * sampleInOut.rockDamage);
    const float pitActivity = localImpactFluence > 0.0f ? (localImpactFluence / (localImpactFluence + 0.0055f)) : 0.0f;
    const float boulderActivity = std::clamp(0.52f * ejectaSupply + 0.45f * cliffSpallSupply +
                                                 0.24f * thermalFractureSupply * sampleInOut.rockDamage,
                                             0.0f, 0.72f);
    if (!(pitActivity > 1.0e-4f) && !(boulderActivity > 1.0e-4f)) {
        return;
    }

    // World-fixed 4.0 m (2 Stage C cell) lattice on this cube face: identical across every Stage C tile boundary.
    constexpr double blockStrideMeters = 4.0;
    const double globalCellX = scaledU * static_cast<double>(regionalTileCoreSideCells);
    const double globalCellY = scaledV * static_cast<double>(regionalTileCoreSideCells);
    const double blockCoordinateX = 0.5 * globalCellX;
    const double blockCoordinateY = 0.5 * globalCellY;
    const std::int64_t baseBlockX = static_cast<std::int64_t>(std::floor(blockCoordinateX - 0.5));
    const std::int64_t baseBlockY = static_cast<std::int64_t>(std::floor(blockCoordinateY - 0.5));

    const std::uint64_t faceSeed =
        tile.outcropRandomSeed ^ (static_cast<std::uint64_t>(tile.key.faceIndex + 1U) * 0xD1B54A32D192ED03ULL);
    static constexpr std::array<float, 16U> orientationCosines{
        1.0000000f,  0.9238795f,  0.7071068f,  0.3826834f,  0.0000000f, -0.3826834f, -0.7071068f, -0.9238795f,
        -1.0000000f, -0.9238795f, -0.7071068f, -0.3826834f, 0.0000000f, 0.3826834f,  0.7071068f,  0.9238795f,
    };
    static constexpr std::array<float, 16U> orientationSines{
        0.0000000f, 0.3826834f,  0.7071068f,  0.9238795f,  1.0000000f,  0.9238795f,  0.7071068f,  0.3826834f,
        0.0000000f, -0.3826834f, -0.7071068f, -0.9238795f, -1.0000000f, -0.9238795f, -0.7071068f, -0.3826834f,
    };

    double totalElevationDeltaMeters = 0.0;
    float maximumBoulderCover = 0.0f;
    float extraExhumationMeters = 0.0f;
    float extraGranularMeters = 0.0f;

    const float pitThreshold = 0.36f * pitActivity;
    for (std::int64_t offsetY = 0; offsetY <= 1; ++offsetY) {
        const std::int64_t blockY = baseBlockY + offsetY;
        for (std::int64_t offsetX = 0; offsetX <= 1; ++offsetX) {
            const std::int64_t blockX = baseBlockX + offsetX;
            const std::uint64_t blockKey = faceSeed ^ (static_cast<std::uint64_t>(blockX) * 0x9E3779B97F4A7C15ULL) ^
                                           (static_cast<std::uint64_t>(blockY) * 0xBF58476D1CE4E5B9ULL);
            const std::uint64_t hash0 = advanceOutcropSplitMix64(blockKey);

            // 1. Sub-resolution simple impact pit (0.6-3.6 m diameter, outer ejecta <= 2.61 m <= 2.88 m exact cover).
            if (pitActivity > 1.0e-4f) {
                const float pitArrival = outcropHashToUnitFloat(hash0);
                if (pitArrival < pitThreshold) {
                    const std::uint64_t hash1 = advanceOutcropSplitMix64(hash0);
                    const std::uint64_t hash2 = advanceOutcropSplitMix64(hash1);
                    const std::uint64_t hash3 = advanceOutcropSplitMix64(hash2);
                    const float pitCenterX = 0.25f + 0.50f * outcropHashToUnitFloat(hash1);
                    const float pitCenterY = 0.25f + 0.50f * outcropHashToUnitFloat(hash2);
                    const float deltaX = static_cast<float>(
                        (blockCoordinateX - (static_cast<double>(blockX) + pitCenterX)) * blockStrideMeters);
                    const float deltaY = static_cast<float>(
                        (blockCoordinateY - (static_cast<double>(blockY) + pitCenterY)) * blockStrideMeters);
                    const float uniformDiameter = std::clamp(outcropHashToUnitFloat(hash3), 0.0f, 0.9999f);
                    // Power-law N(>D) ~ D^-2 across [0.6 m, 3.6 m].
                    constexpr float inverseMinSquared = 1.0f / (0.6f * 0.6f);
                    constexpr float inverseMaxSquared = 1.0f / (3.6f * 3.6f);
                    const float diameterMeters =
                        1.0f / std::sqrt(inverseMinSquared + uniformDiameter * (inverseMaxSquared - inverseMinSquared));
                    const float rimRadiusMeters = 0.5f * diameterMeters;
                    const float outerRadiusMeters = 1.45f * rimRadiusMeters;
                    const float distanceSquared = deltaX * deltaX + deltaY * deltaY;
                    if (distanceSquared < outerRadiusMeters * outerRadiusMeters) {
                        const float radialRatio = std::sqrt(distanceSquared) / rimRadiusMeters;
                        const float smoothActivation = smoothRampZeroOne(pitThreshold - pitArrival, 0.0f, 0.06f);
                        const float bowlDepthMeters = 0.20f * diameterMeters * smoothActivation;
                        const float rimHeightMeters = 0.048f * diameterMeters * smoothActivation;
                        if (radialRatio < 1.0f) {
                            const float uSquared = radialRatio * radialRatio;
                            const float elevationDelta =
                                -bowlDepthMeters * (1.0f - uSquared) + rimHeightMeters * uSquared;
                            totalElevationDeltaMeters += static_cast<double>(elevationDelta);
                            if (elevationDelta < 0.0f) {
                                extraExhumationMeters = std::max(extraExhumationMeters, -elevationDelta);
                            }
                        } else {
                            const float outsideFraction = (radialRatio - 1.0f) / 0.45f;
                            const float decay = 1.0f - outsideFraction;
                            const float rimApronMeters =
                                rimHeightMeters * decay * decay * (1.0f + 2.0f * outsideFraction);
                            totalElevationDeltaMeters += static_cast<double>(rimApronMeters);
                            extraGranularMeters += 0.65f * rimApronMeters;
                        }
                    }
                }
            }

            // 2. Angular cleaved polyhedron ejecta & cliff-spall boulder (0.25-2.5 m wide, <= 1.25 m radius).
            if (boulderActivity > 1.0e-4f) {
                const float boulderArrival = static_cast<float>((hash0 >> 16U) & 0xFFFFFFULL) * (1.0f / 16777216.0f);
                if (boulderArrival < boulderActivity) {
                    const std::uint64_t hash4 = advanceOutcropSplitMix64(hash0 ^ 0x94D049BB133111EBULL);
                    const std::uint64_t hash5 = advanceOutcropSplitMix64(hash4);
                    const float boulderCenterX =
                        0.25f + 0.50f * (static_cast<float>(hash4 >> 40U) * (1.0f / 16777216.0f));
                    const float boulderCenterY =
                        0.25f + 0.50f * (static_cast<float>((hash4 >> 16U) & 0xFFFFFFULL) * (1.0f / 16777216.0f));
                    const float deltaX = static_cast<float>(
                        (blockCoordinateX - (static_cast<double>(blockX) + boulderCenterX)) * blockStrideMeters);
                    const float deltaY = static_cast<float>(
                        (blockCoordinateY - (static_cast<double>(blockY) + boulderCenterY)) * blockStrideMeters);
                    // Power-law boulder radius in [0.25 m, 1.25 m] (Bart & Melosh 2010 steep size-frequency).
                    const float uniformSize = outcropHashToUnitFloat(hash5);
                    const float sizeCurve = 1.0f - uniformSize;
                    const float boulderRadiusMeters = 0.28f + 0.95f * sizeCurve * sizeCurve * sizeCurve;
                    if ((deltaX * deltaX + deltaY * deltaY) < (boulderRadiusMeters * boulderRadiusMeters * 1.44f)) {
                        const std::size_t orientationSlot = static_cast<std::size_t>((hash5 >> 36U) & 15ULL);
                        const float cosineA = orientationCosines[orientationSlot];
                        const float sineA = orientationSines[orientationSlot];
                        const float rotatedX = deltaX * cosineA + deltaY * sineA;
                        const float rotatedY = -deltaX * sineA + deltaY * cosineA;

                        // Asymmetric cleaved 4-plane rock block (conjugate fracture angles ~60 deg & 90 deg).
                        const float aspectStretch =
                            0.72f + 0.42f * (static_cast<float>((hash5 >> 12U) & 0xFFFFFFULL) * (1.0f / 16777216.0f));
                        const float plane0 = std::abs(rotatedX) / boulderRadiusMeters;
                        const float plane1 = std::abs(rotatedY) / (boulderRadiusMeters * aspectStretch);
                        const float plane2 =
                            std::abs(0.766f * rotatedX + 0.643f * rotatedY) / (boulderRadiusMeters * 0.94f);
                        const float plane3 =
                            std::abs(0.500f * rotatedX - 0.866f * rotatedY) / (boulderRadiusMeters * 0.98f);
                        const float polyhedronRadius = std::max({plane0, plane1, plane2, plane3});
                        if (polyhedronRadius < 1.0f) {
                            const float smoothPresence =
                                smoothRampZeroOne(boulderActivity - boulderArrival, 0.0f, 0.16f);
                            // Crisp beveled side faces (0.28 transition width) with slightly tilted cleaved top facet.
                            const float bevelMask = smoothRampZeroOne(1.0f - polyhedronRadius, 0.0f, 0.32f);
                            const float topTilt = std::clamp(
                                1.0f - 0.22f * (rotatedX / std::max(boulderRadiusMeters, 0.25f)), 0.78f, 1.16f);
                            const float boulderHeightMeters =
                                (0.68f * boulderRadiusMeters) * smoothPresence * bevelMask * topTilt;
                            totalElevationDeltaMeters += static_cast<double>(boulderHeightMeters);
                            maximumBoulderCover = std::max(maximumBoulderCover, bevelMask * smoothPresence);
                        }
                    }
                }
            }
        }
    }

    const double solidFactorDouble = static_cast<double>(solidSurfaceFactor);
    sampleInOut.elevationMeters += solidFactorDouble * totalElevationDeltaMeters;
    sampleInOut.exhumationDepthMeters += solidSurfaceFactor * extraExhumationMeters;
    sampleInOut.granularThicknessMeters =
        std::max(0.0f, (sampleInOut.granularThicknessMeters + solidSurfaceFactor * extraGranularMeters) *
                           (1.0f - 0.85f * solidSurfaceFactor * maximumBoulderCover));
}

} // namespace derivean::engine::regionalCrustCascade
