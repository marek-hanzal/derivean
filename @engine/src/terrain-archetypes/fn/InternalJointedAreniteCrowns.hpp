#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

inline constexpr std::uint8_t jointedAreniteCrownStyleDomedHood = 0U;
inline constexpr std::uint8_t jointedAreniteCrownStyleSlantedSlab = 1U;
inline constexpr std::uint8_t jointedAreniteCrownStyleErodedFin = 2U;
inline constexpr std::uint8_t jointedAreniteCrownStyleSteppedMonolith = 3U;

struct JointedBlockArchetypeProperties {
    double peakHeightMeters = 0.0;
    double chasmHalfWidthMeters = 6.8;
    double crownDirectionPrimary = 1.0;
    double crownDirectionSecondary = 0.0;
    double crownTiltGradient = 0.0;
    double domeHeightFraction = 0.25;
    double clearingPresenceRoll = 1.0;
    double toneSeed = 0.5;
    std::uint8_t crownStyleIdentifier = jointedAreniteCrownStyleDomedHood;
    bool isCathedralMassif = false;
    bool isHeroSpire = false;
    bool isClearingOutcrop = false;
};

struct JointedAreniteCrownSample {
    double totalHeightMeters = 0.0;
    double shelteredFlatSummitMask = 0.0;
};

[[nodiscard]] inline JointedBlockArchetypeProperties evaluateJointedBlockProperties(std::int64_t cellIndexPrimary,
                                                                                    std::int64_t cellIndexSecondary,
                                                                                    std::uint64_t faceSeed) noexcept {
    const std::uint64_t baseHash =
        hashLatticeCoordinates(cellIndexPrimary, cellIndexSecondary, 0, faceSeed ^ 0x424C4F434B31ULL);
    const std::uint64_t heightHash = mixSplitMix64Bits(baseHash ^ 0x1111111111111111ULL);
    const std::uint64_t widthHash = mixSplitMix64Bits(heightHash ^ 0x2222222222222222ULL);
    const std::uint64_t crownStyleHash = mixSplitMix64Bits(widthHash ^ 0x3333333333333333ULL);
    const std::uint64_t azimuthHash = mixSplitMix64Bits(crownStyleHash ^ 0x4444444444444444ULL);
    const std::uint64_t toneHash = mixSplitMix64Bits(azimuthHash ^ 0x5555555555555555ULL);
    const std::uint64_t clearingHash = mixSplitMix64Bits(toneHash ^ 0x6666666666666666ULL);

    const double categoryRoll = convertBitsToUnitDouble(baseHash);
    const double heightRoll = convertBitsToUnitDouble(heightHash);
    const double widthRoll = convertBitsToUnitDouble(widthHash);
    const double crownStyleRoll = convertBitsToUnitDouble(crownStyleHash);
    const double crownAzimuthRadians = 2.0 * std::numbers::pi * convertBitsToUnitDouble(azimuthHash);
    const double crownDirectionPrimary = std::cos(crownAzimuthRadians);
    const double crownDirectionSecondary = std::sin(crownAzimuthRadians);
    const double toneSeed = convertBitsToUnitDouble(toneHash);
    const double clearingPresenceRoll = convertBitsToUnitDouble(clearingHash);
    const double chasmHalfWidthMeters = 6.6 + 2.4 * widthRoll;

    // 90/10 composition: 10% towering spires (which also rise isolated in open glades), 48% coalesced massifs,
    // 23% mid-height sandstone fins/towers, 8% low weathered boulder knolls, and 11% internal chasm amphitheaters.
    if (categoryRoll < 0.10) {
        const std::uint8_t spireCrownStyle =
            crownStyleRoll < 0.68 ? jointedAreniteCrownStyleErodedFin : jointedAreniteCrownStyleDomedHood;
        return JointedBlockArchetypeProperties{
            .peakHeightMeters = 92.0 + 34.0 * heightRoll,
            .chasmHalfWidthMeters = 7.6 + 2.6 * widthRoll,
            .crownDirectionPrimary = crownDirectionPrimary,
            .crownDirectionSecondary = crownDirectionSecondary,
            .crownTiltGradient = 0.56 + 0.18 * heightRoll,
            .domeHeightFraction = 0.30 + 0.08 * widthRoll,
            .clearingPresenceRoll = clearingPresenceRoll,
            .toneSeed = toneSeed,
            .crownStyleIdentifier = spireCrownStyle,
            .isCathedralMassif = true,
            .isHeroSpire = true,
        };
    }
    if (categoryRoll < 0.58) {
        std::uint8_t massifCrownStyle = jointedAreniteCrownStyleDomedHood;
        if (crownStyleRoll >= 0.84) {
            massifCrownStyle = jointedAreniteCrownStyleSteppedMonolith;
        } else if (crownStyleRoll >= 0.66) {
            massifCrownStyle = jointedAreniteCrownStyleErodedFin;
        } else if (crownStyleRoll >= 0.34) {
            massifCrownStyle = jointedAreniteCrownStyleSlantedSlab;
        }
        return JointedBlockArchetypeProperties{
            .peakHeightMeters = 60.0 + 28.0 * heightRoll,
            .chasmHalfWidthMeters = chasmHalfWidthMeters,
            .crownDirectionPrimary = crownDirectionPrimary,
            .crownDirectionSecondary = crownDirectionSecondary,
            .crownTiltGradient = 0.48 + 0.22 * widthRoll,
            .domeHeightFraction = 0.24 + 0.08 * heightRoll,
            .clearingPresenceRoll = clearingPresenceRoll,
            .toneSeed = toneSeed,
            .crownStyleIdentifier = massifCrownStyle,
            .isCathedralMassif = true,
        };
    }
    if (categoryRoll < 0.81) {
        std::uint8_t towerCrownStyle = jointedAreniteCrownStyleDomedHood;
        if (crownStyleRoll >= 0.68) {
            towerCrownStyle = jointedAreniteCrownStyleErodedFin;
        } else if (crownStyleRoll >= 0.34) {
            towerCrownStyle = jointedAreniteCrownStyleSlantedSlab;
        }
        return JointedBlockArchetypeProperties{
            .peakHeightMeters = 48.0 + 24.0 * heightRoll,
            .chasmHalfWidthMeters = 7.0 + 2.4 * widthRoll,
            .crownDirectionPrimary = crownDirectionPrimary,
            .crownDirectionSecondary = crownDirectionSecondary,
            .crownTiltGradient = 0.52 + 0.20 * widthRoll,
            .domeHeightFraction = 0.28 + 0.08 * heightRoll,
            .clearingPresenceRoll = clearingPresenceRoll,
            .toneSeed = toneSeed,
            .crownStyleIdentifier = towerCrownStyle,
            .isCathedralMassif = true,
        };
    }
    if (categoryRoll < 0.89) {
        return JointedBlockArchetypeProperties{
            .peakHeightMeters = 22.0 + 18.0 * heightRoll,
            .chasmHalfWidthMeters = 9.0 + 3.2 * widthRoll,
            .crownDirectionPrimary = crownDirectionPrimary,
            .crownDirectionSecondary = crownDirectionSecondary,
            .crownTiltGradient = 0.58 + 0.16 * widthRoll,
            .domeHeightFraction = 0.36,
            .clearingPresenceRoll = clearingPresenceRoll,
            .toneSeed = toneSeed,
            .crownStyleIdentifier =
                crownStyleRoll < 0.55 ? jointedAreniteCrownStyleDomedHood : jointedAreniteCrownStyleErodedFin,
            .isClearingOutcrop = true,
        };
    }
    return JointedBlockArchetypeProperties{
        .peakHeightMeters = 0.0,
        .chasmHalfWidthMeters = chasmHalfWidthMeters,
        .clearingPresenceRoll = clearingPresenceRoll,
        .toneSeed = toneSeed,
    };
}

// Evaluates a steep fluted polygonal sandstone shaft transitioning smoothly from basal talus to a per-tower eroded
// crown (weathered dome hood, slanted caprock slab, narrow jagged fin, or stepped rocky summit with patchy shelter).
[[nodiscard]] inline JointedAreniteCrownSample evaluateJointedTowerProfileAndCrown(
    double inwardWallMeters, double offsetFromSeedPrimaryMeters, double offsetFromSeedSecondaryMeters,
    double targetPeakHeightMeters, const JointedBlockArchetypeProperties& block,
    const core::Vector3Double& sphereSurfaceMeters, double nyquistCrownDetail, std::uint64_t faceSeed) noexcept {
    if (!(targetPeakHeightMeters > 0.25)) {
        return {};
    }

    const double talusHeightCapMeters = std::min(6.0, 0.22 * targetPeakHeightMeters);
    const double crownReliefAllowanceMeters = block.crownStyleIdentifier == jointedAreniteCrownStyleSteppedMonolith
                                                  ? std::min(8.5, 0.13 * targetPeakHeightMeters)
                                                  : std::min(28.0, block.domeHeightFraction * targetPeakHeightMeters);
    const double sheerShaftHeightMeters =
        std::max(0.0, targetPeakHeightMeters - talusHeightCapMeters - crownReliefAllowanceMeters);

    const double talusRamp = evaluateHermiteSmoothStep(-3.6, 1.8, inwardWallMeters);
    const double sheerWallFraction = evaluateHermiteSmoothStep(-1.0, 9.8, inwardWallMeters);
    const double crownInteriorMask = evaluateHermiteSmoothStep(5.2, 13.8, inwardWallMeters);
    // Exact zero on the chasm floor (inwardWallMeters <= -3.6 m -> zero 1 m Voronoi boundary pedestal seams!).
    const double combinedWallAndTalus =
        talusHeightCapMeters * talusRamp * (0.35 + 0.65 * talusRamp) + sheerShaftHeightMeters * sheerWallFraction;

    const double crownNoiseCoarse =
        nyquistCrownDetail * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 19.0, faceSeed ^ 0x43524F574E31ULL);
    const double crownNoiseFine =
        nyquistCrownDetail * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 9.5, faceSeed ^ 0x43524F574E32ULL);

    double crownAddedHeightMeters = 0.0;
    double shelteredFlatSummitMask = 0.0;
    if (block.crownStyleIdentifier == jointedAreniteCrownStyleDomedHood) {
        const double inwardDomeFraction = std::clamp((inwardWallMeters - 4.0) / 21.0, 0.0, 1.0);
        const double roundedDomeShape = std::pow(inwardDomeFraction, 0.72);
        const double domeRibSculpting = 2.8 * crownNoiseCoarse + 1.1 * crownNoiseFine;
        crownAddedHeightMeters = crownReliefAllowanceMeters * roundedDomeShape + domeRibSculpting * crownInteriorMask;
    } else if (block.crownStyleIdentifier == jointedAreniteCrownStyleSlantedSlab) {
        const double alongTiltMeters = offsetFromSeedPrimaryMeters * block.crownDirectionPrimary +
                                       offsetFromSeedSecondaryMeters * block.crownDirectionSecondary;
        const double rawTiltOffsetMeters = alongTiltMeters * block.crownTiltGradient;
        const double clampedTiltMeters =
            std::clamp(rawTiltOffsetMeters, -0.46 * crownReliefAllowanceMeters, 0.54 * crownReliefAllowanceMeters);
        const double slabStepLedge = 2.4 * crownNoiseCoarse + 1.0 * crownNoiseFine;
        crownAddedHeightMeters =
            crownInteriorMask * (0.50 * crownReliefAllowanceMeters + clampedTiltMeters + slabStepLedge);
    } else if (block.crownStyleIdentifier == jointedAreniteCrownStyleErodedFin) {
        const double acrossFinMeters = std::abs(-offsetFromSeedPrimaryMeters * block.crownDirectionSecondary +
                                                offsetFromSeedSecondaryMeters * block.crownDirectionPrimary);
        const double finCrestProfile = 1.0 - evaluateHermiteSmoothStep(1.2, 16.5, acrossFinMeters);
        const double erodedNotchSculpting = 3.6 * crownNoiseCoarse + 1.4 * crownNoiseFine;
        crownAddedHeightMeters =
            crownInteriorMask * (crownReliefAllowanceMeters * (0.24 + 0.76 * finCrestProfile) + erodedNotchSculpting);
    } else {
        const double steppedBenchWave = evaluateHermiteSmoothStep(-0.18, 0.34, crownNoiseCoarse);
        const double rockyRimReliefMeters =
            crownReliefAllowanceMeters * (0.42 + 0.58 * steppedBenchWave) + 1.8 * crownNoiseFine;
        crownAddedHeightMeters = crownInteriorMask * rockyRimReliefMeters;
        // Patchy sheltered horizontal turf strictly inside deeper recessed pockets of broad stepped monolith crowns.
        shelteredFlatSummitMask = evaluateHermiteSmoothStep(34.0, 56.0, combinedWallAndTalus + crownAddedHeightMeters) *
                                  evaluateHermiteSmoothStep(11.0, 16.5, inwardWallMeters) * (1.0 - steppedBenchWave);
    }

    return JointedAreniteCrownSample{
        .totalHeightMeters = std::max(0.0, combinedWallAndTalus + crownAddedHeightMeters),
        .shelteredFlatSummitMask = std::clamp(shelteredFlatSummitMask, 0.0, 1.0),
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
