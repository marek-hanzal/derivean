#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

inline constexpr double jointedArenitePrimaryJointSpacingMeters = 60.0;
inline constexpr double jointedAreniteSecondaryJointSpacingMeters = 54.0;
inline constexpr double jointedAreniteChasmFloorBaselineMeters = 8.0;

struct JointedBlockArchetypeProperties {
    double peakHeightMeters = 0.0, halfExtentPrimaryMeters = 15.0, halfExtentSecondaryMeters = 13.0;
    double cornerRadiusMeters = 3.2, centerOffsetPrimaryMeters = 0.0, centerOffsetSecondaryMeters = 0.0, toneSeed = 0.5;
    bool isCathedralTower = false, isSpireNeedle = false;
};

struct JointedAreniteFaceSample {
    double pillarHeightMeters = 0.0, pillarWallMask = 0.0, pillarSummitMask = 0.0;
    double talusApronMask = 0.0, fluteStreakPhase = 0.5, towerToneSeed = 0.5;
};

[[nodiscard]] inline double computeJointedAreniteVigor(const WorldArchetypeContext& worldContext) noexcept {
    const double coarseThicknessMeters = sanitizeNonNegativeDouble(worldContext.coarseSiliciclasticThicknessMeters);
    const double lithificationFraction = sanitizeClampedUnitDouble(worldContext.sedimentLithificationFraction);
    const double brittleDamageFraction = sanitizeClampedUnitDouble(worldContext.brittleDamage);
    const double thicknessSignal = evaluateHermiteSmoothStep(18.0, 110.0, coarseThicknessMeters);
    const double lithificationSignal = evaluateHermiteSmoothStep(0.45, 0.85, lithificationFraction);
    const double jointingSignal = evaluateHermiteSmoothStep(0.03, 0.20, brittleDamageFraction);
    return std::clamp(0.78 + 0.32 * (0.45 * thicknessSignal + 0.30 * lithificationSignal + 0.25 * jointingSignal), 0.74,
                      1.12);
}

[[nodiscard]] inline JointedBlockArchetypeProperties evaluateJointedBlockProperties(std::int64_t cellIndexPrimary,
                                                                                    std::int64_t cellIndexSecondary,
                                                                                    std::uint64_t faceSeed) noexcept {
    const std::uint64_t baseHash =
        hashLatticeCoordinates(cellIndexPrimary, cellIndexSecondary, 0, faceSeed ^ 0x424C4F434B31ULL);
    const std::uint64_t heightHash = mixSplitMix64Bits(baseHash ^ 0x1111111111111111ULL);
    const std::uint64_t sizeHash = mixSplitMix64Bits(heightHash ^ 0x2222222222222222ULL);
    const std::uint64_t offsetPrimaryHash = mixSplitMix64Bits(sizeHash ^ 0x3333333333333333ULL);
    const std::uint64_t offsetSecondaryHash = mixSplitMix64Bits(offsetPrimaryHash ^ 0x4444444444444444ULL);
    const std::uint64_t toneHash = mixSplitMix64Bits(offsetSecondaryHash ^ 0x5555555555555555ULL);

    const double categoryRoll = convertBitsToUnitDouble(baseHash);
    const double heightRoll = convertBitsToUnitDouble(heightHash);
    const double sizeRoll = convertBitsToUnitDouble(sizeHash);
    const double offsetPrimarySigned = convertBitsToUnitDouble(offsetPrimaryHash) - 0.5;
    const double offsetSecondarySigned = convertBitsToUnitDouble(offsetSecondaryHash) - 0.5;
    const double toneSeed = convertBitsToUnitDouble(toneHash);

    // 90/10 Hero Landmark rule: 10% towering monolithic spires, 48% broad cathedral monoliths, 22% proud obelisk
    // blocks, 10% boulder terraces, and 10% open chasm plazas.
    if (categoryRoll < 0.58) {
        const bool isHeroSpire = categoryRoll < 0.10;
        return JointedBlockArchetypeProperties{
            .peakHeightMeters = (isHeroSpire ? 88.0 : 56.0) + (isHeroSpire ? 30.0 : 24.0) * heightRoll,
            .halfExtentPrimaryMeters = (isHeroSpire ? 15.8 : 18.6) + 2.4 * sizeRoll,
            .halfExtentSecondaryMeters = (isHeroSpire ? 13.8 : 16.2) + 2.2 * sizeRoll,
            .cornerRadiusMeters = (isHeroSpire ? 2.8 : 3.2) + 1.0 * (1.0 - sizeRoll),
            .centerOffsetPrimaryMeters = offsetPrimarySigned * 2.2,
            .centerOffsetSecondaryMeters = offsetSecondarySigned * 1.8,
            .toneSeed = toneSeed,
            .isCathedralTower = true,
            .isSpireNeedle = isHeroSpire,
        };
    }
    if (categoryRoll < 0.80) {
        return JointedBlockArchetypeProperties{
            .peakHeightMeters = 62.0 + 24.0 * heightRoll,
            .halfExtentPrimaryMeters = 13.0 + 2.2 * sizeRoll,
            .halfExtentSecondaryMeters = 11.6 + 2.0 * sizeRoll,
            .cornerRadiusMeters = 4.0 + 1.0 * (1.0 - sizeRoll),
            .centerOffsetPrimaryMeters = offsetPrimarySigned * 4.2,
            .centerOffsetSecondaryMeters = offsetSecondarySigned * 3.6,
            .toneSeed = toneSeed,
            .isSpireNeedle = true,
        };
    }
    if (categoryRoll < 0.90) {
        return JointedBlockArchetypeProperties{
            .peakHeightMeters = 12.0 + 13.0 * heightRoll,
            .halfExtentPrimaryMeters = 11.5 + 2.8 * sizeRoll,
            .halfExtentSecondaryMeters = 10.0 + 2.4 * sizeRoll,
            .cornerRadiusMeters = 3.5,
            .centerOffsetPrimaryMeters = offsetPrimarySigned * 3.8,
            .centerOffsetSecondaryMeters = offsetSecondarySigned * 3.2,
            .toneSeed = toneSeed,
        };
    }
    return JointedBlockArchetypeProperties{.peakHeightMeters = 0.0, .toneSeed = toneSeed};
}

[[nodiscard]] inline double evaluateRoundedRectangleSignedDistanceMeters(double deltaPrimaryMeters,
                                                                         double deltaSecondaryMeters,
                                                                         double halfExtentPrimaryMeters,
                                                                         double halfExtentSecondaryMeters,
                                                                         double cornerRadiusMeters) noexcept {
    const double clampedRadius =
        std::min(cornerRadiusMeters, std::min(halfExtentPrimaryMeters, halfExtentSecondaryMeters) - 0.5);
    const double innerPrimary = std::max(0.0, halfExtentPrimaryMeters - clampedRadius);
    const double innerSecondary = std::max(0.0, halfExtentSecondaryMeters - clampedRadius);
    const double excessPrimary = std::abs(deltaPrimaryMeters) - innerPrimary;
    const double excessSecondary = std::abs(deltaSecondaryMeters) - innerSecondary;
    const double outsideDistance = std::hypot(std::max(excessPrimary, 0.0), std::max(excessSecondary, 0.0));
    const double insideDistance = std::min(std::max(excessPrimary, excessSecondary), 0.0);
    return outsideDistance + insideDistance - clampedRadius;
}

// Broad flat-crowned sandstone monolith cross-section: smooth ~76-80 deg sheer shaft (zero anchor-grid quilting!)
// transitioning smoothly from a subtle basal talus foot up to a crisp rain-rounded broad flat summit plateau.
[[nodiscard]] inline double evaluatePillarProfileHeightMeters(double flutedDistanceMeters,
                                                              double targetPeakHeightMeters) noexcept {
    if (!(targetPeakHeightMeters > 0.25)) {
        return 0.0;
    }
    const double talusHeightCapMeters = std::min(6.0, 0.22 * targetPeakHeightMeters);
    const double shoulderDomeMeters = std::min(4.2, 0.12 * targetPeakHeightMeters);
    const double sheerShaftHeightMeters =
        std::max(0.0, targetPeakHeightMeters - talusHeightCapMeters - shoulderDomeMeters);
    const double talusRamp = 1.0 - evaluateHermiteSmoothStep(1.8, 7.2, flutedDistanceMeters);
    const double sheerWallFraction = 1.0 - evaluateHermiteSmoothStep(-6.6, 4.4, flutedDistanceMeters);
    const double shoulderFraction = 1.0 - evaluateHermiteSmoothStep(-10.2, -4.6, flutedDistanceMeters);
    const double combinedWallAndTalus = evaluatePolynomialSmoothMaximum(
        talusHeightCapMeters * talusRamp * talusRamp,
        talusHeightCapMeters * talusRamp + sheerShaftHeightMeters * sheerWallFraction, 4.0);
    return combinedWallAndTalus + shoulderDomeMeters * shoulderFraction * (2.0 - shoulderFraction);
}

[[nodiscard]] inline double evaluateFusedButtressBridgeMeters(double edgeDistanceMeters, double transverseLocalMeters,
                                                              double sharedHalfTransverseMeters,
                                                              double bridgeReachMeters, double cleftWidthMeters,
                                                              double selfPeakHeightMeters,
                                                              double neighborPeakHeightMeters, double massifClusterMask,
                                                              double fluteOffsetMeters) noexcept {
    const double bridgeBoxDistance = std::max(std::abs(transverseLocalMeters) - (sharedHalfTransverseMeters - 1.2),
                                              edgeDistanceMeters - bridgeReachMeters);
    const double cleftDipMeters = 8.5 * (1.0 - evaluateHermiteSmoothStep(0.0, cleftWidthMeters, edgeDistanceMeters));
    const double bridgePeakMeters = std::max(
        0.0, 0.93 * std::min(selfPeakHeightMeters, neighborPeakHeightMeters) * massifClusterMask - cleftDipMeters);
    return evaluatePillarProfileHeightMeters(bridgeBoxDistance + 0.35 * fluteOffsetMeters, bridgePeakMeters);
}

[[nodiscard]] inline JointedAreniteFaceSample evaluateJointedAreniteFace(
    double facePrimaryMeters, double faceSecondaryMeters, const core::Vector3Double& sphereSurfaceMeters,
    double massifClusterMask, double horizontalFilterWidthMeters, std::uint64_t faceSeed) noexcept {
    const double warpPrimaryMeters =
        2.3 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 180.0, faceSeed ^ 0x5741525031ULL) +
        0.75 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 74.0, faceSeed ^ 0x5741525032ULL);
    const double warpSecondaryMeters =
        2.3 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 180.0, faceSeed ^ 0x5741525033ULL) +
        0.75 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 74.0, faceSeed ^ 0x5741525034ULL);
    const double warpedPrimaryMeters = facePrimaryMeters + warpPrimaryMeters;
    const double warpedSecondaryMeters = faceSecondaryMeters + warpSecondaryMeters;

    const double halfPrimaryMeters = 0.5 * jointedArenitePrimaryJointSpacingMeters;
    const double halfSecondaryMeters = 0.5 * jointedAreniteSecondaryJointSpacingMeters;
    const std::int64_t cellIndexPrimary =
        static_cast<std::int64_t>(std::floor(warpedPrimaryMeters / jointedArenitePrimaryJointSpacingMeters));
    const std::int64_t cellIndexSecondary =
        static_cast<std::int64_t>(std::floor(warpedSecondaryMeters / jointedAreniteSecondaryJointSpacingMeters));
    const double localPrimaryMeters =
        warpedPrimaryMeters - (static_cast<double>(cellIndexPrimary) + 0.5) * jointedArenitePrimaryJointSpacingMeters;
    const double localSecondaryMeters = warpedSecondaryMeters - (static_cast<double>(cellIndexSecondary) + 0.5) *
                                                                    jointedAreniteSecondaryJointSpacingMeters;

    const JointedBlockArchetypeProperties block =
        evaluateJointedBlockProperties(cellIndexPrimary, cellIndexSecondary, faceSeed);
    const double nyquistFluting = evaluateWavelengthNyquistWeight(20.0, horizontalFilterWidthMeters);
    const double rawFluteWave =
        evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 20.0, faceSeed ^ 0x464C55544531ULL);
    const double fluteOffsetMeters = 0.65 * nyquistFluting * rawFluteWave;

    const double baseBoxDistanceMeters = evaluateRoundedRectangleSignedDistanceMeters(
        localPrimaryMeters - block.centerOffsetPrimaryMeters, localSecondaryMeters - block.centerOffsetSecondaryMeters,
        block.halfExtentPrimaryMeters, block.halfExtentSecondaryMeters, block.cornerRadiusMeters);
    const double flutedDistanceMeters =
        baseBoxDistanceMeters + fluteOffsetMeters * (1.0 - evaluateHermiteSmoothStep(1.8, 5.2, baseBoxDistanceMeters));
    double pillarHeightMeters =
        evaluatePillarProfileHeightMeters(flutedDistanceMeters, block.peakHeightMeters * massifClusterMask);

    if (block.isCathedralTower && massifClusterMask > 0.12) {
        const std::int64_t neighborPrimary = cellIndexPrimary + (localPrimaryMeters >= 0.0 ? 1 : -1);
        const JointedBlockArchetypeProperties primaryNeighbor =
            evaluateJointedBlockProperties(neighborPrimary, cellIndexSecondary, faceSeed);
        if (primaryNeighbor.isCathedralTower &&
            convertBitsToUnitDouble(hashLatticeCoordinates(std::min(cellIndexPrimary, neighborPrimary),
                                                           cellIndexSecondary, 1, faceSeed ^ 0x4655534531ULL)) < 0.38) {
            const double bridgeMeters = evaluateFusedButtressBridgeMeters(
                halfPrimaryMeters - std::abs(localPrimaryMeters), localSecondaryMeters,
                std::min(block.halfExtentSecondaryMeters, primaryNeighbor.halfExtentSecondaryMeters), 13.5, 4.8,
                block.peakHeightMeters, primaryNeighbor.peakHeightMeters, massifClusterMask, fluteOffsetMeters);
            pillarHeightMeters = evaluatePolynomialSmoothMaximum(pillarHeightMeters, bridgeMeters, 3.5);
        }
        const std::int64_t neighborSecondary = cellIndexSecondary + (localSecondaryMeters >= 0.0 ? 1 : -1);
        const JointedBlockArchetypeProperties secondaryNeighbor =
            evaluateJointedBlockProperties(cellIndexPrimary, neighborSecondary, faceSeed);
        if (secondaryNeighbor.isCathedralTower && convertBitsToUnitDouble(hashLatticeCoordinates(
                                                      cellIndexPrimary, std::min(cellIndexSecondary, neighborSecondary),
                                                      2, faceSeed ^ 0x4655534532ULL)) < 0.30) {
            const double bridgeMeters = evaluateFusedButtressBridgeMeters(
                halfSecondaryMeters - std::abs(localSecondaryMeters), localPrimaryMeters,
                std::min(block.halfExtentPrimaryMeters, secondaryNeighbor.halfExtentPrimaryMeters), 12.5, 4.6,
                block.peakHeightMeters, secondaryNeighbor.peakHeightMeters, massifClusterMask, fluteOffsetMeters);
            pillarHeightMeters = evaluatePolynomialSmoothMaximum(pillarHeightMeters, bridgeMeters, 3.5);
        }
    }

    constexpr double diagonalSpacingMeters = 224.0;
    const double diagonalCoordinateMeters = 0.7071067811865475 * (warpedPrimaryMeters + warpedSecondaryMeters);
    const std::int64_t diagonalIndex =
        static_cast<std::int64_t>(std::floor(diagonalCoordinateMeters / diagonalSpacingMeters));
    const double localDiagonalMeters =
        std::abs(diagonalCoordinateMeters - (static_cast<double>(diagonalIndex) + 0.5) * diagonalSpacingMeters);
    if (convertBitsToUnitDouble(hashLatticeCoordinates(diagonalIndex, 7, 13, faceSeed ^ 0x444941474F4E31ULL)) < 0.55) {
        pillarHeightMeters *= evaluateHermiteSmoothStep(4.5, 13.0, 0.5 * diagonalSpacingMeters - localDiagonalMeters);
    }

    const double summitPresence = evaluateHermiteSmoothStep(24.0, 52.0, pillarHeightMeters);
    pillarHeightMeters =
        std::max(0.0, pillarHeightMeters + 1.4 * nyquistFluting * summitPresence *
                                               evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 24.0,
                                                                                faceSeed ^ 0x53554D4D495431ULL));

    return JointedAreniteFaceSample{
        .pillarHeightMeters = pillarHeightMeters,
        .pillarWallMask = std::clamp(evaluateHermiteSmoothStep(6.0, 14.5, pillarHeightMeters), 0.0, 1.0),
        .pillarSummitMask = std::clamp(evaluateHermiteSmoothStep(30.0, 54.0, pillarHeightMeters) *
                                           (1.0 - evaluateHermiteSmoothStep(-5.4, -2.4, flutedDistanceMeters)),
                                       0.0, 1.0),
        .talusApronMask = std::clamp(evaluateHermiteSmoothStep(0.35, 2.4, pillarHeightMeters) *
                                         (1.0 - evaluateHermiteSmoothStep(5.5, 13.0, pillarHeightMeters)),
                                     0.0, 1.0),
        .fluteStreakPhase = std::clamp(0.5 + 0.5 * rawFluteWave, 0.0, 1.0),
        .towerToneSeed = block.toneSeed,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
