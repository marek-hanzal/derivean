#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteCrowns.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::engine::terrainArchetypes::detail {

inline constexpr double jointedArenitePolygonalCellSpacingMeters = 74.0;
inline constexpr double jointedAreniteChasmFloorBaselineMeters = 8.0;

struct JointedAreniteFaceSample {
    double pillarHeightMeters = 0.0;
    double pillarWallMask = 0.0;
    double pillarSummitMask = 0.0;
    double talusApronMask = 0.0;
    double fluteStreakPhase = 0.5;
    double towerToneSeed = 0.5;
};

struct JointedVoronoiCellCandidate {
    std::int64_t cellIndexPrimary = 0;
    std::int64_t cellIndexSecondary = 0;
    double deltaPrimaryMeters = 0.0;
    double deltaSecondaryMeters = 0.0;
    double squaredDistanceMeters = std::numeric_limits<double>::infinity();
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

[[nodiscard]] inline double computeSymmetricEdgeFusionRoll(std::int64_t firstPrimary, std::int64_t firstSecondary,
                                                           std::int64_t secondPrimary, std::int64_t secondSecondary,
                                                           std::uint64_t faceSeed) noexcept {
    const bool swapOrder =
        secondPrimary < firstPrimary || (secondPrimary == firstPrimary && secondSecondary < firstSecondary);
    const std::int64_t orderedFirstPrimary = swapOrder ? secondPrimary : firstPrimary;
    const std::int64_t orderedFirstSecondary = swapOrder ? secondSecondary : firstSecondary;
    const std::int64_t orderedSecondPrimary = swapOrder ? firstPrimary : secondPrimary;
    const std::int64_t orderedSecondSecondary = swapOrder ? firstSecondary : secondSecondary;
    const std::uint64_t pairHashFirst =
        hashLatticeCoordinates(orderedFirstPrimary, orderedFirstSecondary, 11, faceSeed ^ 0x4655534531ULL);
    const std::uint64_t pairHashSecond =
        hashLatticeCoordinates(orderedSecondPrimary, orderedSecondSecondary, 29, faceSeed ^ 0x4655534532ULL);
    return convertBitsToUnitDouble(mixSplitMix64Bits(pairHashFirst ^ (pairHashSecond << 1U)));
}

[[nodiscard]] inline double resolveEffectiveTowerClusterScale(const JointedBlockArchetypeProperties& block,
                                                              double massifClusterMask,
                                                              double clearingLandmarkMask) noexcept {
    if (block.isHeroSpire && block.clearingPresenceRoll < 0.40) {
        return std::max(massifClusterMask, 0.94 * clearingLandmarkMask);
    }
    if (block.isClearingOutcrop && block.clearingPresenceRoll < 0.20) {
        return std::max(massifClusterMask, 0.85 * clearingLandmarkMask);
    }
    return massifClusterMask;
}

// Evaluates one planet-fixed projection face as an organic 2-octave domain-warped oblique Voronoi polygonal rock-block
// network (64 deg conjugate lattice rotated 23 deg off face axes -> zero Manhattan grid corridors!) with coalesced
// multi-tower buttress bridges, varied eroded sandstone crowns, and isolated clearing spires.
[[nodiscard]] inline JointedAreniteFaceSample evaluateJointedAreniteFace(
    double facePrimaryMeters, double faceSecondaryMeters, const core::Vector3Double& sphereSurfaceMeters,
    double massifClusterMask, double clearingLandmarkMask, double horizontalFilterWidthMeters,
    std::uint64_t faceSeed) noexcept {
    // 1. Strong 2-octave macro domain warp (~28..38 m lateral meander, Jacobian shear < 0.35 -> strictly invertible).
    const double warpPrimaryMeters =
        28.0 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 235.0, faceSeed ^ 0x5741525031ULL) +
        9.5 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 88.0, faceSeed ^ 0x5741525032ULL);
    const double warpSecondaryMeters =
        28.0 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 235.0, faceSeed ^ 0x5741525033ULL) +
        9.5 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 88.0, faceSeed ^ 0x5741525034ULL);
    const double warpedPrimaryMeters = facePrimaryMeters + warpPrimaryMeters;
    const double warpedSecondaryMeters = faceSecondaryMeters + warpSecondaryMeters;

    // 2. Rotate off projection axes (23 deg) and project onto a 64 deg oblique conjugate lattice in physical meters.
    constexpr double cosineFaceRotation = 0.9205048534524404; // cos(23 deg)
    constexpr double sineFaceRotation = 0.3907311284892737;   // sin(23 deg)
    constexpr double cosineObliqueAngle = 0.4383711467890774; // cos(64 deg)
    constexpr double sineObliqueAngle = 0.8987940462991670;   // sin(64 deg)
    constexpr double cellSpacingMeters = jointedArenitePolygonalCellSpacingMeters;

    const double rotatedPrimaryMeters =
        cosineFaceRotation * warpedPrimaryMeters - sineFaceRotation * warpedSecondaryMeters;
    const double rotatedSecondaryMeters =
        sineFaceRotation * warpedPrimaryMeters + cosineFaceRotation * warpedSecondaryMeters;
    const double queryLatticeSecondary = rotatedSecondaryMeters / (cellSpacingMeters * sineObliqueAngle);
    const double queryLatticePrimary =
        (rotatedPrimaryMeters - queryLatticeSecondary * cellSpacingMeters * cosineObliqueAngle) / cellSpacingMeters;
    const std::int64_t baseLatticePrimary = static_cast<std::int64_t>(std::floor(queryLatticePrimary));
    const std::int64_t baseLatticeSecondary = static_cast<std::int64_t>(std::floor(queryLatticeSecondary));

    std::array<JointedVoronoiCellCandidate, 9U> candidates{};
    std::size_t nearestIndex = 0U;
    double nearestSquaredDistanceMeters = std::numeric_limits<double>::infinity();
    std::size_t writeIndex = 0U;
    for (std::int64_t stepSecondary = -1; stepSecondary <= 1; ++stepSecondary) {
        for (std::int64_t stepPrimary = -1; stepPrimary <= 1; ++stepPrimary) {
            const std::int64_t candidatePrimary = baseLatticePrimary + stepPrimary;
            const std::int64_t candidateSecondary = baseLatticeSecondary + stepSecondary;
            const std::uint64_t seedHashPrimary =
                hashLatticeCoordinates(candidatePrimary, candidateSecondary, 3, faceSeed ^ 0x564F524F4E31ULL);
            const std::uint64_t seedHashSecondary = mixSplitMix64Bits(seedHashPrimary ^ 0x517CC1B727220A95ULL);
            const double seedLatticePrimary =
                static_cast<double>(candidatePrimary) + 0.16 + 0.68 * convertBitsToUnitDouble(seedHashPrimary);
            const double seedLatticeSecondary =
                static_cast<double>(candidateSecondary) + 0.16 + 0.68 * convertBitsToUnitDouble(seedHashSecondary);
            const double seedPhysicalPrimaryMeters =
                cellSpacingMeters * (seedLatticePrimary + cosineObliqueAngle * seedLatticeSecondary);
            const double seedPhysicalSecondaryMeters = cellSpacingMeters * (sineObliqueAngle * seedLatticeSecondary);
            const double deltaPrimaryMeters = seedPhysicalPrimaryMeters - rotatedPrimaryMeters;
            const double deltaSecondaryMeters = seedPhysicalSecondaryMeters - rotatedSecondaryMeters;
            const double squaredDistanceMeters =
                deltaPrimaryMeters * deltaPrimaryMeters + deltaSecondaryMeters * deltaSecondaryMeters;

            candidates[writeIndex] = JointedVoronoiCellCandidate{
                .cellIndexPrimary = candidatePrimary,
                .cellIndexSecondary = candidateSecondary,
                .deltaPrimaryMeters = deltaPrimaryMeters,
                .deltaSecondaryMeters = deltaSecondaryMeters,
                .squaredDistanceMeters = squaredDistanceMeters,
            };
            if (squaredDistanceMeters < nearestSquaredDistanceMeters) {
                nearestSquaredDistanceMeters = squaredDistanceMeters;
                nearestIndex = writeIndex;
            }
            ++writeIndex;
        }
    }

    // 3. Exact perpendicular Voronoi bisector distances for rain-rounded polygonal walls & triple-junction clearance.
    const JointedVoronoiCellCandidate& nearestCell = candidates[nearestIndex];
    double smallestEdgeDistanceMeters = std::numeric_limits<double>::infinity();
    double secondSmallestEdgeDistanceMeters = std::numeric_limits<double>::infinity();
    double smoothPolygonWallDistanceMeters = std::numeric_limits<double>::infinity();
    std::size_t closestNeighborIndex = 9U;
    for (std::size_t neighborIndex = 0U; neighborIndex < 9U; ++neighborIndex) {
        if (neighborIndex == nearestIndex) {
            continue;
        }
        const JointedVoronoiCellCandidate& neighborCell = candidates[neighborIndex];
        const double separationPrimaryMeters = neighborCell.deltaPrimaryMeters - nearestCell.deltaPrimaryMeters;
        const double separationSecondaryMeters = neighborCell.deltaSecondaryMeters - nearestCell.deltaSecondaryMeters;
        const double separationLengthMeters = std::hypot(separationPrimaryMeters, separationSecondaryMeters);
        if (!(separationLengthMeters > 1.0e-6)) {
            continue;
        }
        const double midpointPrimaryMeters = 0.5 * (nearestCell.deltaPrimaryMeters + neighborCell.deltaPrimaryMeters);
        const double midpointSecondaryMeters =
            0.5 * (nearestCell.deltaSecondaryMeters + neighborCell.deltaSecondaryMeters);
        const double bisectorDistanceMeters =
            (midpointPrimaryMeters * separationPrimaryMeters + midpointSecondaryMeters * separationSecondaryMeters) /
            separationLengthMeters;
        if (bisectorDistanceMeters < smallestEdgeDistanceMeters) {
            secondSmallestEdgeDistanceMeters = smallestEdgeDistanceMeters;
            smallestEdgeDistanceMeters = bisectorDistanceMeters;
            closestNeighborIndex = neighborIndex;
        } else if (bisectorDistanceMeters < secondSmallestEdgeDistanceMeters) {
            secondSmallestEdgeDistanceMeters = bisectorDistanceMeters;
        }
        smoothPolygonWallDistanceMeters =
            smoothPolygonWallDistanceMeters > 1.0e5
                ? bisectorDistanceMeters
                : evaluatePolynomialSmoothMinimum(smoothPolygonWallDistanceMeters, bisectorDistanceMeters, 2.8);
    }

    const JointedBlockArchetypeProperties block =
        evaluateJointedBlockProperties(nearestCell.cellIndexPrimary, nearestCell.cellIndexSecondary, faceSeed);
    const double effectiveClusterMask =
        resolveEffectiveTowerClusterScale(block, massifClusterMask, clearingLandmarkMask);

    const double nyquistFluting = evaluateWavelengthNyquistWeight(20.0, horizontalFilterWidthMeters);
    const double rawFluteWave =
        evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 20.0, faceSeed ^ 0x464C55544531ULL);
    const double fluteOffsetMeters = 0.85 * nyquistFluting * rawFluteWave;
    const double inwardWallMeters = smoothPolygonWallDistanceMeters - block.chasmHalfWidthMeters + fluteOffsetMeters;
    const double effectivePeakHeightMeters = block.peakHeightMeters * effectiveClusterMask;

    const JointedAreniteCrownSample crownSample = evaluateJointedTowerProfileAndCrown(
        inwardWallMeters, -nearestCell.deltaPrimaryMeters, -nearestCell.deltaSecondaryMeters, effectivePeakHeightMeters,
        block, sphereSurfaceMeters, nyquistFluting, faceSeed);
    double pillarHeightMeters = crownSample.totalHeightMeters;
    double shelteredSummitMask = crownSample.shelteredFlatSummitMask;

    // 4. Symmetric C1-continuous coalesced sandstone buttress bridges fusing neighboring massif polygons while keeping
    //    every triple-junction chasm intersection cleanly open.
    if (block.isCathedralMassif && massifClusterMask > 0.22 && closestNeighborIndex < 9U &&
        smallestEdgeDistanceMeters < 18.0 && secondSmallestEdgeDistanceMeters > 7.0) {
        const JointedVoronoiCellCandidate& closestNeighbor = candidates[closestNeighborIndex];
        const JointedBlockArchetypeProperties neighborBlock = evaluateJointedBlockProperties(
            closestNeighbor.cellIndexPrimary, closestNeighbor.cellIndexSecondary, faceSeed);
        const double edgeFusionRoll = computeSymmetricEdgeFusionRoll(
            nearestCell.cellIndexPrimary, nearestCell.cellIndexSecondary, closestNeighbor.cellIndexPrimary,
            closestNeighbor.cellIndexSecondary, faceSeed);
        if (neighborBlock.isCathedralMassif && edgeFusionRoll < 0.46) {
            const double cornerClearanceMask =
                evaluateHermiteSmoothStep(8.2, 17.5, secondSmallestEdgeDistanceMeters + 0.40 * fluteOffsetMeters);
            const double bridgeSpanMask = 1.0 - evaluateHermiteSmoothStep(9.5, 17.5, smallestEdgeDistanceMeters);
            const double cleftDipMeters =
                10.5 * (1.0 - evaluateHermiteSmoothStep(0.0, 5.8, smallestEdgeDistanceMeters));
            const double sharedBridgePeakMeters = std::max(
                0.0, 0.86 * std::min(block.peakHeightMeters, neighborBlock.peakHeightMeters) * massifClusterMask -
                         cleftDipMeters);
            const double bridgeHeightMeters = sharedBridgePeakMeters * cornerClearanceMask * bridgeSpanMask;
            if (bridgeHeightMeters > 1.0e-4) {
                const double blendRadiusMeters =
                    4.2 * evaluateHermiteSmoothStep(0.0, 8.0, std::max(pillarHeightMeters, bridgeHeightMeters));
                pillarHeightMeters =
                    evaluatePolynomialSmoothMaximum(pillarHeightMeters, bridgeHeightMeters, blendRadiusMeters);
                shelteredSummitMask *= 1.0 - evaluateHermiteSmoothStep(18.0, 36.0, bridgeHeightMeters);
            }
        }
    }

    return JointedAreniteFaceSample{
        .pillarHeightMeters = pillarHeightMeters,
        .pillarWallMask = std::clamp(evaluateHermiteSmoothStep(6.0, 14.5, pillarHeightMeters), 0.0, 1.0),
        .pillarSummitMask = std::clamp(shelteredSummitMask, 0.0, 1.0),
        .talusApronMask = std::clamp(evaluateHermiteSmoothStep(0.35, 2.4, pillarHeightMeters) *
                                         (1.0 - evaluateHermiteSmoothStep(5.5, 13.0, pillarHeightMeters)),
                                     0.0, 1.0),
        .fluteStreakPhase = std::clamp(0.5 + 0.5 * rawFluteWave, 0.0, 1.0),
        .towerToneSeed = block.toneSeed,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
