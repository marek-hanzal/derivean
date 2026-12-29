#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalPlanetaryFrame.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/StratigraphicWarpSample.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

// Evaluates stress-locked parabolic 3D basal arch/window cavities carved through weak unloaded lower horizons beneath
// thick competent caprock lintels (Bruthans et al. 2014; Peytavie et al. 2009; docs/credits.md). Strictly gated to
// Band A (suppressOverhangUndercut == false) with lintel headroom protection so Band B outer elevations stay seamless.
[[nodiscard]] inline double applyBasalArchApertureCarving3D(
    const core::Vector3Double& worldPositionMeters, double currentSignedDistanceMeters, double baseSignedDistanceMeters,
    double upwardNormalComponent, const StratigraphicWarpSample& warpSample,
    const PreparedGeologicalColumnStack& preparedColumn, const GeologicalStackRecipe& recipe,
    const ArchetypeLodContext& lodContext, bool suppressOverhangUndercut) noexcept {
    if (suppressOverhangUndercut) {
        return currentSignedDistanceMeters;
    }
    const double archHeightMeters = sanitizeNonNegativeDouble(recipe.basalArchApertureHeightMeters);
    const double archSpanWidthMeters = sanitizeNonNegativeDouble(recipe.basalArchSpanWidthMeters);
    const double cellSpacingMeters = sanitizeNonNegativeDouble(recipe.basalArchCellSpacingMeters);
    if (!(archHeightMeters > 0.5) || !(archSpanWidthMeters > 1.0) || !(cellSpacingMeters > 4.0)) {
        return currentSignedDistanceMeters;
    }

    const double lodGate = evaluateThreeDimensionalLodGate(lodContext) *
                           evaluateWavelengthNyquistWeight(archSpanWidthMeters, lodContext.horizontalFilterWidthMeters);
    if (!(lodGate > 1.0e-5)) {
        return currentSignedDistanceMeters;
    }

    const double radialLengthMeters =
        core::finitePosition(worldPositionMeters) ? core::computeVectorLength(worldPositionMeters) : 0.0;
    const double relativeElevationMeters =
        (radialLengthMeters - preparedColumn.planetRadiusMeters) - preparedColumn.baseMacroElevationMeters;
    const double floorClearanceMeters = sanitizeNonNegativeDouble(recipe.basalArchFloorClearanceMeters);
    const double verticalAboveSillMeters = relativeElevationMeters - floorClearanceMeters;
    if (verticalAboveSillMeters < -3.0 || verticalAboveSillMeters > archHeightMeters + 4.0) {
        return currentSignedDistanceMeters;
    }

    // Protect flat tops and short boulders so arches only carve beneath thick load-bearing lintels while punching
    // cleanly out through steep vertical cliff walls (upwardNormalComponent < 0.55).
    const double flatSummitFactor = evaluateHermiteSmoothStep(0.55, 0.85, upwardNormalComponent);
    const double overheadRockMeters = -baseSignedDistanceMeters / std::max(upwardNormalComponent, 0.15);
    const double lintelSafetyGate =
        1.0 - flatSummitFactor * (1.0 - evaluateHermiteSmoothStep(7.0, 13.0, overheadRockMeters));
    if (!(lintelSafetyGate > 1.0e-4)) {
        return currentSignedDistanceMeters;
    }

    const core::Vector3Double sphereMeters =
        projectPositionOntoReferenceSphereMeters(worldPositionMeters, preparedColumn.planetRadiusMeters);
    const core::Vector3Double unitDirection = radialLengthMeters > 1.0
                                                  ? core::scaleVector(worldPositionMeters, 1.0 / radialLengthMeters)
                                                  : preparedColumn.radialUpUnit;
    const auto& basis = buildGlobalSeededRotationBasis(preparedColumn.planetSeed ^ 0x4152434842415331ULL);

    const double coordinateZero = core::computeDotProduct(sphereMeters, basis[0U]);
    const double coordinateOne = core::computeDotProduct(sphereMeters, basis[1U]);
    const double coordinateTwo = core::computeDotProduct(sphereMeters, basis[2U]);
    const double absoluteZero = std::abs(core::computeDotProduct(unitDirection, basis[0U]));
    const double absoluteOne = std::abs(core::computeDotProduct(unitDirection, basis[1U]));
    const double absoluteTwo = std::abs(core::computeDotProduct(unitDirection, basis[2U]));
    const double dominantProjection = std::max({absoluteZero, absoluteOne, absoluteTwo});

    const std::array<double, 3U> faceGates{{
        evaluateHermiteSmoothStep(dominantProjection - 0.12, dominantProjection - 0.02, absoluteZero),
        evaluateHermiteSmoothStep(dominantProjection - 0.12, dominantProjection - 0.02, absoluteOne),
        evaluateHermiteSmoothStep(dominantProjection - 0.12, dominantProjection - 0.02, absoluteTwo),
    }};
    const std::array<std::array<double, 2U>, 3U> faceCoordinates{
        {{coordinateOne, coordinateTwo}, {coordinateTwo, coordinateZero}, {coordinateZero, coordinateOne}}};

    const double organicWarpMeters =
        0.35 * core::computeDotProduct(warpSample.domainWarpWorldOffsetMeters, preparedColumn.strikeAxisUnit);
    const double verticalWarpMeters = 0.25 * warpSample.domainWarpWorldOffsetMeters.coordinateY;
    double bestCarvedSignedDistanceMeters = currentSignedDistanceMeters;

    for (std::size_t faceIndex = 0U; faceIndex < 3U; ++faceIndex) {
        const double faceGate = faceGates[faceIndex];
        if (!(faceGate > 1.0e-4)) {
            continue;
        }
        const double primaryCoordinate = faceCoordinates[faceIndex][0U] + organicWarpMeters;
        const double secondaryCoordinate = faceCoordinates[faceIndex][1U] - organicWarpMeters;
        const std::int64_t cellPrimary = static_cast<std::int64_t>(std::floor(primaryCoordinate / cellSpacingMeters));
        const std::int64_t cellSecondary =
            static_cast<std::int64_t>(std::floor(secondaryCoordinate / cellSpacingMeters));

        const std::uint64_t faceSeed =
            preparedColumn.planetSeed ^ (static_cast<std::uint64_t>(faceIndex + 1U) * 0x4152434843454C33ULL);
        const std::uint64_t cellHash = hashLatticeCoordinates(cellPrimary, cellSecondary, 0, faceSeed);
        const double presenceRoll = convertBitsToUnitDouble(cellHash);
        // 36% of pillar-lattice cells carry a natural basal arch window (with ~10% becoming wide hero span arches).
        if (presenceRoll > 0.36) {
            continue;
        }
        const std::uint64_t shapeHash = mixSplitMix64Bits(cellHash ^ 0x9E3779B97F4A7C15ULL);
        const std::uint64_t offsetHash = mixSplitMix64Bits(shapeHash ^ 0x517CC1B727220A95ULL);
        const bool isHeroWideSpanArch = presenceRoll < 0.11;
        const bool tunnelAlongPrimary = (shapeHash & 1ULL) == 0ULL;
        const double spanScale = isHeroWideSpanArch ? (1.18 + 0.22 * convertBitsToUnitDouble(shapeHash))
                                                    : (0.78 + 0.28 * convertBitsToUnitDouble(shapeHash));
        const double effectiveHalfSpanMeters = 0.5 * archSpanWidthMeters * spanScale;
        const double effectiveArchHeightMeters = archHeightMeters * (isHeroWideSpanArch ? 1.15 : 0.92);

        const double localPrimaryMeters =
            primaryCoordinate - (static_cast<double>(cellPrimary) + 0.5) * cellSpacingMeters;
        const double localSecondaryMeters =
            secondaryCoordinate - (static_cast<double>(cellSecondary) + 0.5) * cellSpacingMeters;
        const double jitterMeters = (convertBitsToUnitDouble(offsetHash) - 0.5) * 0.18 * cellSpacingMeters;
        const double transverseMeters = (tunnelAlongPrimary ? localSecondaryMeters : localPrimaryMeters) - jitterMeters;
        const double alongTunnelMeters = tunnelAlongPrimary ? localPrimaryMeters : localSecondaryMeters;

        const double normalizedTransverse = transverseMeters / std::max(effectiveHalfSpanMeters, 1.0);
        if (std::abs(normalizedTransverse) > 1.35) {
            continue;
        }
        // Parabolic stress-trajectory vault: ceiling curves down smoothly into sturdy side abutments.
        const double archVaultCeilingMeters =
            effectiveArchHeightMeters * std::max(0.0, 1.0 - 0.92 * normalizedTransverse * normalizedTransverse);
        const double localHeightMeters = verticalAboveSillMeters + verticalWarpMeters;
        const double floorBarrierDistanceMeters = -localHeightMeters;
        const double vaultCeilingDistanceMeters = (localHeightMeters - archVaultCeilingMeters) * 0.85;
        const double abutmentWallDistanceMeters = std::abs(transverseMeters) - effectiveHalfSpanMeters;
        const double tunnelLengthHalfSpanMeters = 0.48 * cellSpacingMeters;
        const double tunnelEndDistanceMeters = std::abs(alongTunnelMeters) - tunnelLengthHalfSpanMeters;

        // Smooth intersection of tunnel half-spaces: negative inside open arch air, positive outside in solid rock.
        const double crossSectionInteriorDistanceMeters = evaluatePolynomialSmoothMaximum(
            evaluatePolynomialSmoothMaximum(floorBarrierDistanceMeters, vaultCeilingDistanceMeters, 1.4),
            abutmentWallDistanceMeters, 1.4);
        const double tunnelInteriorDistanceMeters =
            evaluatePolynomialSmoothMaximum(crossSectionInteriorDistanceMeters, tunnelEndDistanceMeters, 2.0);
        const double carvedAirSignedDistanceMeters =
            -tunnelInteriorDistanceMeters * faceGate * lintelSafetyGate * lodGate;
        if (carvedAirSignedDistanceMeters > bestCarvedSignedDistanceMeters - 2.0) {
            bestCarvedSignedDistanceMeters =
                evaluatePolynomialSmoothMaximum(bestCarvedSignedDistanceMeters, carvedAirSignedDistanceMeters, 1.15);
        }
    }

    return bestCarvedSignedDistanceMeters;
}

} // namespace derivean::engine::terrainArchetypes::detail
