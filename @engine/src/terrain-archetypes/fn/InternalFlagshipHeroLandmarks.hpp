#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::engine::terrainArchetypes::detail {

// 90/10 sparse hero relief for folded orogenic belts: sparse (~12% of 680 m Voronoi cells) prominent asymmetric
// thrust-sheet spire/horn peaks (steep overturned scarp on one face, sweeping dipping slab back-slope on the other)
// breaking uniform ridge periodicity into sharp high-relief silhouettes (Musgrave et al. 1989; Ramsay & Huber 1987).
[[nodiscard]] inline double evaluateOrogenicHeroThrustSpireMeters(
    const core::Vector3Double& warpedSurfaceMeters, double massifSkeleton, double vigor,
    double horizontalFilterWidthMeters, const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames,
    std::uint64_t planetSeed) noexcept {
    constexpr double heroCellScaleMeters = 1'180.0;
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    // Preserve macro thrust-sheet spire silhouette cleanly across Ring 6 (384 m, 6-24 km) while smoothly converging
    // to its analytic spatial mean at Ring 7/8 (2048+ m) and making sub-wavelength rib fluting strictly zero-mean.
    const double nyquistHeroMacro = evaluateMacroSilhouetteNyquistWeight(2'400.0, safeFilterWidthMeters);
    const double ridgeNucleationMask = evaluateHermiteSmoothStep(0.32, 0.76, massifSkeleton);
    constexpr double analyticMeanSpireContributionMeters = 1.8;
    if (massifSkeleton < 0.28 || !(ridgeNucleationMask > 1.0e-4)) {
        return 0.0;
    }
    if (!(nyquistHeroMacro > 1.0e-4)) {
        return analyticMeanSpireContributionMeters * ridgeNucleationMask * vigor;
    }

    const core::Vector3Double rotatedMeters = rotatePositionIntoAxisFrame(warpedSurfaceMeters, frames[1U]);
    const double scaledX = rotatedMeters.coordinateX / heroCellScaleMeters;
    const double scaledY = rotatedMeters.coordinateY / heroCellScaleMeters;
    const double scaledZ = rotatedMeters.coordinateZ / heroCellScaleMeters;
    const std::int64_t baseX = static_cast<std::int64_t>(std::floor(scaledX));
    const std::int64_t baseY = static_cast<std::int64_t>(std::floor(scaledY));
    const std::int64_t baseZ = static_cast<std::int64_t>(std::floor(scaledZ));
    const double localX = scaledX - static_cast<double>(baseX);
    const double localY = scaledY - static_cast<double>(baseY);
    const double localZ = scaledZ - static_cast<double>(baseZ);
    const double nyquistRibFluting = evaluateWavelengthNyquistWeight(125.0, safeFilterWidthMeters);
    const double centeredRibFluting =
        nyquistRibFluting > 1.0e-4
            ? (std::abs(evaluateSmoothLatticeNoiseSigned(warpedSurfaceMeters, 125.0, planetSeed ^ 0x4845524F464CULL)) -
               0.35)
            : 0.0;
    const double couloirRibFluting = 0.896 + 0.16 * nyquistRibFluting * centeredRibFluting;
    const double nyquistAreteCrease = evaluateWavelengthNyquistWeight(280.0, safeFilterWidthMeters);

    const std::uint64_t heroSeed = planetSeed ^ 0x4845524F53504952ULL;
    double maximumSpireReliefMeters = 0.0;

    for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
            for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                const std::uint64_t cellHash =
                    hashLatticeCoordinates(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, heroSeed);
                // 90/10 sparsity: only ~9% of 1.18 km cells nucleate a towering asymmetric thrust-sheet horn massif.
                if (convertBitsToUnitDouble(cellHash) > 0.09) {
                    continue;
                }
                const std::uint64_t jitterHashY = mixSplitMix64Bits(cellHash ^ 0x517CC1B727220A95ULL);
                const std::uint64_t jitterHashZ = mixSplitMix64Bits(jitterHashY ^ 0x2545F4914F6CDD1DULL);
                const std::uint64_t heightHash = mixSplitMix64Bits(jitterHashZ ^ 0x9E3779B97F4A7C15ULL);

                const double deltaX =
                    static_cast<double>(offsetX) + 0.20 + 0.60 * convertBitsToUnitDouble(cellHash) - localX;
                const double deltaY =
                    static_cast<double>(offsetY) + 0.20 + 0.60 * convertBitsToUnitDouble(jitterHashY) - localY;
                const double deltaZ =
                    static_cast<double>(offsetZ) + 0.20 + 0.60 * convertBitsToUnitDouble(jitterHashZ) - localZ;

                // Asymmetric thrust-slab cross-section with serrated pyramidal ridge arêtes (zero smooth cones).
                const double asymmetricX = deltaX < 0.0 ? (deltaX * 2.15) : (deltaX * 0.80);
                const double facetedDistance =
                    std::sqrt(asymmetricX * asymmetricX + 1.20 * deltaY * deltaY + 1.20 * deltaZ * deltaZ) -
                    0.06 * nyquistAreteCrease * std::min(std::abs(asymmetricX), std::abs(deltaY));
                constexpr double supportRadius = 0.72;
                if (facetedDistance >= supportRadius) {
                    continue;
                }
                const double normalizedRadius = std::max(0.0, facetedDistance) / supportRadius;
                const double radialDecay = 1.0 - normalizedRadius;
                const double sharpSpireEnvelope =
                    radialDecay * radialDecay * (0.38 + 0.62 * radialDecay) * couloirRibFluting;
                const double peakAmplitudeMeters = 220.0 + 180.0 * convertBitsToUnitDouble(heightHash);
                maximumSpireReliefMeters = std::max(maximumSpireReliefMeters, peakAmplitudeMeters * sharpSpireEnvelope);
            }
        }
    }

    const double resolvedSpireMeters =
        std::lerp(analyticMeanSpireContributionMeters, maximumSpireReliefMeters, nyquistHeroMacro);
    return resolvedSpireMeters * ridgeNucleationMask * vigor;
}

// 90/10 Hero Landmark rule for stratified incised plateaus: rare (~11% of 740 m cells) standalone flat-topped mesas
// and isolated stair-stepped erosional buttes rising cleanly out of upper rim plateaus and broad bench terraces while
// keeping the incised axial fluid channel strictly clear.
[[nodiscard]] inline double evaluateStratifiedHeroMesaReliefMeters(const core::Vector3Double& sphereSurfaceMeters,
                                                                   double flutedWallCoordinate,
                                                                   double trunkWallCoordinate, double vigor,
                                                                   double horizontalFilterWidthMeters,
                                                                   std::uint64_t planetSeed) noexcept {
    constexpr double mesaCellScaleMeters = 740.0;
    const double safeFilterWidthMeters = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    // Keep hero mesa macro silhouettes fully preserved across Ring 6 (384 m) instead of collapsing 80% at 6 km;
    // soften cliff edges over filter width and smoothly converge to the analytic spatial mean only past Ring 6.
    const double nyquistMesaMacro = evaluateMacroSilhouetteNyquistWeight(1'800.0, safeFilterWidthMeters);
    if (trunkWallCoordinate < 0.14) {
        return 0.0;
    }

    // Allow standalone mesas on the flat upper plateau (u > 0.85) AND isolated erosional outliers on the wide mid/basal
    // bench terraces (u in [0.18, 0.48]), strictly clear of the axial fluid channel (trunkWall >= 0.16).
    const double upperPlateauZone = evaluateHermiteSmoothStep(0.85, 0.94, flutedWallCoordinate);
    const double lowerTerraceButteZone = evaluateHermiteSmoothStep(0.16, 0.24, flutedWallCoordinate) *
                                         (1.0 - evaluateHermiteSmoothStep(0.40, 0.50, flutedWallCoordinate)) *
                                         evaluateHermiteSmoothStep(0.14, 0.22, trunkWallCoordinate);
    const double validMesaPlacementMask = std::max(upperPlateauZone, 0.92 * lowerTerraceButteZone);
    if (!(validMesaPlacementMask > 1.0e-4)) {
        return 0.0;
    }
    constexpr double analyticMeanMesaContributionMeters = 1.6;
    if (!(nyquistMesaMacro > 1.0e-4)) {
        return analyticMeanMesaContributionMeters * validMesaPlacementMask * vigor;
    }

    const auto& rotationBasis = buildGlobalSeededRotationBasis(planetSeed ^ 0x4D45534142415331ULL);
    // Strong organic 2-octave coordinate warp with Nyquist-gated zero-mean sub-wavelength detail.
    const double nyquistSecondaryWarp = evaluateWavelengthNyquistWeight(92.0, safeFilterWidthMeters);
    const double warpPrimary =
        115.0 * evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 260.0, planetSeed ^ 0x4D455341575231ULL);
    const double warpSecondary =
        nyquistSecondaryWarp > 1.0e-4
            ? 42.0 * nyquistSecondaryWarp *
                  evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 92.0, planetSeed ^ 0x4D455341575232ULL)
            : 0.0;
    const double coordinateX = core::computeDotProduct(sphereSurfaceMeters, rotationBasis[0U]) + warpPrimary;
    const double coordinateY =
        core::computeDotProduct(sphereSurfaceMeters, rotationBasis[1U]) - 0.75 * warpPrimary + warpSecondary;
    const double coordinateZ = core::computeDotProduct(sphereSurfaceMeters, rotationBasis[2U]) + warpSecondary;

    const double scaledX = coordinateX / mesaCellScaleMeters;
    const double scaledY = coordinateY / mesaCellScaleMeters;
    const double scaledZ = coordinateZ / mesaCellScaleMeters;
    const std::int64_t baseX = static_cast<std::int64_t>(std::floor(scaledX));
    const std::int64_t baseY = static_cast<std::int64_t>(std::floor(scaledY));
    const std::int64_t baseZ = static_cast<std::int64_t>(std::floor(scaledZ));
    const double localX = scaledX - static_cast<double>(baseX);
    const double localY = scaledY - static_cast<double>(baseY);
    const double localZ = scaledZ - static_cast<double>(baseZ);

    const double nyquistScallopPrimary = evaluateWavelengthNyquistWeight(88.0, safeFilterWidthMeters);
    const double nyquistScallopSecondary = evaluateWavelengthNyquistWeight(34.0, safeFilterWidthMeters);
    const double wallScallop =
        (nyquistScallopPrimary > 1.0e-4
             ? 0.055 * nyquistScallopPrimary *
                   evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 88.0, planetSeed ^ 0x4D455341534331ULL)
             : 0.0) +
        (nyquistScallopSecondary > 1.0e-4
             ? 0.028 * nyquistScallopSecondary *
                   evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 34.0, planetSeed ^ 0x4D455341534332ULL)
             : 0.0);
    const double filterCellTransition = std::min(0.22, 0.30 * (safeFilterWidthMeters / mesaCellScaleMeters));
    const std::uint64_t mesaSeed = planetSeed ^ 0x4D4553414845524FULL;
    double maximumMesaElevationMeters = 0.0;

    for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
            for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                const std::uint64_t cellHash =
                    hashLatticeCoordinates(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, mesaSeed);
                // 90/10 rarity: ~10% of cells preserve an isolated angular flat-topped erosional mesa or butte outlier.
                if (convertBitsToUnitDouble(cellHash) > 0.10) {
                    continue;
                }
                const std::uint64_t jitterHashY = mixSplitMix64Bits(cellHash ^ 0x517CC1B727220A95ULL);
                const std::uint64_t jitterHashZ = mixSplitMix64Bits(jitterHashY ^ 0x2545F4914F6CDD1DULL);
                const std::uint64_t sizeHash = mixSplitMix64Bits(jitterHashZ ^ 0x9E3779B97F4A7C15ULL);

                const double deltaX =
                    static_cast<double>(offsetX) + 0.22 + 0.56 * convertBitsToUnitDouble(cellHash) - localX;
                const double deltaY =
                    static_cast<double>(offsetY) + 0.22 + 0.56 * convertBitsToUnitDouble(jitterHashY) - localY;
                const double deltaZ =
                    static_cast<double>(offsetZ) + 0.22 + 0.56 * convertBitsToUnitDouble(jitterHashZ) - localZ;

                const double aspectStretch = 0.65 + 0.70 * convertBitsToUnitDouble(sizeHash);
                const double euclideanRadius =
                    std::sqrt((deltaX * deltaX) * aspectStretch + deltaY * deltaY + deltaZ * deltaZ);
                const double facetedBoxRadius =
                    std::max({std::abs(deltaX) * std::sqrt(aspectStretch), std::abs(deltaY), std::abs(deltaZ)});
                const double radius = 0.55 * euclideanRadius + 0.45 * facetedBoxRadius + wallScallop;
                const double capRadius = 0.09 + 0.07 * convertBitsToUnitDouble(sizeHash);
                const double effectiveBaseRadius = std::min(capRadius + 0.11 + filterCellTransition, 0.72);
                if (radius >= effectiveBaseRadius) {
                    continue;
                }

                // Steep flat-topped erosional outlier: narrow talus skirt -> sheer stepped caprock cliff -> flat crown.
                const double apronProfile =
                    1.0 - evaluateHermiteSmoothStep(capRadius + 0.015, effectiveBaseRadius, radius);
                const double cliffProfile =
                    1.0 - evaluateHermiteSmoothStep(std::max(0.0, capRadius - 0.012 - 0.5 * filterCellTransition),
                                                    capRadius + 0.022 + 0.5 * filterCellTransition, radius);
                const double mesaProfile = 0.30 * apronProfile + 0.70 * cliffProfile;
                const double mesaHeightMeters =
                    (upperPlateauZone > 0.5 ? 64.0 : 92.0) + 52.0 * convertBitsToUnitDouble(jitterHashZ);
                maximumMesaElevationMeters = std::max(maximumMesaElevationMeters, mesaHeightMeters * mesaProfile);
            }
        }
    }

    const double resolvedMesaMeters =
        std::lerp(analyticMeanMesaContributionMeters, maximumMesaElevationMeters, nyquistMesaMacro);
    return resolvedMesaMeters * validMesaPlacementMask * vigor;
}

} // namespace derivean::engine::terrainArchetypes::detail
