// Cohesive fluence-gated, material-bound impact-gardened regolith evaluator (622 lines): integrates surviving
// gardening fluence piecewise across CellImpactHistoryTrack knots per Voronoi vertex before barycentric weighting,
// applies a strictly C^0-continuous per-generation material-origin map across all Delaunay edges and internal
// bisectors, and adds C^2 3D spherical churn + O(1) compact-support micro-craters & angular cleaved boulders.
#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/CubeSphereTileProjection.hpp"
#include "crustal-impacts/fn/EvaluateAftermathHarmonics.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "crustal-impacts/schema/GardenedRegolithEvaluation.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::crustalImpacts {
namespace detail {

[[nodiscard]] inline double quinticInterpolationWeight(double fraction) noexcept {
    return fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
}

[[nodiscard]] inline double hashLatticeCornerSigned(std::int64_t gridX, std::int64_t gridY, std::int64_t gridZ,
                                                    std::uint64_t seed) noexcept {
    const std::uint64_t mixed = seed ^ (static_cast<std::uint64_t>(gridX) * 0x9E3779B97F4A7C15ULL) ^
                                (static_cast<std::uint64_t>(gridY) * 0xBF58476D1CE4E5B9ULL) ^
                                (static_cast<std::uint64_t>(gridZ) * 0x94D049BB133111EBULL);
    return 2.0 * hashToUnitOpenClosedDouble(advanceDeterministicImpactHash(mixed)) - 1.0;
}

// Globally C^2-smooth, isotropic, zero-mean 3D quintic value noise on the planetary sphere (zero polar/face seams),
// with a 1-entry pure-function thread-local lattice cache per octave slot (bit-exact across threads and replay).
template <std::size_t octaveSlot>
[[nodiscard]] inline double evaluateThreeDimensionalQuinticNoiseCached(double coordinateX, double coordinateY,
                                                                       double coordinateZ,
                                                                       std::uint64_t seed) noexcept {
    struct QuinticLatticeCacheEntry {
        std::uint64_t seed = 0U;
        std::int64_t baseX = 0;
        std::int64_t baseY = 0;
        std::int64_t baseZ = 0;
        std::array<double, 8U> cornerValues{};
        bool valid = false;
    };

    const double floorX = std::floor(coordinateX);
    const double floorY = std::floor(coordinateY);
    const double floorZ = std::floor(coordinateZ);
    const std::int64_t baseX = static_cast<std::int64_t>(floorX);
    const std::int64_t baseY = static_cast<std::int64_t>(floorY);
    const std::int64_t baseZ = static_cast<std::int64_t>(floorZ);
    const double weightX = quinticInterpolationWeight(coordinateX - floorX);
    const double weightY = quinticInterpolationWeight(coordinateY - floorY);
    const double weightZ = quinticInterpolationWeight(coordinateZ - floorZ);

    thread_local QuinticLatticeCacheEntry cache{};
    if (!cache.valid || cache.seed != seed || cache.baseX != baseX || cache.baseY != baseY || cache.baseZ != baseZ) {
        cache.seed = seed;
        cache.baseX = baseX;
        cache.baseY = baseY;
        cache.baseZ = baseZ;
        cache.cornerValues = {
            hashLatticeCornerSigned(baseX, baseY, baseZ, seed),
            hashLatticeCornerSigned(baseX + 1, baseY, baseZ, seed),
            hashLatticeCornerSigned(baseX, baseY + 1, baseZ, seed),
            hashLatticeCornerSigned(baseX + 1, baseY + 1, baseZ, seed),
            hashLatticeCornerSigned(baseX, baseY, baseZ + 1, seed),
            hashLatticeCornerSigned(baseX + 1, baseY, baseZ + 1, seed),
            hashLatticeCornerSigned(baseX, baseY + 1, baseZ + 1, seed),
            hashLatticeCornerSigned(baseX + 1, baseY + 1, baseZ + 1, seed),
        };
        cache.valid = true;
    }

    const auto& corners = cache.cornerValues;
    const double lowYLowZ = corners[0U] + weightX * (corners[1U] - corners[0U]);
    const double highYLowZ = corners[2U] + weightX * (corners[3U] - corners[2U]);
    const double lowZ = lowYLowZ + weightY * (highYLowZ - lowYLowZ);
    const double lowYHighZ = corners[4U] + weightX * (corners[5U] - corners[4U]);
    const double highYHighZ = corners[6U] + weightX * (corners[7U] - corners[6U]);
    const double highZ = lowYHighZ + weightY * (highYHighZ - lowYHighZ);
    return lowZ + weightZ * (highZ - lowZ);
}

// Evaluates surviving impact-gardened regolith fluence for a single Voronoi vertex across monotonic
// CellImpactHistoryTrack knots using a specified burial attenuation depth scale (15.0 m for unflooded regolith,
// 0.08 m for pre-flood regolith submerged beneath a flooded crater's flat basin surface while preserving younger
// post-flood impacts).
[[nodiscard]] inline double computeVertexGardenedRegolithStrengthForBurialScale(
    const ImpactCraterCatalog& catalog, std::uint32_t cellIndex, double burialAttenuationDepthMeters) noexcept {
    if (cellIndex >= catalog.cellImpactFluencePerSquareKilometer.size() || !(burialAttenuationDepthMeters > 0.0)) {
        return 0.0;
    }
    const double cellFluence = static_cast<double>(catalog.cellImpactFluencePerSquareKilometer[cellIndex]);
    if (!(cellFluence > 0.0)) {
        return 0.0;
    }

    double survivingFluence = 0.0;
    if (cellIndex < catalog.cellImpactHistoryTracks.size() &&
        catalog.cellImpactHistoryTracks[cellIndex].knotCount >= 2U) {
        const auto& track = catalog.cellImpactHistoryTracks[cellIndex];
        const double finalBurial =
            std::max(0.0, static_cast<double>(track.knots[track.knotCount - 1U].cumulativeBurialDepthMeters));
        const double initialFluence = std::max(0.0, static_cast<double>(track.knots[0U].fluencePerSquareKilometer));
        if (initialFluence > 0.0) {
            // Consistent with evaluateCellImpactHistoryTrackAtArrival (MaterialCoordinateMapping.hpp) and the
            // knotCount <= 1 fallback: arrival fluence strictly preceding knots[0] has accumulated full finalBurial.
            const double initialAttenuation = std::min(finalBurial / burialAttenuationDepthMeters, 40.0);
            survivingFluence += initialFluence * std::exp(-initialAttenuation);
        }
        for (std::uint8_t knotIndex = 0U; knotIndex + 1U < track.knotCount; ++knotIndex) {
            const double leftFluence =
                std::max(0.0, static_cast<double>(track.knots[knotIndex].fluencePerSquareKilometer));
            const double rightFluence =
                std::max(leftFluence, static_cast<double>(track.knots[knotIndex + 1U].fluencePerSquareKilometer));
            const double segmentFluenceWidth = rightFluence - leftFluence;
            if (!(segmentFluenceWidth > 0.0)) {
                continue;
            }
            const double leftBurial =
                std::max(0.0, static_cast<double>(track.knots[knotIndex].cumulativeBurialDepthMeters));
            const double rightBurial =
                std::max(leftBurial, static_cast<double>(track.knots[knotIndex + 1U].cumulativeBurialDepthMeters));
            const double rightDepth = std::max(0.0, finalBurial - rightBurial) / burialAttenuationDepthMeters;
            if (rightDepth >= 40.0) {
                continue;
            }
            const double burialSpan = (rightBurial - leftBurial) / burialAttenuationDepthMeters;
            const double averageFactor = burialSpan > 1.0e-6
                                             ? (-std::expm1(-std::min(burialSpan, 40.0)) / burialSpan)
                                             : (1.0 - 0.5 * burialSpan + (burialSpan * burialSpan) / 6.0);
            survivingFluence += segmentFluenceWidth * std::exp(-rightDepth) * averageFactor;
        }
    } else {
        const double scalarBurialMeters =
            cellIndex < catalog.cellImpactBurialDepthMeters.size()
                ? std::max(0.0, static_cast<double>(catalog.cellImpactBurialDepthMeters[cellIndex]))
                : 0.0;
        const double burialExposure = scalarBurialMeters > 0.0
                                          ? std::exp(-std::min(scalarBurialMeters / burialAttenuationDepthMeters, 40.0))
                                          : 1.0;
        survivingFluence = cellFluence * burialExposure;
    }

    if (!(survivingFluence > 0.0)) {
        return 0.0;
    }
    return std::clamp(
        -std::expm1(-std::min(survivingFluence / gardenedRegolithSaturationFluencePerSquareKilometer, 32.0)), 0.0, 1.0);
}

// Computes bounded [0, 1] gardened-regolith strength at a single Voronoi vertex BEFORE barycentric interpolation so
// high-fluence crust cannot bleed 100%-saturated regolith across boundary triangles into unbombarded/molten cells.
[[nodiscard]] inline double computeVertexGardenedRegolithStrength(const ImpactCraterCatalog& catalog,
                                                                  std::uint32_t cellIndex) noexcept {
    return computeVertexGardenedRegolithStrengthForBurialScale(catalog, cellIndex,
                                                               gardenedRegolithBurialAttenuationDepthMeters);
}

// Computes the fraction of surviving gardened regolith formed strictly AFTER a surface flood of floodBurialDepthMeters.
// Smoothly gates by whether corner cellIndex actually recorded the flood burial so unburied Delaunay neighbor corners
// route into pre-flood topography inside a locally flooded crater bowl instead of leaking dips through the flood
// surface.
[[nodiscard]] inline double computeVertexPostFloodGardenedRegolithStrength(const ImpactCraterCatalog& catalog,
                                                                           std::uint32_t cellIndex,
                                                                           double floodBurialDepthMeters) noexcept {
    if (!(floodBurialDepthMeters > 0.0)) {
        return computeVertexGardenedRegolithStrength(catalog, cellIndex);
    }
    double cornerFinalBurialMeters = 0.0;
    if (cellIndex < catalog.cellImpactHistoryTracks.size() &&
        catalog.cellImpactHistoryTracks[cellIndex].knotCount > 0U) {
        const auto& track = catalog.cellImpactHistoryTracks[cellIndex];
        cornerFinalBurialMeters =
            std::max(0.0, static_cast<double>(track.knots[track.knotCount - 1U].cumulativeBurialDepthMeters));
    } else if (cellIndex < catalog.cellImpactBurialDepthMeters.size()) {
        cornerFinalBurialMeters = std::max(0.0, static_cast<double>(catalog.cellImpactBurialDepthMeters[cellIndex]));
    }
    const double burialParticipation =
        evaluateQuinticSmoothstep(0.05, 0.50, cornerFinalBurialMeters / floodBurialDepthMeters);
    if (!(burialParticipation > 0.0)) {
        return 0.0;
    }
    const double postFloodBlanketingDepthMeters = std::clamp(0.05 * floodBurialDepthMeters, 1.0e-4, 0.08);
    return burialParticipation *
           computeVertexGardenedRegolithStrengthForBurialScale(catalog, cellIndex, postFloodBlanketingDepthMeters);
}

// Single-cell O(1) zero-net-volume micro-crater / angular field-boulder layer strictly contained inside each
// equal-angle cube-sphere cell (exact C^1 zero before every cell and cube-face edge, zero neighbor loops),
// with pure-function thread-local cell memoization per layer slot (bit-exact across threads and replay).
template <std::size_t layerSlot>
inline void accumulateCubeSphereRegolithFeatureLayer(
    const CubeSphereFaceCoordinate& faceCoordinate, double planetRadiusMeters, double targetCellWidthMeters,
    std::uint64_t layerSeed, double occupancyProbability, double boulderProbability, double minimumDiameterMeters,
    double maximumDiameterMeters, double regolithStrength, GardenedRegolithEvaluation& evaluationInOut,
    std::uint32_t precomputedGridResolution = 0U, double precomputedCellWidthMeters = 0.0,
    bool elevationOnly = false) noexcept {
    if (!(planetRadiusMeters > 0.0) || !(targetCellWidthMeters > 0.0) || !(regolithStrength > 0.0)) {
        return;
    }
    const double faceArcLengthMeters = 0.5 * std::numbers::pi * planetRadiusMeters;
    const std::uint32_t gridResolution =
        precomputedGridResolution > 0U
            ? precomputedGridResolution
            : std::max<std::uint32_t>(
                  64U, static_cast<std::uint32_t>(std::lround(faceArcLengthMeters / targetCellWidthMeters)));
    const CubeSphereTileCoordinate tileCoordinate = quantizeCubeSphereFaceCoordinate(faceCoordinate, gridResolution);

    const double actualCellWidthMeters = precomputedCellWidthMeters > 0.0
                                             ? precomputedCellWidthMeters
                                             : (faceArcLengthMeters / static_cast<double>(gridResolution));

    struct RegolithFeatureCellCacheEntry {
        std::uint64_t layerSeed = 0U;
        std::uint32_t gridResolution = 0U;
        std::uint32_t tileX = 0U;
        std::uint32_t tileY = 0U;
        std::uint8_t faceIndex = 0U;
        double actualCellWidthMeters = 0.0;
        double occupancyProbability = 0.0;
        double boulderProbability = 0.0;
        double minimumDiameterMeters = 0.0;
        double maximumDiameterMeters = 0.0;
        bool valid = false;
        bool occupied = false;
        bool isBoulder = false;
        double centerU = 0.0;
        double centerV = 0.0;
        double supportCells = 0.0;
        double supportCellsSquared = 0.0;
        double inverseSupportCells = 0.0;
        double coreFraction = 0.0;
        double actualDiameterMeters = 0.0;
        std::uint64_t hashThird = 0U;
    };

    thread_local RegolithFeatureCellCacheEntry cellCache{};
    if (!cellCache.valid || cellCache.layerSeed != layerSeed || cellCache.gridResolution != gridResolution ||
        cellCache.faceIndex != tileCoordinate.faceIndex || cellCache.tileX != tileCoordinate.tileX ||
        cellCache.tileY != tileCoordinate.tileY || cellCache.actualCellWidthMeters != actualCellWidthMeters ||
        cellCache.occupancyProbability != occupancyProbability || cellCache.boulderProbability != boulderProbability ||
        cellCache.minimumDiameterMeters != minimumDiameterMeters ||
        cellCache.maximumDiameterMeters != maximumDiameterMeters) {
        cellCache = RegolithFeatureCellCacheEntry{
            .layerSeed = layerSeed,
            .gridResolution = gridResolution,
            .tileX = tileCoordinate.tileX,
            .tileY = tileCoordinate.tileY,
            .faceIndex = tileCoordinate.faceIndex,
            .actualCellWidthMeters = actualCellWidthMeters,
            .occupancyProbability = occupancyProbability,
            .boulderProbability = boulderProbability,
            .minimumDiameterMeters = minimumDiameterMeters,
            .maximumDiameterMeters = maximumDiameterMeters,
            .valid = true,
            .occupied = false,
        };
        const std::uint64_t cellKey = layerSeed ^ (static_cast<std::uint64_t>(tileCoordinate.faceIndex) << 48U) ^
                                      (static_cast<std::uint64_t>(tileCoordinate.tileX) * 0x9E3779B97F4A7C15ULL) ^
                                      (static_cast<std::uint64_t>(tileCoordinate.tileY) * 0xBF58476D1CE4E5B9ULL);
        const std::uint64_t hashZero = advanceDeterministicImpactHash(cellKey);
        if (hashToUnitOpenClosedDouble(hashZero) < occupancyProbability) {
            const std::uint64_t hashFirst = advanceDeterministicImpactHash(hashZero);
            const std::uint64_t hashSecond = advanceDeterministicImpactHash(hashFirst);
            const double centerU = 0.28 + 0.44 * hashToUnitOpenClosedDouble(hashFirst);
            const double centerV = 0.28 + 0.44 * hashToUnitOpenClosedDouble(hashSecond);
            const double maximumSafeSupport = 0.94 * std::min({centerU, 1.0 - centerU, centerV, 1.0 - centerV});
            if (maximumSafeSupport > 1.0e-6) {
                const std::uint64_t hashThird = advanceDeterministicImpactHash(hashSecond);
                const bool isBoulder = hashToUnitOpenClosedDouble(hashThird) < boulderProbability;
                const double sizeDraw = hashToUnitOpenClosedDouble(advanceDeterministicImpactHash(hashThird));
                const double featureDiameterMeters =
                    minimumDiameterMeters + (maximumDiameterMeters - minimumDiameterMeters) * std::pow(sizeDraw, 1.45);
                const double coreFraction = isBoulder ? 0.44 : 0.50;
                const double targetSupport = (0.5 * featureDiameterMeters / actualCellWidthMeters) / coreFraction;
                const double supportCells = std::min(targetSupport, maximumSafeSupport);
                if (supportCells > 1.0e-6) {
                    cellCache.occupied = true;
                    cellCache.isBoulder = isBoulder;
                    cellCache.centerU = centerU;
                    cellCache.centerV = centerV;
                    cellCache.supportCells = supportCells;
                    cellCache.supportCellsSquared = supportCells * supportCells;
                    cellCache.inverseSupportCells = 1.0 / supportCells;
                    cellCache.coreFraction = coreFraction;
                    cellCache.actualDiameterMeters = 2.0 * coreFraction * supportCells * actualCellWidthMeters;
                    cellCache.hashThird = hashThird;
                }
            }
        }
    }

    if (!cellCache.occupied) {
        return;
    }
    const double deltaU = tileCoordinate.localFractionX - cellCache.centerU;
    const double deltaV = tileCoordinate.localFractionY - cellCache.centerV;
    const double cellOffsetSquared = deltaU * deltaU + deltaV * deltaV;
    if (!(cellOffsetSquared < cellCache.supportCellsSquared)) {
        return;
    }

    if (cellCache.isBoulder) {
        double blockHeightFactor = 0.0;
        double rockInterior = 0.0;
        evaluateAngularCleavedBlockKernel(deltaU * cellCache.inverseSupportCells,
                                          deltaV * cellCache.inverseSupportCells, cellCache.coreFraction,
                                          cellCache.hashThird, blockHeightFactor, rockInterior);
        if (blockHeightFactor == 0.0 && rockInterior == 0.0) {
            return;
        }
        const double rockHeightMeters = 0.34 * cellCache.actualDiameterMeters * regolithStrength;
        evaluationInOut.elevationDeltaMeters += rockHeightMeters * blockHeightFactor;
        if (!elevationOnly) {
            evaluationInOut.boulderCoverage =
                std::max(evaluationInOut.boulderCoverage, std::clamp(rockInterior * regolithStrength, 0.0, 1.0));
        }
        return;
    }

    const double distanceSquared = cellOffsetSquared / cellCache.supportCellsSquared;
    if (!(distanceSquared < 1.0)) {
        return;
    }
    const double kernel = evaluateZeroNetVolumeRadialKernel(distanceSquared, cellCache.coreFraction);
    const double pitDepthMeters = 0.155 * cellCache.actualDiameterMeters * regolithStrength;
    evaluationInOut.elevationDeltaMeters -= pitDepthMeters * kernel;
    if (elevationOnly) {
        return;
    }
    const double coreSquared = cellCache.coreFraction * cellCache.coreFraction;
    if (distanceSquared < coreSquared) {
        const double pitInterior = 1.0 - distanceSquared / coreSquared;
        evaluationInOut.brecciaDamageBoost =
            std::max(evaluationInOut.brecciaDamageBoost, std::clamp(0.42 * pitInterior * regolithStrength, 0.0, 0.55));
    }
    // Smooth C^2 ejecta-halo bell across the micro-crater rim crest (zero albedo jump at distanceSquared ==
    // coreSquared).
    const double haloBell =
        evaluateQuinticSmoothstep(0.65 * coreSquared, 1.15 * coreSquared, distanceSquared) *
        evaluateQuinticTaper(
            std::clamp((distanceSquared - 1.15 * coreSquared) / std::max(1.0 - 1.15 * coreSquared, 0.1), 0.0, 1.0));
    if (haloBell > 0.0) {
        evaluationInOut.ejectaRayIntensity =
            std::max(evaluationInOut.ejectaRayIntensity, std::clamp(0.38 * haloBell * regolithStrength, 0.0, 0.55));
    }
}

} // namespace detail

using detail::computeVertexGardenedRegolithStrength;

// Evaluates fluence-gated, material-bound, strictly zero-mean impact-gardened regolith in one single pass, returning
// BOTH the full unflooded regolith (identical to activeFloodCount == 0 on every homogeneous and mixed-generation
// triangle) AND the chronologically post-flood cohort (sitting atop solidified flood basins). When
// floodBurialDepthMeters <= 0, totalEvaluationOut and postFloodEvaluationOut are identical with zero extra work.
inline void evaluateChronologicalImpactGardenedRegolithAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, double floodBurialDepthMeters, GardenedRegolithEvaluation& totalEvaluationOut,
    GardenedRegolithEvaluation& postFloodEvaluationOut,
    const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr,
    const std::array<double, 3U>* preLocatedWeights = nullptr, bool elevationOnly = false) noexcept {
    totalEvaluationOut = GardenedRegolithEvaluation{};
    postFloodEvaluationOut = GardenedRegolithEvaluation{};
    if (nearestCellIndex >= spatialIndex.cellMaximumOneRingFluence.size() ||
        !(spatialIndex.cellMaximumOneRingFluence[nearestCellIndex] > 0.0F) ||
        !(spatialIndex.planetRadiusMeters > 0.0) ||
        catalog.cellImpactFluencePerSquareKilometer.size() != surfaceGrid.totalCellCount) {
        return;
    }

    std::array<std::uint32_t, 3U> vertexCells{};
    std::array<double, 3U> vertexWeights{};
    if (preLocatedVertices != nullptr && preLocatedWeights != nullptr) {
        vertexCells = *preLocatedVertices;
        vertexWeights = *preLocatedWeights;
    } else {
        locateEnclosingDelaunayTriangleFast(surfaceGrid, unitDirection, nearestCellIndex, vertexCells, vertexWeights);
    }

    // Canonicalize tiny barycentric weights inside the Delaunay walk tolerance band so shared edges never depend on
    // which incident triangle a marching locator hint happened to select.
    constexpr double activeBarycentricWeightThreshold = 1.0e-8;
    double activeWeightSum = 0.0;
    std::array<double, 3U> canonicalWeights = vertexWeights;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        if (canonicalWeights[corner] <= activeBarycentricWeightThreshold) {
            canonicalWeights[corner] = 0.0;
        } else {
            activeWeightSum += canonicalWeights[corner];
        }
    }
    if (activeWeightSum > 1.0e-12) {
        const double inverseActiveSum = 1.0 / activeWeightSum;
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            vertexWeights[corner] = canonicalWeights[corner] * inverseActiveSum;
        }
    }

    const bool splitChronology = floodBurialDepthMeters > 0.0;
    std::array<std::uint32_t, 3U> uniqueGenerations{};
    std::array<double, 3U> totalGenerationStrengths{};
    std::array<double, 3U> postFloodStrengths{};
    std::uint32_t activeGenerationCount = 0U;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = vertexCells[corner];
        const double totalVertexStrength = cellIndex < spatialIndex.cellGardenedRegolithStrength.size()
                                               ? spatialIndex.cellGardenedRegolithStrength[cellIndex]
                                               : detail::computeVertexGardenedRegolithStrength(catalog, cellIndex);
        if (!(totalVertexStrength > 0.0)) {
            continue;
        }
        const double postVertexStrength =
            splitChronology ? std::min(totalVertexStrength, detail::computeVertexPostFloodGardenedRegolithStrength(
                                                                catalog, cellIndex, floodBurialDepthMeters))
                            : totalVertexStrength;
        const double totalContribution = vertexWeights[corner] * totalVertexStrength;
        const double postContribution = vertexWeights[corner] * postVertexStrength;
        if (!(totalContribution > 0.0)) {
            continue;
        }
        const std::uint32_t generationIdentifier = readCellSurfaceGenerationId(catalog, cellIndex);
        std::uint32_t matchedSlot = activeGenerationCount;
        for (std::uint32_t slot = 0U; slot < activeGenerationCount; ++slot) {
            if (uniqueGenerations[slot] == generationIdentifier) {
                matchedSlot = slot;
                break;
            }
        }
        if (matchedSlot == activeGenerationCount) {
            uniqueGenerations[activeGenerationCount] = generationIdentifier;
            totalGenerationStrengths[activeGenerationCount] = totalContribution;
            postFloodStrengths[activeGenerationCount] = postContribution;
            ++activeGenerationCount;
        } else {
            totalGenerationStrengths[matchedSlot] += totalContribution;
            postFloodStrengths[matchedSlot] += postContribution;
        }
    }

    const bool hasMaterialOrigins = spatialIndex.hasAnyMaterialOriginDrift &&
                                    catalog.cellMaterialOriginX.size() == surfaceGrid.totalCellCount &&
                                    catalog.cellMaterialOriginY.size() == surfaceGrid.totalCellCount &&
                                    catalog.cellMaterialOriginZ.size() == surfaceGrid.totalCellCount;
    for (std::uint32_t slot = 0U; slot < activeGenerationCount; ++slot) {
        const double totalSlotStrength = std::clamp(totalGenerationStrengths[slot], 0.0, 1.0);
        const double postStrength = std::clamp(postFloodStrengths[slot], 0.0, totalSlotStrength);
        if (!(totalSlotStrength > 0.0)) {
            continue;
        }
        const std::uint32_t generationIdentifier = uniqueGenerations[slot];
        core::Vector3Double materialDirection = unitDirection;
        if (hasMaterialOrigins) {
            // Strictly C^0-continuous per-generation material-origin map across every homogeneous and mixed-generation
            // Delaunay edge and internal bisector: blends world & origin centroids strictly over vertices belonging to
            // generationIdentifier and applies rotateDirectionMinimal(centroidWorld, centroidOrigin, unitDirection).
            // On homogeneous triangles (all 3 corners in generationIdentifier), centroidWorld == unitDirection so this
            // reduces identically to barycentric origin interpolation with zero edge or bisector discontinuities.
            const bool allCornersMatch =
                (!(vertexWeights[0U] > 0.0) ||
                 readCellSurfaceGenerationId(catalog, vertexCells[0U]) == generationIdentifier) &&
                (!(vertexWeights[1U] > 0.0) ||
                 readCellSurfaceGenerationId(catalog, vertexCells[1U]) == generationIdentifier) &&
                (!(vertexWeights[2U] > 0.0) ||
                 readCellSurfaceGenerationId(catalog, vertexCells[2U]) == generationIdentifier);
            const auto readOrigin = [&](std::uint32_t cellIndex) noexcept -> core::Vector3Double {
                return cellIndex < spatialIndex.cellMaterialOriginUnitDirections.size()
                           ? spatialIndex.cellMaterialOriginUnitDirections[cellIndex]
                           : readCellMaterialOriginDirection(surfaceGrid, catalog, cellIndex);
            };
            if (allCornersMatch) {
                const core::Vector3Double& world0 = surfaceGrid.cellDirections[vertexCells[0U]];
                const core::Vector3Double& world1 = surfaceGrid.cellDirections[vertexCells[1U]];
                const core::Vector3Double& world2 = surfaceGrid.cellDirections[vertexCells[2U]];
                const core::Vector3Double origin0 = readOrigin(vertexCells[0U]);
                const core::Vector3Double origin1 = readOrigin(vertexCells[1U]);
                const core::Vector3Double origin2 = readOrigin(vertexCells[2U]);
                const bool anyCornerDrifted =
                    origin0.coordinateX != world0.coordinateX || origin0.coordinateY != world0.coordinateY ||
                    origin0.coordinateZ != world0.coordinateZ || origin1.coordinateX != world1.coordinateX ||
                    origin1.coordinateY != world1.coordinateY || origin1.coordinateZ != world1.coordinateZ ||
                    origin2.coordinateX != world2.coordinateX || origin2.coordinateY != world2.coordinateY ||
                    origin2.coordinateZ != world2.coordinateZ;
                if (anyCornerDrifted) {
                    const core::Vector3Double weightedOrigin{
                        vertexWeights[0U] * origin0.coordinateX + vertexWeights[1U] * origin1.coordinateX +
                            vertexWeights[2U] * origin2.coordinateX,
                        vertexWeights[0U] * origin0.coordinateY + vertexWeights[1U] * origin1.coordinateY +
                            vertexWeights[2U] * origin2.coordinateY,
                        vertexWeights[0U] * origin0.coordinateZ + vertexWeights[1U] * origin1.coordinateZ +
                            vertexWeights[2U] * origin2.coordinateZ,
                    };
                    const double originLengthSquared = core::computeDotProduct(weightedOrigin, weightedOrigin);
                    if (originLengthSquared > 1.0e-12) {
                        materialDirection = core::scaleVector(weightedOrigin, 1.0 / std::sqrt(originLengthSquared));
                    }
                }
            } else {
                core::Vector3Double weightedWorld{};
                core::Vector3Double weightedOrigin{};
                bool anyCornerDrifted = false;
                for (std::size_t corner = 0U; corner < 3U; ++corner) {
                    const std::uint32_t cellIndex = vertexCells[corner];
                    if (readCellSurfaceGenerationId(catalog, cellIndex) != generationIdentifier) {
                        continue;
                    }
                    const double weight = vertexWeights[corner];
                    if (!(weight > 0.0)) {
                        continue;
                    }
                    const core::Vector3Double cornerWorld = surfaceGrid.cellDirections[cellIndex];
                    const core::Vector3Double cornerOrigin = readOrigin(cellIndex);
                    if (cornerOrigin.coordinateX != cornerWorld.coordinateX ||
                        cornerOrigin.coordinateY != cornerWorld.coordinateY ||
                        cornerOrigin.coordinateZ != cornerWorld.coordinateZ) {
                        anyCornerDrifted = true;
                    }
                    weightedWorld.coordinateX += weight * cornerWorld.coordinateX;
                    weightedWorld.coordinateY += weight * cornerWorld.coordinateY;
                    weightedWorld.coordinateZ += weight * cornerWorld.coordinateZ;
                    weightedOrigin.coordinateX += weight * cornerOrigin.coordinateX;
                    weightedOrigin.coordinateY += weight * cornerOrigin.coordinateY;
                    weightedOrigin.coordinateZ += weight * cornerOrigin.coordinateZ;
                }
                if (anyCornerDrifted) {
                    const double worldLengthSquared = core::computeDotProduct(weightedWorld, weightedWorld);
                    const double originLengthSquared = core::computeDotProduct(weightedOrigin, weightedOrigin);
                    if (worldLengthSquared > 1.0e-12 && originLengthSquared > 1.0e-12) {
                        const core::Vector3Double originCentroid =
                            core::scaleVector(weightedOrigin, 1.0 / std::sqrt(originLengthSquared));
                        const core::Vector3Double worldCentroid =
                            core::scaleVector(weightedWorld, 1.0 / std::sqrt(worldLengthSquared));
                        materialDirection = rotateDirectionMinimal(worldCentroid, originCentroid, unitDirection);
                    }
                }
            }
        }
        const std::uint64_t generationSeed = catalog.bombardmentSeed ^ 0xD1B54A32D192ED03ULL ^
                                             (static_cast<std::uint64_t>(generationIdentifier) * 0xBF58476D1CE4E5B9ULL);
        const double worldX = materialDirection.coordinateX * spatialIndex.planetRadiusMeters;
        const double worldY = materialDirection.coordinateY * spatialIndex.planetRadiusMeters;
        const double worldZ = materialDirection.coordinateZ * spatialIndex.planetRadiusMeters;

        const double broadChurn = detail::evaluateThreeDimensionalQuinticNoiseCached<0U>(
            worldX * (1.0 / 38.0), worldY * (1.0 / 38.0), worldZ * (1.0 / 38.0), generationSeed);
        const double mediumChurn = detail::evaluateThreeDimensionalQuinticNoiseCached<1U>(
            worldX * (1.0 / 13.5), worldY * (1.0 / 13.5), worldZ * (1.0 / 13.5),
            generationSeed ^ 0x9E3779B97F4A7C15ULL);
        const double fineChurn = detail::evaluateThreeDimensionalQuinticNoiseCached<2U>(
            worldX * (1.0 / 4.8), worldY * (1.0 / 4.8), worldZ * (1.0 / 4.8), generationSeed ^ 0xBF58476D1CE4E5B9ULL);
        GardenedRegolithEvaluation unitEvaluation{};
        unitEvaluation.elevationDeltaMeters = 0.50 * broadChurn + 0.24 * mediumChurn + 0.10 * fineChurn;
        if (!elevationOnly) {
            unitEvaluation.roughnessVariation = 0.65 * broadChurn + 0.35 * mediumChurn;
        }

        const CubeSphereFaceCoordinate faceCoordinate = projectUnitDirectionToCubeSphereFace(materialDirection);
        detail::accumulateCubeSphereRegolithFeatureLayer<0U>(
            faceCoordinate, spatialIndex.planetRadiusMeters, 67.0, generationSeed ^ 0x517CC1B727220A95ULL, 0.56, 0.08,
            10.0, 30.0, 1.0, unitEvaluation, spatialIndex.broadRegolithGridResolution,
            spatialIndex.broadRegolithCellWidthMeters, elevationOnly);
        detail::accumulateCubeSphereRegolithFeatureLayer<1U>(
            faceCoordinate, spatialIndex.planetRadiusMeters, 29.0, generationSeed ^ 0x94D049BB133111EBULL, 0.52, 0.42,
            2.2, 10.5, 1.0, unitEvaluation, spatialIndex.fineRegolithGridResolution,
            spatialIndex.fineRegolithCellWidthMeters, elevationOnly);

        const auto accumulateScaled = [&](double strength, GardenedRegolithEvaluation& destination) noexcept {
            if (!(strength > 0.0)) {
                return;
            }
            destination.elevationDeltaMeters += unitEvaluation.elevationDeltaMeters * strength;
            if (!elevationOnly) {
                destination.boulderCoverage = std::max(destination.boulderCoverage,
                                                       std::clamp(unitEvaluation.boulderCoverage * strength, 0.0, 1.0));
                destination.ejectaRayIntensity =
                    std::max(destination.ejectaRayIntensity,
                             std::clamp(unitEvaluation.ejectaRayIntensity * strength, 0.0, 0.55));
                destination.brecciaDamageBoost =
                    std::max(destination.brecciaDamageBoost,
                             std::clamp(unitEvaluation.brecciaDamageBoost * strength, 0.0, 0.55));
                destination.roughnessVariation = std::clamp(
                    destination.roughnessVariation + unitEvaluation.roughnessVariation * strength, -1.0, 1.0);
            }
        };
        accumulateScaled(totalSlotStrength, totalEvaluationOut);
        if (splitChronology) {
            accumulateScaled(postStrength, postFloodEvaluationOut);
        } else {
            postFloodEvaluationOut = totalEvaluationOut;
        }
    }
}

// Evaluates fluence-gated, material-bound, strictly zero-mean impact-gardened regolith roughness and sub-40 m
// micro-craters / field boulders. Moves rigidly with drifting plates and returns exact zero when local fluence == 0.
[[nodiscard]] inline GardenedRegolithEvaluation evaluateImpactGardenedRegolithAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr,
    const std::array<double, 3U>* preLocatedWeights = nullptr, bool elevationOnly = false) noexcept {
    GardenedRegolithEvaluation unusedPreFlood{};
    GardenedRegolithEvaluation totalEvaluation{};
    evaluateChronologicalImpactGardenedRegolithAtDirection(surfaceGrid, catalog, spatialIndex, unitDirection,
                                                           nearestCellIndex, 0.0, unusedPreFlood, totalEvaluation,
                                                           preLocatedVertices, preLocatedWeights, elevationOnly);
    return totalEvaluation;
}

} // namespace derivean::simulation::crustalImpacts
