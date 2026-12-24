#include "crustal-impacts/fn/GardenedRegolithInternal.hpp"

#include "crustal-impacts/fn/EvaluateAftermathHarmonics.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::crustalImpacts::detail {
namespace {

// Single-cell O(1) zero-net-volume micro-crater / angular field-boulder layer strictly contained inside each
// equal-angle cube-sphere cell (exact C^1 zero before every cell and cube-face edge, zero neighbor loops),
// with pure-function thread-local cell memoization per layer slot (bit-exact across threads and replay).
template <std::size_t layerSlot>
void accumulateCubeSphereRegolithFeatureLayer(const CubeSphereFaceCoordinate& faceCoordinate, double planetRadiusMeters,
                                              double targetCellWidthMeters, std::uint64_t layerSeed,
                                              double occupancyProbability, double boulderProbability,
                                              double minimumDiameterMeters, double maximumDiameterMeters,
                                              double regolithStrength, GardenedRegolithEvaluation& evaluationInOut,
                                              std::uint32_t precomputedGridResolution,
                                              double precomputedCellWidthMeters, bool elevationOnly) noexcept {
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
        double basisAlongUMeters = 0.0;
        double basisVAlongUMeters = 0.0;
        double basisVPerpendicularMeters = 0.0;
        double supportRadiusMeters = 0.0;
        double supportRadiusMetersSquared = 0.0;
        double inverseSupportRadiusMeters = 0.0;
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

            // Exact equiangular cubed-sphere Riemannian tangent metric (Putman & Lin 2007, §3.1) at (centerU, centerV):
            // removes both the sqrt(2) edge foreshortening and sqrt(3) 60-degree corner skew so every micro-crater and
            // boulder is strictly isotropic on the sphere while clamping support strictly inside the inscribed cell
            // margins (exact C^1 zero edges).
            const double inverseResolution = 1.0 / static_cast<double>(gridResolution);
            const double faceCenterU =
                -1.0 + 2.0 * (static_cast<double>(tileCoordinate.tileX) + centerU) * inverseResolution;
            const double faceCenterV =
                -1.0 + 2.0 * (static_cast<double>(tileCoordinate.tileY) + centerV) * inverseResolution;
            constexpr double quarterPi = 0.25 * std::numbers::pi;
            const double tangentU = std::tan(quarterPi * faceCenterU);
            const double tangentV = std::tan(quarterPi * faceCenterV);
            const double secantSquaredU = 1.0 + tangentU * tangentU;
            const double secantSquaredV = 1.0 + tangentV * tangentV;
            const double metricDenominator = 1.0 + tangentU * tangentU + tangentV * tangentV;
            const double inverseDenominator = 1.0 / metricDenominator;
            const double secantV = std::sqrt(secantSquaredV);
            const double basisAlongUMeters = actualCellWidthMeters * secantSquaredU * secantV * inverseDenominator;
            const double basisVAlongUMeters =
                -actualCellWidthMeters * secantV * tangentU * tangentV * inverseDenominator;
            const double basisVPerpendicularMeters =
                actualCellWidthMeters * std::sqrt(secantSquaredV * inverseDenominator);
            const double marginUMeters = std::min(centerU, 1.0 - centerU) * actualCellWidthMeters *
                                         std::sqrt(secantSquaredU * inverseDenominator);
            const double marginVMeters = std::min(centerV, 1.0 - centerV) * basisVPerpendicularMeters;
            const double maximumSafeSupportMeters = 0.94 * std::min(marginUMeters, marginVMeters);
            if (maximumSafeSupportMeters > 1.0e-6) {
                const std::uint64_t hashThird = advanceDeterministicImpactHash(hashSecond);
                const bool isBoulder = hashToUnitOpenClosedDouble(hashThird) < boulderProbability;
                const double sizeDraw = hashToUnitOpenClosedDouble(advanceDeterministicImpactHash(hashThird));
                const double featureDiameterMeters =
                    minimumDiameterMeters + (maximumDiameterMeters - minimumDiameterMeters) * std::pow(sizeDraw, 1.45);
                const double coreFraction = isBoulder ? 0.44 : 0.50;
                const double targetSupportMeters = (0.5 * featureDiameterMeters) / coreFraction;
                const double supportRadiusMeters = std::min(targetSupportMeters, maximumSafeSupportMeters);
                if (supportRadiusMeters > 1.0e-6) {
                    cellCache.occupied = true;
                    cellCache.isBoulder = isBoulder;
                    cellCache.centerU = centerU;
                    cellCache.centerV = centerV;
                    cellCache.basisAlongUMeters = basisAlongUMeters;
                    cellCache.basisVAlongUMeters = basisVAlongUMeters;
                    cellCache.basisVPerpendicularMeters = basisVPerpendicularMeters;
                    cellCache.supportRadiusMeters = supportRadiusMeters;
                    cellCache.supportRadiusMetersSquared = supportRadiusMeters * supportRadiusMeters;
                    cellCache.inverseSupportRadiusMeters = 1.0 / supportRadiusMeters;
                    cellCache.coreFraction = coreFraction;
                    cellCache.actualDiameterMeters = 2.0 * coreFraction * supportRadiusMeters;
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
    const double tangentOffsetXMeters = cellCache.basisAlongUMeters * deltaU + cellCache.basisVAlongUMeters * deltaV;
    const double tangentOffsetYMeters = cellCache.basisVPerpendicularMeters * deltaV;
    const double radialDistanceMetersSquared =
        tangentOffsetXMeters * tangentOffsetXMeters + tangentOffsetYMeters * tangentOffsetYMeters;
    if (!(radialDistanceMetersSquared < cellCache.supportRadiusMetersSquared)) {
        return;
    }

    if (cellCache.isBoulder) {
        double blockHeightFactor = 0.0;
        double rockInterior = 0.0;
        evaluateAngularCleavedBlockKernel(tangentOffsetXMeters * cellCache.inverseSupportRadiusMeters,
                                          tangentOffsetYMeters * cellCache.inverseSupportRadiusMeters,
                                          cellCache.coreFraction, cellCache.hashThird, blockHeightFactor, rockInterior);
        if (blockHeightFactor == 0.0 && rockInterior == 0.0) {
            return;
        }
        const double rockHeightMeters = 0.20 * cellCache.actualDiameterMeters * regolithStrength;
        evaluationInOut.elevationDeltaMeters += rockHeightMeters * blockHeightFactor;
        if (!elevationOnly) {
            evaluationInOut.boulderCoverage =
                std::max(evaluationInOut.boulderCoverage, std::clamp(rockInterior * regolithStrength, 0.0, 1.0));
        }
        return;
    }

    const double distanceSquared = radialDistanceMetersSquared / cellCache.supportRadiusMetersSquared;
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

} // namespace

void accumulateGardenedRegolithMicroFeatures(const CubeSphereFaceCoordinate& faceCoordinate, double planetRadiusMeters,
                                             std::uint64_t generationSeed, std::uint32_t broadRegolithGridResolution,
                                             double broadRegolithCellWidthMeters,
                                             std::uint32_t fineRegolithGridResolution,
                                             double fineRegolithCellWidthMeters, bool elevationOnly,
                                             GardenedRegolithEvaluation& evaluationInOut) noexcept {
    accumulateCubeSphereRegolithFeatureLayer<0U>(
        faceCoordinate, planetRadiusMeters, 67.0, generationSeed ^ 0x517CC1B727220A95ULL, 0.56, 0.08, 10.0, 30.0, 1.0,
        evaluationInOut, broadRegolithGridResolution, broadRegolithCellWidthMeters, elevationOnly);
    accumulateCubeSphereRegolithFeatureLayer<1U>(
        faceCoordinate, planetRadiusMeters, 29.0, generationSeed ^ 0x94D049BB133111EBULL, 0.52, 0.42, 2.2, 10.5, 1.0,
        evaluationInOut, fineRegolithGridResolution, fineRegolithCellWidthMeters, elevationOnly);
}

} // namespace derivean::simulation::crustalImpacts::detail
