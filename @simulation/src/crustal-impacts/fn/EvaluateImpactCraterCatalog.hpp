// Cohesive impact crater catalog point evaluator (704 lines): combines explicit macro craters with material-bound,
// per-band atmospheric-screened Neukum-Ivanov-Hartmann (2001) mesoscale bands (40 m-30 km, exact D^-2 SFD
// normalization), unified chronological basin flood-fill clamping, and post-flood regolith gardening.
#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"
#include "crustal-impacts/fn/CubeSphereTileProjection.hpp"
#include "crustal-impacts/fn/EvaluateImpactGardenedRegolith.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterSample.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/schema/InteriorCraterFloodConstraint.hpp"
#include "crustal-impacts/schema/MesoscaleBandTileMetrics.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::simulation::crustalImpacts {

// Evaluates a single indexed macro crater using its precomputed spatial-index geometry and chord reject when present.
inline void accumulateIndexedMacroCrater(const ImpactCraterCatalog& catalog,
                                         const ImpactCraterSpatialIndex& spatialIndex, std::uint32_t craterIndex,
                                         const core::Vector3Double& unitDirection, double gravityMetersPerSecondSquared,
                                         ImpactCraterSample& sampleInOut, double& weightedEjectaDepthNumeratorInOut,
                                         InteriorCraterFloodConstraint* floodConstraintOut, bool computeTangentSlopes,
                                         bool elevationOnly) noexcept {
    if (craterIndex < spatialIndex.preparedMacroCraters.size() &&
        spatialIndex.preparedMacroCraters[craterIndex].rimRadiusMeters > 0.0) {
        const auto& geometry = spatialIndex.preparedMacroCraters[craterIndex];
        const double deltaX = unitDirection.coordinateX - geometry.centerDirection.coordinateX;
        const double deltaY = unitDirection.coordinateY - geometry.centerDirection.coordinateY;
        const double deltaZ = unitDirection.coordinateZ - geometry.centerDirection.coordinateZ;
        if (deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ >= spatialIndex.macroMaximumChordSquared[craterIndex]) {
            return;
        }
        accumulatePreparedCraterContribution(catalog.macroCraters[craterIndex], geometry, unitDirection,
                                             spatialIndex.planetRadiusMeters, sampleInOut,
                                             weightedEjectaDepthNumeratorInOut, gravityMetersPerSecondSquared,
                                             floodConstraintOut, computeTangentSlopes, elevationOnly);
        return;
    }
    accumulateSingleCraterContribution(catalog.macroCraters[craterIndex], unitDirection,
                                       spatialIndex.planetRadiusMeters, sampleInOut, weightedEjectaDepthNumeratorInOut,
                                       gravityMetersPerSecondSquared, floodConstraintOut, computeTangentSlopes,
                                       elevationOnly);
}

[[nodiscard]] inline MesoscaleBandTileMetrics computeMesoscaleBandTileMetrics(std::uint32_t bandIndex,
                                                                              std::uint32_t gridResolution,
                                                                              double planetRadiusMeters,
                                                                              double chordPaddingFactor) noexcept {
    const double inverseResolution = 1.0 / static_cast<double>(gridResolution);
    const double minimumDiameter = mesoscaleBandMinimumDiameterMeters[bandIndex];
    const double maximumDiameter = mesoscaleBandMaximumDiameterMeters[bandIndex];
    const double inverseMinimumDiameterSquared = 1.0 / (minimumDiameter * minimumDiameter);
    const double inverseMaximumDiameterSquared = 1.0 / (maximumDiameter * maximumDiameter);
    // Exact Neukum D^-2 SFD bin-width normalization: slotsPerBin / (meanTileArea_km2 * ((1000/D_min)^2 -
    // (1000/D_max)^2)) guarantees each band's generated crater density equals F * ((1000/D_min)^2 - (1000/D_max)^2)
    // craters/km^2 across all 5 bands and all planet radii (eliminating the prior 66x inter-band SFD distortion).
    constexpr double referenceCraterDiameterMeters = 1000.0;
    const double neukumBandDensityPerUnitFluence = (referenceCraterDiameterMeters * referenceCraterDiameterMeters) *
                                                   (inverseMinimumDiameterSquared - inverseMaximumDiameterSquared);
    const double meanTileAreaSquareKilometers =
        (4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters) /
        (6.0 * static_cast<double>(gridResolution) * static_cast<double>(gridResolution) * 1.0e6);
    const double normalizedSaturationFluence =
        static_cast<double>(mesoscaleBandSlotsPerFluenceBin[bandIndex]) /
        std::max(meanTileAreaSquareKilometers * neukumBandDensityPerUnitFluence, 1.0e-12);
    const double conservativeTileWidthMeters = 0.92 * planetRadiusMeters * inverseResolution;
    const double inverseConservativeTileWidth = 1.0 / conservativeTileWidthMeters;
    const double circularTileRadiusCoefficient =
        0.5 * simpleEjectaOuterRadiusMultiple * inverseConservativeTileWidth * chordPaddingFactor;
    const double bandMaximumTileSpan =
        maximumDiameter * circularTileRadiusCoefficient * computeMaximumObliqueBoundingRadiusFactor();
    return MesoscaleBandTileMetrics{
        .inverseResolution = inverseResolution,
        .minimumDiameterMeters = minimumDiameter,
        .maximumDiameterMeters = maximumDiameter,
        .saturationFluence = normalizedSaturationFluence,
        .inverseMinimumDiameterSquared = inverseMinimumDiameterSquared,
        .inverseDiameterSquaredSpan = inverseMaximumDiameterSquared - inverseMinimumDiameterSquared,
        .inverseConservativeTileWidth = inverseConservativeTileWidth,
        .circularTileRadiusCoefficientSquared =
            circularTileRadiusCoefficient * circularTileRadiusCoefficient * (1.0 + 1.0e-12),
        .bandMaximumTileSpanSquared = bandMaximumTileSpan * bandMaximumTileSpan,
    };
}

[[nodiscard]] inline std::uint64_t computeMesoscaleTileKeySeed(std::uint64_t generationSeed, std::uint32_t bandIndex,
                                                               const CubeSphereTileKey& tile) noexcept {
    return generationSeed ^ (static_cast<std::uint64_t>(bandIndex + 1U) * 0x9E3779B97F4A7C15ULL) ^
           (static_cast<std::uint64_t>(tile.faceIndex) << 48U) ^ (static_cast<std::uint64_t>(tile.tileX) << 24U) ^
           static_cast<std::uint64_t>(tile.tileY);
}

[[nodiscard]] inline bool passesSameFaceTileBoundingBox(double queryScaledU, double queryScaledV, std::uint32_t tileX,
                                                        std::uint32_t tileY,
                                                        double bandMaximumTileSpanSquared) noexcept {
    const double tileMinimumU = static_cast<double>(tileX);
    const double tileMinimumV = static_cast<double>(tileY);
    double closestDeltaU = 0.0;
    if (queryScaledU < tileMinimumU) {
        closestDeltaU = tileMinimumU - queryScaledU;
    } else if (queryScaledU > tileMinimumU + 1.0) {
        closestDeltaU = queryScaledU - (tileMinimumU + 1.0);
    }
    double closestDeltaV = 0.0;
    if (queryScaledV < tileMinimumV) {
        closestDeltaV = tileMinimumV - queryScaledV;
    } else if (queryScaledV > tileMinimumV + 1.0) {
        closestDeltaV = queryScaledV - (tileMinimumV + 1.0);
    }
    return closestDeltaU * closestDeltaU + closestDeltaV * closestDeltaV < bandMaximumTileSpanSquared;
}

template <typename SlotCallback>
inline void forEachActiveMesoscaleTileSlot(const CubeSphereTileKey& tile, std::uint64_t generationSeed,
                                           std::uint32_t bandIndex, std::span<const std::uint64_t> activeFluenceBins,
                                           double saturationFluence, double maximumFluence, SlotCallback&& callback) {
    const std::uint64_t tileKeySeed = computeMesoscaleTileKeySeed(generationSeed, bandIndex, tile);
    const std::uint32_t slotsPerBin =
        bandIndex < mesoscaleBandCount ? mesoscaleBandSlotsPerFluenceBin[bandIndex] : mesoscaleSlotsPerFluenceBin;
    for (const std::uint64_t binIndex : activeFluenceBins) {
        const std::uint64_t binTileSeed = tileKeySeed ^ (binIndex * 0x94D049BB133111EBULL);
        for (std::uint32_t slotIndex = 0U; slotIndex < slotsPerBin; ++slotIndex) {
            const std::uint64_t hashZero =
                advanceDeterministicImpactHash(binTileSeed ^ (slotIndex * 0xD1B54A32D192ED03ULL));
            const double arrivalFluence =
                (static_cast<double>(binIndex) + hashToUnitOpenClosedDouble(hashZero)) * saturationFluence;
            if (arrivalFluence >= maximumFluence) {
                continue;
            }
            const std::uint64_t hashFirst = advanceDeterministicImpactHash(hashZero);
            const std::uint64_t hashSecond = advanceDeterministicImpactHash(hashFirst);
            const std::uint64_t hashThird = advanceDeterministicImpactHash(hashSecond);
            const double craterScaledU = static_cast<double>(tile.tileX) + hashToUnitOpenClosedDouble(hashSecond);
            const double craterScaledV = static_cast<double>(tile.tileY) + hashToUnitOpenClosedDouble(hashThird);
            callback(binIndex, arrivalFluence, hashFirst, hashThird, craterScaledU, craterScaledV);
        }
    }
}

[[nodiscard]] inline bool trySynthesizePreparedMesoscaleCrater(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& craterMaterialCenter,
    const core::Vector3Double& craterWorldCenter, std::uint32_t generationIdentifier, std::uint32_t hintCellIndex,
    double arrivalFluence, double saturationFluence, std::uint64_t hashFourth, double diameterMeters,
    double impactAngleRadians, double gravityMetersPerSecondSquared, ImpactCraterRecord& synthesizedOut,
    PreparedObliqueCraterGeometry& geometryOut, double& burialFillMetersOut,
    std::uint32_t bandIndex = mesoscaleBandCount) noexcept {
    const std::uint32_t ownerCell = locateNearestVoronoiCellFromHint(surfaceGrid, craterWorldCenter, hintCellIndex);
    if (readCellSurfaceGenerationId(catalog, ownerCell) != generationIdentifier) {
        return false;
    }
    const double ownerFluence = readCellMesoscaleBandFluence(catalog, ownerCell, bandIndex);
    const double gardeningRetention =
        evaluateMesoscaleImpactGardeningRetention(ownerFluence - arrivalFluence, saturationFluence);
    if (!(gardeningRetention > 0.0)) {
        return false;
    }

    const std::uint64_t hashFifth = advanceDeterministicImpactHash(hashFourth);
    const double materialAzimuthRadians = 2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(hashFifth);
    const double worldAzimuthRadians =
        spatialIndex.hasAnyMaterialOriginDrift
            ? transportImpactAzimuthRadians(craterMaterialCenter, craterWorldCenter, materialAzimuthRadians)
            : materialAzimuthRadians;

    double burialFillMeters = 0.0;
    double cohortDegradation = 0.0;
    evaluateBurialAndDegradationForBandArrivalFluence(catalog, ownerCell, bandIndex, arrivalFluence, burialFillMeters,
                                                      cohortDegradation);
    const double totalRetention = (1.0 - cohortDegradation) * gardeningRetention;
    if (!(totalRetention > 0.0)) {
        return false;
    }
    const double degradationFraction = std::clamp(1.0 - totalRetention, 0.0, 1.0);
    const std::uint64_t materialMorphologySeed = hashFifth == 0U ? 0x9E3779B97F4A7C15ULL : hashFifth;
    synthesizedOut = synthesizeMesoscaleCraterRecord(craterWorldCenter, diameterMeters, gravityMetersPerSecondSquared,
                                                     burialFillMeters, degradationFraction, ownerCell,
                                                     impactAngleRadians, worldAzimuthRadians, materialMorphologySeed);
    geometryOut = prepareObliqueCraterGeometry(synthesizedOut, gravityMetersPerSecondSquared);
    burialFillMetersOut = burialFillMeters;
    return true;
}

inline void accumulateUnfloodedGardenedRegolith(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, const std::array<std::uint32_t, 3U>* preLocatedVertices,
    const std::array<double, 3U>* preLocatedWeights, bool elevationOnly, ImpactCraterSample& sampleInOut) noexcept {
    const GardenedRegolithEvaluation regolith =
        evaluateImpactGardenedRegolithAtDirection(surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex,
                                                  preLocatedVertices, preLocatedWeights, elevationOnly);
    sampleInOut.elevationDeltaMeters += regolith.elevationDeltaMeters;
    if (!elevationOnly) {
        sampleInOut.boulderCoverage = std::max(sampleInOut.boulderCoverage, regolith.boulderCoverage);
        sampleInOut.ejectaRayIntensity = std::max(sampleInOut.ejectaRayIntensity, regolith.ejectaRayIntensity);
        sampleInOut.brecciaDamageBoost = std::max(sampleInOut.brecciaDamageBoost, regolith.brecciaDamageBoost);
        sampleInOut.regolithRoughnessVariation = regolith.roughnessVariation;
    }
}

// Evaluates ONLY explicit planetary sub-resolution macro craters overlapping nearestCellIndex.
[[nodiscard]] inline ImpactCraterSample evaluateMacroImpactCratersAtDirection(
    const ImpactCraterCatalog& catalog, const ImpactCraterSpatialIndex& spatialIndex,
    const core::Vector3Double& unitDirection, std::uint32_t nearestCellIndex, double minimumMacroDiameterMeters = 0.0,
    bool computeTangentSlopes = true, bool elevationOnly = false) noexcept {
    ImpactCraterSample sample{};
    if (!spatialIndex.hasAnyActiveCraters || catalog.macroCraters.empty() ||
        nearestCellIndex + 1U >= spatialIndex.macroCellOffsets.size()) {
        return sample;
    }
    const std::uint32_t beginOffset = spatialIndex.macroCellOffsets[nearestCellIndex];
    const std::uint32_t endOffset = spatialIndex.macroCellOffsets[nearestCellIndex + 1U];
    const double gravityMetersPerSecondSquared = std::clamp(catalog.referenceGravityMetersPerSecondSquared, 0.1, 100.0);
    double weightedEjectaDepthNumerator = 0.0;
    for (std::uint32_t slot = beginOffset; slot < endOffset; ++slot) {
        const std::uint32_t craterIndex = spatialIndex.macroIndicesByCell[slot];
        if (craterIndex >= catalog.macroCraters.size()) {
            continue;
        }
        if (2.0 * static_cast<double>(catalog.macroCraters[craterIndex].rimRadiusMeters) < minimumMacroDiameterMeters) {
            continue;
        }
        accumulateIndexedMacroCrater(catalog, spatialIndex, craterIndex, unitDirection, gravityMetersPerSecondSquared,
                                     sample, weightedEjectaDepthNumerator, nullptr, computeTangentSlopes,
                                     elevationOnly);
    }
    if (sample.ejectaThicknessMeters > 0.0) {
        sample.excavatedEjectaStrataDepthMeters = weightedEjectaDepthNumerator / sample.ejectaThicknessMeters;
    }
    return sample;
}

// Shared split-cohort prepared crater accumulation used by both per-vertex and region-hoisted evaluation paths.
inline void accumulateSplitCohortPreparedCrater(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry, double burialFillMeters,
    double floodSplitReferenceBurialMeters, const core::Vector3Double& unitDirection, double planetRadiusMeters,
    double gravityMetersPerSecondSquared, ImpactCraterSample& sampleInOut, double& weightedEjectaDepthNumeratorInOut,
    ImpactCraterSample* preFloodSampleOut, double* preFloodWeightedEjectaDepthNumeratorOut, bool computeTangentSlopes,
    bool elevationOnly) noexcept {
    if (preFloodSampleOut != nullptr && preFloodWeightedEjectaDepthNumeratorOut != nullptr &&
        floodSplitReferenceBurialMeters > 0.0 && burialFillMeters > 0.0) {
        const double preFloodWeight =
            evaluateQuinticSmoothstep(0.05, 0.50, burialFillMeters / floodSplitReferenceBurialMeters);
        if (preFloodWeight >= 1.0) {
            accumulatePreparedCraterContribution(crater, geometry, unitDirection, planetRadiusMeters,
                                                 *preFloodSampleOut, *preFloodWeightedEjectaDepthNumeratorOut,
                                                 gravityMetersPerSecondSquared, nullptr, computeTangentSlopes,
                                                 elevationOnly);
        } else if (preFloodWeight <= 0.0) {
            accumulatePreparedCraterContribution(crater, geometry, unitDirection, planetRadiusMeters, sampleInOut,
                                                 weightedEjectaDepthNumeratorInOut, gravityMetersPerSecondSquared,
                                                 nullptr, computeTangentSlopes, elevationOnly);
        } else {
            double radialDistanceMeters = 0.0;
            const CraterProfileEvaluation profile = evaluatePreparedObliqueCraterAtDirection(
                crater, geometry, unitDirection, planetRadiusMeters, &radialDistanceMeters,
                gravityMetersPerSecondSquared, true, 1.0, computeTangentSlopes, elevationOnly);
            if (profile.elevationDeltaMeters != 0.0 ||
                (computeTangentSlopes &&
                 (profile.downrangeSlopeMetersPerMeter != 0.0 || profile.crossrangeSlopeMetersPerMeter != 0.0)) ||
                profile.brecciaDamageBoost != 0.0 || profile.wallTalusFraction != 0.0 ||
                profile.ejectaThicknessMeters != 0.0 || profile.ejectaRayIntensity != 0.0 ||
                profile.boulderCoverage != 0.0) {
                mergeCraterProfileIntoSample(crater, geometry, unitDirection, profile, preFloodWeight,
                                             *preFloodSampleOut, *preFloodWeightedEjectaDepthNumeratorOut, 1.0);
                mergeCraterProfileIntoSample(crater, geometry, unitDirection, profile, 1.0 - preFloodWeight,
                                             sampleInOut, weightedEjectaDepthNumeratorInOut);
            }
        }
    } else {
        accumulatePreparedCraterContribution(crater, geometry, unitDirection, planetRadiusMeters, sampleInOut,
                                             weightedEjectaDepthNumeratorInOut, gravityMetersPerSecondSquared, nullptr,
                                             computeTangentSlopes, elevationOnly);
    }
}

// Accumulates material-bound, generation-aware deterministic mesoscale crater bands [beginBandIndex, endBandIndex).
// When floodSplitReferenceBurialMeters > 0 and preFloodSampleOut != nullptr, splits each crater smoothly into pre-flood
// and post-flood cohorts by burial chronology so older mesoscale topography is flooded jointly with basin flood fills
// while younger post-flood craters punch cleanly into the solidified flood surface.
inline void accumulateMesoscaleImpactBandsAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, std::uint32_t beginBandIndex, std::uint32_t endBandIndex,
    ImpactCraterSample& sampleInOut, double& weightedEjectaDepthNumeratorInOut,
    double floodSplitReferenceBurialMeters = 0.0, ImpactCraterSample* preFloodSampleOut = nullptr,
    double* preFloodWeightedEjectaDepthNumeratorOut = nullptr, bool computeTangentSlopes = true,
    bool elevationOnly = false, const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr,
    const std::array<double, 3U>* preLocatedWeights = nullptr) noexcept {
    const std::uint32_t clampedEndBand = std::min(endBandIndex, mesoscaleBandCount);
    if (beginBandIndex >= clampedEndBand || nearestCellIndex >= spatialIndex.cellMaximumOneRingFluence.size() ||
        !(spatialIndex.cellMaximumOneRingFluence[nearestCellIndex] > 0.0F) ||
        catalog.cellImpactFluencePerSquareKilometer.size() != surfaceGrid.totalCellCount) {
        return;
    }

    const double maximumLocalFluence = static_cast<double>(spatialIndex.cellMaximumOneRingFluence[nearestCellIndex]);
    const double planetRadiusMeters = spatialIndex.planetRadiusMeters;
    const double inversePlanetRadiusMeters = 1.0 / planetRadiusMeters;
    const double gravityMetersPerSecondSquared = std::clamp(catalog.referenceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double chordPaddingFactor = spatialIndex.hasAnyMaterialOriginDrift ? 1.18 : 1.02;
    const auto* preNormalizedOrigins = spatialIndex.cellMaterialOriginUnitDirections.empty()
                                           ? nullptr
                                           : &spatialIndex.cellMaterialOriginUnitDirections;

    // Shoemaker sin^2(15 deg): uniform draws >= grazingUniformThreshold always have impactAngle >= 15 deg
    // (semiMajorFactor == 1.0), deferring std::acos until after distance rejection for 93.3% of slots.
    constexpr double grazingUniformThreshold = 0.06698729810778068;

    std::array<std::uint32_t, 8U> activeGenerations{};
    const std::uint32_t generationCount =
        collectOneRingActiveSurfaceGenerations(surfaceGrid, catalog, nearestCellIndex, activeGenerations);
    std::array<CubeSphereTileKey, 9U> neighborTiles{};

    for (std::uint32_t generationSlot = 0U; generationSlot < generationCount; ++generationSlot) {
        const std::uint32_t generationIdentifier = activeGenerations[generationSlot];
        const core::Vector3Double materialDirection = evaluateWorldToMaterialDirectionForGeneration(
            surfaceGrid, catalog, unitDirection, nearestCellIndex, generationIdentifier,
            spatialIndex.hasAnyMaterialOriginDrift, preNormalizedOrigins, preLocatedVertices, preLocatedWeights);
        const CubeSphereFaceCoordinate faceCoordinate = projectUnitDirectionToCubeSphereFace(materialDirection);
        const std::uint64_t generationSeed =
            catalog.bombardmentSeed ^ (static_cast<std::uint64_t>(generationIdentifier) * 0xBF58476D1CE4E5B9ULL);

        for (std::uint32_t bandIndex = beginBandIndex; bandIndex < clampedEndBand; ++bandIndex) {
            const std::uint32_t gridResolution = spatialIndex.mesoscaleBandGridResolutions[bandIndex];
            if (gridResolution == 0U) {
                continue;
            }
            const double maximumLocalBandFluence =
                nearestCellIndex < spatialIndex.cellMaximumOneRingBandFluence.size()
                    ? static_cast<double>(spatialIndex.cellMaximumOneRingBandFluence[nearestCellIndex][bandIndex])
                    : maximumLocalFluence;
            if (!(maximumLocalBandFluence > 0.0)) {
                continue;
            }
            const auto tileCoordinate = quantizeCubeSphereFaceCoordinate(faceCoordinate, gridResolution);
            const std::uint32_t tileCount =
                collectCubeSphereNeighborTiles(tileCoordinate, gridResolution, neighborTiles);
            const MesoscaleBandTileMetrics metrics =
                computeMesoscaleBandTileMetrics(bandIndex, gridResolution, planetRadiusMeters, chordPaddingFactor);
            std::array<std::uint64_t, maximumOneRingActiveFluenceBinCount> activeFluenceBins{};
            const std::uint32_t activeFluenceBinCount =
                collectOneRingActiveFluenceBins(surfaceGrid, catalog, nearestCellIndex, generationIdentifier,
                                                metrics.saturationFluence, activeFluenceBins, bandIndex);
            if (activeFluenceBinCount == 0U) {
                continue;
            }
            const double queryScaledU = static_cast<double>(tileCoordinate.tileX) + tileCoordinate.localFractionX;
            const double queryScaledV = static_cast<double>(tileCoordinate.tileY) + tileCoordinate.localFractionY;

            for (std::uint32_t tileCursor = 0U; tileCursor < tileCount; ++tileCursor) {
                const auto& tile = neighborTiles[tileCursor];
                const bool sameFaceAsQuery = (tile.faceIndex == tileCoordinate.faceIndex);
                if (sameFaceAsQuery && !passesSameFaceTileBoundingBox(queryScaledU, queryScaledV, tile.tileX,
                                                                      tile.tileY, metrics.bandMaximumTileSpanSquared)) {
                    continue;
                }
                forEachActiveMesoscaleTileSlot(
                    tile, generationSeed, bandIndex,
                    std::span<const std::uint64_t>(activeFluenceBins.data(), activeFluenceBinCount),
                    metrics.saturationFluence, maximumLocalBandFluence,
                    [&](std::uint64_t /*binIndex*/, double arrivalFluence, std::uint64_t hashFirst,
                        std::uint64_t hashThird, double craterScaledU, double craterScaledV) noexcept {
                        const double deltaTileU = craterScaledU - queryScaledU;
                        const double deltaTileV = craterScaledV - queryScaledV;
                        const double deltaTileSquared = deltaTileU * deltaTileU + deltaTileV * deltaTileV;
                        if (sameFaceAsQuery && deltaTileSquared >= metrics.bandMaximumTileSpanSquared) {
                            return;
                        }

                        const std::uint64_t hashFourth = advanceDeterministicImpactHash(hashThird);
                        const double uniformDiameter =
                            std::clamp(hashToUnitOpenClosedDouble(hashFirst), 1.0e-12, 1.0 - 1.0e-12);
                        const double inverseDiameterSquared = metrics.inverseMinimumDiameterSquared +
                                                              uniformDiameter * metrics.inverseDiameterSquaredSpan;
                        const double uniformAngle = hashToUnitOpenClosedDouble(hashFourth);
                        const bool isGrazingAngle = uniformAngle < grazingUniformThreshold;
                        if (sameFaceAsQuery && !isGrazingAngle &&
                            deltaTileSquared * inverseDiameterSquared >= metrics.circularTileRadiusCoefficientSquared) {
                            return;
                        }

                        const double diameterMeters =
                            std::clamp(1.0 / std::sqrt(inverseDiameterSquared), metrics.minimumDiameterMeters,
                                       metrics.maximumDiameterMeters);
                        const double impactAngleRadians = sampleShoemakerImpactAngleRadians(uniformAngle);
                        const double semiMajorFactor =
                            isGrazingAngle ? computeObliqueCraterSemiMajorFactor(impactAngleRadians) : 1.0;
                        const double maximumOuterRadiusMeters =
                            0.5 * diameterMeters * simpleEjectaOuterRadiusMultiple * semiMajorFactor;

                        if (sameFaceAsQuery) {
                            const double maximumTileSpan =
                                maximumOuterRadiusMeters * metrics.inverseConservativeTileWidth * chordPaddingFactor;
                            if (deltaTileSquared >= maximumTileSpan * maximumTileSpan) {
                                return;
                            }
                        }

                        const double centerU = -1.0 + 2.0 * craterScaledU * metrics.inverseResolution;
                        const double centerV = -1.0 + 2.0 * craterScaledV * metrics.inverseResolution;
                        const core::Vector3Double craterMaterialCenter =
                            cubeSphereCoordinateToUnitDirection(tile.faceIndex, centerU, centerV);

                        const double deltaX = materialDirection.coordinateX - craterMaterialCenter.coordinateX;
                        const double deltaY = materialDirection.coordinateY - craterMaterialCenter.coordinateY;
                        const double deltaZ = materialDirection.coordinateZ - craterMaterialCenter.coordinateZ;
                        const double chordSquared = deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ;
                        const double maximumChord =
                            (maximumOuterRadiusMeters * inversePlanetRadiusMeters) * chordPaddingFactor;
                        if (chordSquared >= maximumChord * maximumChord) {
                            return;
                        }

                        const core::Vector3Double craterWorldCenter = mapMaterialDirectionToWorldDirection(
                            surfaceGrid, catalog, craterMaterialCenter, generationIdentifier, nearestCellIndex,
                            spatialIndex.hasAnyMaterialOriginDrift, preNormalizedOrigins);
                        if (spatialIndex.hasAnyMaterialOriginDrift) {
                            const double worldDeltaX = unitDirection.coordinateX - craterWorldCenter.coordinateX;
                            const double worldDeltaY = unitDirection.coordinateY - craterWorldCenter.coordinateY;
                            const double worldDeltaZ = unitDirection.coordinateZ - craterWorldCenter.coordinateZ;
                            const double worldChordSquared =
                                worldDeltaX * worldDeltaX + worldDeltaY * worldDeltaY + worldDeltaZ * worldDeltaZ;
                            const double maximumWorldChord = maximumOuterRadiusMeters * inversePlanetRadiusMeters;
                            if (worldChordSquared >= maximumWorldChord * maximumWorldChord * 1.02) {
                                return;
                            }
                        }
                        ImpactCraterRecord synthesized{};
                        PreparedObliqueCraterGeometry geometry{};
                        double burialFillMeters = 0.0;
                        if (!trySynthesizePreparedMesoscaleCrater(
                                surfaceGrid, catalog, spatialIndex, craterMaterialCenter, craterWorldCenter,
                                generationIdentifier, nearestCellIndex, arrivalFluence, metrics.saturationFluence,
                                hashFourth, diameterMeters, impactAngleRadians, gravityMetersPerSecondSquared,
                                synthesized, geometry, burialFillMeters, bandIndex)) {
                            return;
                        }
                        accumulateSplitCohortPreparedCrater(
                            synthesized, geometry, burialFillMeters, floodSplitReferenceBurialMeters, unitDirection,
                            planetRadiusMeters, gravityMetersPerSecondSquared, sampleInOut,
                            weightedEjectaDepthNumeratorInOut, preFloodSampleOut,
                            preFloodWeightedEjectaDepthNumeratorOut, computeTangentSlopes, elevationOnly);
                    });
            }
        }
    }
}

// Applies a single flooded basin's commutative interior free-surface constraint onto running pre-flood clamp outputs.
inline void applySingleInteriorFloodConstraint(const InteriorCraterFloodConstraint& constraint,
                                               double preFloodElevationDeltaMeters,
                                               double& clampedElevationDeltaMetersInOut, double& exposureMaskInOut,
                                               double& slopeMultiplierInOut) noexcept {
    const double weight = std::clamp(constraint.interiorFloodWeight, 0.0, 1.0);
    if (!(weight > 0.0)) {
        return;
    }
    const double floodHead = constraint.floodHeadAboveUnburiedMeters;
    const double fillet = std::max(constraint.shorelineFilletMeters, 0.0);
    double floodedWithPreFlood = 0.0;
    double floodedSlopeMultiplier = 1.0;
    evaluateCompactSmoothMaximum(preFloodElevationDeltaMeters - floodHead, 1.0, 0.0, fillet, floodedWithPreFlood,
                                 floodedSlopeMultiplier);
    double floodedBaseline = 0.0;
    double unusedBaselineDerivative = 1.0;
    evaluateCompactSmoothMaximum(-floodHead, 1.0, 0.0, fillet, floodedBaseline, unusedBaselineDerivative);
    const double candidateDelta =
        (1.0 - weight) * preFloodElevationDeltaMeters + weight * (floodedWithPreFlood - floodedBaseline);
    if (preFloodElevationDeltaMeters >= 0.0) {
        clampedElevationDeltaMetersInOut = std::min(clampedElevationDeltaMetersInOut, candidateDelta);
    } else {
        clampedElevationDeltaMetersInOut = std::max(clampedElevationDeltaMetersInOut, candidateDelta);
    }
    const double candidateExposure =
        1.0 - weight * (1.0 - evaluateQuinticSmoothstep(0.0, std::max(fillet, 1.0e-6),
                                                        preFloodElevationDeltaMeters - floodHead));
    exposureMaskInOut = std::min(exposureMaskInOut, candidateExposure);
    slopeMultiplierInOut = std::min(slopeMultiplierInOut, (1.0 - weight) + weight * floodedSlopeMultiplier);
}

// Evaluates exact commutative interior flood-surface clamping of pre-flood elevation delta across ALL overlapping
// flooded macro crater bowls (zero fixed cap: inline stack storage for <= 8 basins + overflow vector for 9+):
// guarantees C^2 shoreline continuity for a single flooded basin, C^0 order-independent clamping for any number of
// overlapping flooded basins, zero sub-surface dips at any flood depth, and smooth optical/slope masking.
inline void applyActiveInteriorFloodConstraints(
    const std::array<InteriorCraterFloodConstraint, 8U>& inlineFloodConstraints, std::uint32_t inlineFloodCount,
    const std::vector<InteriorCraterFloodConstraint>& overflowFloodConstraints, double preFloodElevationDeltaMeters,
    double& clampedElevationDeltaMetersOut, double& exposureMaskOut, double& slopeMultiplierOut) noexcept {
    clampedElevationDeltaMetersOut = preFloodElevationDeltaMeters;
    exposureMaskOut = 1.0;
    slopeMultiplierOut = 1.0;
    for (std::uint32_t floodIndex = 0U; floodIndex < inlineFloodCount; ++floodIndex) {
        applySingleInteriorFloodConstraint(inlineFloodConstraints[floodIndex], preFloodElevationDeltaMeters,
                                           clampedElevationDeltaMetersOut, exposureMaskOut, slopeMultiplierOut);
    }
    for (const auto& constraint : overflowFloodConstraints) {
        applySingleInteriorFloodConstraint(constraint, preFloodElevationDeltaMeters, clampedElevationDeltaMetersOut,
                                           exposureMaskOut, slopeMultiplierOut);
    }
}

inline void mergeFloodedPreFloodAndPostFloodSamples(
    const ImpactCraterSample& preFloodMesoscaleSample, double preFloodWeightedEjectaDepthNumerator,
    const GardenedRegolithEvaluation& totalRegolith, const GardenedRegolithEvaluation& postFloodRegolith,
    double clampedPreFloodElevationDeltaMeters, double preFloodExposureMask, double preFloodSlopeMultiplier,
    ImpactCraterSample& sampleInOut, double& weightedEjectaDepthNumeratorInOut) noexcept {
    const auto blendMaximumChannel = [preFloodExposureMask](double postValue, double unfloodedValue) noexcept {
        const double clampedUnflooded = std::max(postValue, unfloodedValue);
        return postValue + preFloodExposureMask * (clampedUnflooded - postValue);
    };
    sampleInOut.elevationDeltaMeters += clampedPreFloodElevationDeltaMeters + postFloodRegolith.elevationDeltaMeters;
    sampleInOut.tangentGradientX += preFloodMesoscaleSample.tangentGradientX * preFloodSlopeMultiplier;
    sampleInOut.tangentGradientY += preFloodMesoscaleSample.tangentGradientY * preFloodSlopeMultiplier;
    sampleInOut.tangentGradientZ += preFloodMesoscaleSample.tangentGradientZ * preFloodSlopeMultiplier;
    sampleInOut.excavationDepthMeters =
        blendMaximumChannel(sampleInOut.excavationDepthMeters, preFloodMesoscaleSample.excavationDepthMeters);
    sampleInOut.exposedOpticalExcavationDepthMeters = blendMaximumChannel(
        sampleInOut.exposedOpticalExcavationDepthMeters, preFloodMesoscaleSample.exposedOpticalExcavationDepthMeters);
    sampleInOut.wallTalusFraction =
        blendMaximumChannel(sampleInOut.wallTalusFraction, preFloodMesoscaleSample.wallTalusFraction);
    sampleInOut.ejectaThicknessMeters += preFloodMesoscaleSample.ejectaThicknessMeters * preFloodExposureMask;
    weightedEjectaDepthNumeratorInOut += preFloodWeightedEjectaDepthNumerator * preFloodExposureMask;

    const double blendedRegolithBoulders =
        blendMaximumChannel(postFloodRegolith.boulderCoverage, totalRegolith.boulderCoverage);
    const double blendedRegolithRays =
        blendMaximumChannel(postFloodRegolith.ejectaRayIntensity, totalRegolith.ejectaRayIntensity);
    const double blendedRegolithBreccia =
        blendMaximumChannel(postFloodRegolith.brecciaDamageBoost, totalRegolith.brecciaDamageBoost);
    sampleInOut.boulderCoverage =
        std::max(blendMaximumChannel(sampleInOut.boulderCoverage, preFloodMesoscaleSample.boulderCoverage),
                 blendedRegolithBoulders);
    sampleInOut.ejectaRayIntensity =
        std::max(blendMaximumChannel(sampleInOut.ejectaRayIntensity, preFloodMesoscaleSample.ejectaRayIntensity),
                 blendedRegolithRays);
    sampleInOut.brecciaDamageBoost =
        std::max(blendMaximumChannel(sampleInOut.brecciaDamageBoost, preFloodMesoscaleSample.brecciaDamageBoost),
                 blendedRegolithBreccia);
    sampleInOut.regolithRoughnessVariation =
        std::clamp(postFloodRegolith.roughnessVariation +
                       preFloodExposureMask * (totalRegolith.roughnessVariation - postFloodRegolith.roughnessVariation),
                   -1.0, 1.0);
}

inline void accumulateMacroCratersAndFloodConstraints(
    const ImpactCraterCatalog& catalog, const ImpactCraterSpatialIndex& spatialIndex,
    const core::Vector3Double& unitDirection, std::uint32_t nearestCellIndex, double gravityMetersPerSecondSquared,
    ImpactCraterSample& sampleInOut, double& weightedEjectaDepthNumeratorInOut,
    std::array<InteriorCraterFloodConstraint, 8U>& inlineFloodConstraintsOut, std::uint32_t& inlineFloodCountOut,
    std::vector<InteriorCraterFloodConstraint>& overflowFloodConstraintsOut, double& referenceFloodBurialMetersOut,
    bool computeTangentSlopes = true, bool elevationOnly = false) {
    inlineFloodCountOut = 0U;
    overflowFloodConstraintsOut.clear();
    referenceFloodBurialMetersOut = 0.0;
    if (catalog.macroCraters.empty() || nearestCellIndex + 1U >= spatialIndex.macroCellOffsets.size()) {
        return;
    }
    const std::uint32_t beginOffset = spatialIndex.macroCellOffsets[nearestCellIndex];
    const std::uint32_t endOffset = spatialIndex.macroCellOffsets[nearestCellIndex + 1U];
    for (std::uint32_t slot = beginOffset; slot < endOffset; ++slot) {
        const std::uint32_t craterIndex = spatialIndex.macroIndicesByCell[slot];
        if (craterIndex >= catalog.macroCraters.size()) {
            continue;
        }
        InteriorCraterFloodConstraint floodConstraint{};
        accumulateIndexedMacroCrater(catalog, spatialIndex, craterIndex, unitDirection, gravityMetersPerSecondSquared,
                                     sampleInOut, weightedEjectaDepthNumeratorInOut, &floodConstraint,
                                     computeTangentSlopes, elevationOnly);
        if (floodConstraint.interiorFloodWeight > 0.0) {
            if (inlineFloodCountOut < inlineFloodConstraintsOut.size()) {
                inlineFloodConstraintsOut[inlineFloodCountOut++] = floodConstraint;
            } else {
                overflowFloodConstraintsOut.push_back(floodConstraint);
            }
            referenceFloodBurialMetersOut =
                std::max(referenceFloodBurialMetersOut, floodConstraint.craterBurialDepthMeters);
        }
    }
}

inline void finalizeFloodedCraterSample(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, const std::array<std::uint32_t, 3U>* preLocatedVertices,
    const std::array<double, 3U>* preLocatedWeights, bool includeGardenedRegolith,
    const std::array<InteriorCraterFloodConstraint, 8U>& inlineFloodConstraints, std::uint32_t inlineFloodCount,
    const std::vector<InteriorCraterFloodConstraint>& overflowFloodConstraints, double referenceFloodBurialMeters,
    const ImpactCraterSample& preFloodMesoscaleSample, double preFloodWeightedEjectaDepthNumerator,
    ImpactCraterSample& sampleInOut, double& weightedEjectaDepthNumeratorInOut, bool elevationOnly = false) noexcept {
    GardenedRegolithEvaluation totalRegolith{};
    GardenedRegolithEvaluation postFloodRegolith{};
    if (includeGardenedRegolith) {
        evaluateChronologicalImpactGardenedRegolithAtDirection(
            surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex, referenceFloodBurialMeters,
            totalRegolith, postFloodRegolith, preLocatedVertices, preLocatedWeights, elevationOnly);
    }
    const double preFloodRegolithElevationDelta =
        totalRegolith.elevationDeltaMeters - postFloodRegolith.elevationDeltaMeters;
    const double preFloodElevationDelta = preFloodMesoscaleSample.elevationDeltaMeters + preFloodRegolithElevationDelta;
    double clampedPreFloodElevation = 0.0;
    double preFloodExposureMask = 1.0;
    double preFloodSlopeMultiplier = 1.0;
    applyActiveInteriorFloodConstraints(inlineFloodConstraints, inlineFloodCount, overflowFloodConstraints,
                                        preFloodElevationDelta, clampedPreFloodElevation, preFloodExposureMask,
                                        preFloodSlopeMultiplier);
    mergeFloodedPreFloodAndPostFloodSamples(preFloodMesoscaleSample, preFloodWeightedEjectaDepthNumerator,
                                            totalRegolith, postFloodRegolith, clampedPreFloodElevation,
                                            preFloodExposureMask, preFloodSlopeMultiplier, sampleInOut,
                                            weightedEjectaDepthNumeratorInOut);
}

[[nodiscard]] inline ImpactCraterSample evaluateImpactCraterBandsAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, std::uint32_t endBandIndex, bool includeGardenedRegolith,
    bool computeTangentSlopes = true, bool elevationOnly = false,
    const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr,
    const std::array<double, 3U>* preLocatedWeights = nullptr) noexcept {
    ImpactCraterSample sample{};
    if (!spatialIndex.hasAnyActiveCraters || nearestCellIndex >= surfaceGrid.totalCellCount) {
        return sample;
    }

    const double gravityMetersPerSecondSquared = std::clamp(catalog.referenceGravityMetersPerSecondSquared, 0.1, 100.0);
    double weightedEjectaDepthNumerator = 0.0;
    std::array<InteriorCraterFloodConstraint, 8U> inlineFloodConstraints{};
    std::uint32_t inlineFloodCount = 0U;
    std::vector<InteriorCraterFloodConstraint> overflowFloodConstraints;
    double referenceFloodBurialMeters = 0.0;
    accumulateMacroCratersAndFloodConstraints(catalog, spatialIndex, unitDirection, nearestCellIndex,
                                              gravityMetersPerSecondSquared, sample, weightedEjectaDepthNumerator,
                                              inlineFloodConstraints, inlineFloodCount, overflowFloodConstraints,
                                              referenceFloodBurialMeters, computeTangentSlopes, elevationOnly);

    if (inlineFloodCount == 0U) {
        accumulateMesoscaleImpactBandsAtDirection(surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex,
                                                  0U, endBandIndex, sample, weightedEjectaDepthNumerator, 0.0, nullptr,
                                                  nullptr, computeTangentSlopes, elevationOnly, preLocatedVertices,
                                                  preLocatedWeights);
        if (includeGardenedRegolith) {
            accumulateUnfloodedGardenedRegolith(surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex,
                                                preLocatedVertices, preLocatedWeights, elevationOnly, sample);
        }
    } else {
        ImpactCraterSample preFloodMesoscaleSample{};
        double preFloodWeightedEjectaDepthNumerator = 0.0;
        accumulateMesoscaleImpactBandsAtDirection(surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex,
                                                  0U, endBandIndex, sample, weightedEjectaDepthNumerator,
                                                  referenceFloodBurialMeters, &preFloodMesoscaleSample,
                                                  &preFloodWeightedEjectaDepthNumerator, computeTangentSlopes,
                                                  elevationOnly, preLocatedVertices, preLocatedWeights);
        finalizeFloodedCraterSample(
            surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex, preLocatedVertices, preLocatedWeights,
            includeGardenedRegolith, inlineFloodConstraints, inlineFloodCount, overflowFloodConstraints,
            referenceFloodBurialMeters, preFloodMesoscaleSample, preFloodWeightedEjectaDepthNumerator, sample,
            weightedEjectaDepthNumerator, elevationOnly);
    }

    if (sample.ejectaThicknessMeters > 0.0) {
        sample.excavatedEjectaStrataDepthMeters = weightedEjectaDepthNumerator / sample.ejectaThicknessMeters;
    }
    return sample;
}

// Evaluates explicit macro craters plus Band 0 (4-30 km) mesoscale craters for far Base LOD (>64 km) so Stage A
// cross-fades seamlessly into the planetary horizon without a 64 km polka-dot spotlight cutoff.
[[nodiscard]] inline ImpactCraterSample evaluateMacroAndBandZeroImpactCratersAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, bool computeTangentSlopes = true, bool elevationOnly = false) noexcept {
    return evaluateImpactCraterBandsAtDirection(surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex, 1U,
                                                false, computeTangentSlopes, elevationOnly);
}

// Evaluates the COMPLETE authoritative impact crater field (explicit macro craters + all 5 material-bound mesoscale
// bands 40 m - 30 km + fluence-gated gardened regolith) with C^0 continuity across Delaunay edges, remelt boundaries,
// and cube faces (and C^1 continuity on individual smooth crater profiles), flooding older topography jointly with
// basin flood fills while preserving younger post-flood cratering and regolith gardening chronologically.
[[nodiscard]] inline ImpactCraterSample evaluateImpactCraterCatalogAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, bool computeTangentSlopes = true, bool elevationOnly = false,
    const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr,
    const std::array<double, 3U>* preLocatedWeights = nullptr) noexcept {
    return evaluateImpactCraterBandsAtDirection(surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex,
                                                mesoscaleBandCount, true, computeTangentSlopes, elevationOnly,
                                                preLocatedVertices, preLocatedWeights);
}

} // namespace derivean::simulation::crustalImpacts
