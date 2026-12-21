// Cohesive impact crater catalog point evaluator (~510 lines): combines explicit macro craters with material-bound,
// multi-generation Neukum-Ivanov-Hartmann (2001) mesoscale bands (40 m-30 km), unified chronological basin flood-fill
// clamping across pre-flood mesoscale & gardened regolith topography, and post-flood regolith gardening.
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
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::simulation::crustalImpacts {

inline constexpr std::array<double, mesoscaleBandCount> mesoscaleBandMinimumDiameterMeters{4000.0, 1200.0, 400.0, 130.0,
                                                                                           40.0};
inline constexpr std::array<double, mesoscaleBandCount> mesoscaleBandMaximumDiameterMeters{30000.0, 4000.0, 1200.0,
                                                                                           400.0, 130.0};
inline constexpr std::array<double, mesoscaleBandCount> mesoscaleBandSaturationFluence{0.0132, 0.0170, 0.0042, 0.0020,
                                                                                       0.0012};

// Evaluates ONLY explicit planetary sub-resolution macro craters overlapping nearestCellIndex.
[[nodiscard]] inline ImpactCraterSample evaluateMacroImpactCratersAtDirection(
    const ImpactCraterCatalog& catalog, const ImpactCraterSpatialIndex& spatialIndex,
    const core::Vector3Double& unitDirection, std::uint32_t nearestCellIndex,
    double minimumMacroDiameterMeters = 0.0) noexcept {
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
        const auto& crater = catalog.macroCraters[craterIndex];
        if (2.0 * static_cast<double>(crater.rimRadiusMeters) < minimumMacroDiameterMeters) {
            continue;
        }
        accumulateSingleCraterContribution(crater, unitDirection, spatialIndex.planetRadiusMeters, sample,
                                           weightedEjectaDepthNumerator, gravityMetersPerSecondSquared);
    }
    if (sample.ejectaThicknessMeters > 0.0) {
        sample.excavatedEjectaStrataDepthMeters = weightedEjectaDepthNumerator / sample.ejectaThicknessMeters;
    }
    return sample;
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
    double* preFloodWeightedEjectaDepthNumeratorOut = nullptr) noexcept {
    const std::uint32_t clampedEndBand = std::min(endBandIndex, mesoscaleBandCount);
    if (beginBandIndex >= clampedEndBand || nearestCellIndex >= spatialIndex.cellMaximumOneRingFluence.size() ||
        !(spatialIndex.cellMaximumOneRingFluence[nearestCellIndex] > 0.0F) ||
        catalog.cellImpactFluencePerSquareKilometer.size() != surfaceGrid.totalCellCount) {
        return;
    }

    const double maximumLocalFluence = static_cast<double>(spatialIndex.cellMaximumOneRingFluence[nearestCellIndex]);
    const double planetRadiusMeters = spatialIndex.planetRadiusMeters;
    const double gravityMetersPerSecondSquared = std::clamp(catalog.referenceGravityMetersPerSecondSquared, 0.1, 100.0);
    const double chordPaddingFactor = spatialIndex.hasAnyMaterialOriginDrift ? 1.18 : 1.02;

    std::array<std::uint32_t, 8U> activeGenerations{};
    const std::uint32_t generationCount =
        collectOneRingActiveSurfaceGenerations(surfaceGrid, catalog, nearestCellIndex, activeGenerations);
    std::array<CubeSphereTileKey, 9U> neighborTiles{};

    for (std::uint32_t generationSlot = 0U; generationSlot < generationCount; ++generationSlot) {
        const std::uint32_t generationId = activeGenerations[generationSlot];
        const core::Vector3Double materialDirection =
            evaluateWorldToMaterialDirectionForGeneration(surfaceGrid, catalog, unitDirection, nearestCellIndex,
                                                          generationId, spatialIndex.hasAnyMaterialOriginDrift);
        const CubeSphereFaceCoordinate faceCoordinate = projectUnitDirectionToCubeSphereFace(materialDirection);
        const std::uint64_t generationSeed =
            catalog.bombardmentSeed ^ (static_cast<std::uint64_t>(generationId) * 0xBF58476D1CE4E5B9ULL);

        for (std::uint32_t bandIndex = beginBandIndex; bandIndex < clampedEndBand; ++bandIndex) {
            const std::uint32_t gridResolution = spatialIndex.mesoscaleBandGridResolutions[bandIndex];
            if (gridResolution == 0U) {
                continue;
            }
            const auto tileCoordinate = quantizeCubeSphereFaceCoordinate(faceCoordinate, gridResolution);
            const std::uint32_t tileCount =
                collectCubeSphereNeighborTiles(tileCoordinate, gridResolution, neighborTiles);
            const double inverseResolution = 1.0 / static_cast<double>(gridResolution);
            const double minimumDiameter = mesoscaleBandMinimumDiameterMeters[bandIndex];
            const double maximumDiameter = mesoscaleBandMaximumDiameterMeters[bandIndex];
            const double saturationFluence = mesoscaleBandSaturationFluence[bandIndex];
            std::array<std::uint64_t, maximumOneRingActiveFluenceBinCount> activeFluenceBins{};
            const std::uint32_t activeFluenceBinCount = collectOneRingActiveFluenceBins(
                surfaceGrid, catalog, nearestCellIndex, generationId, saturationFluence, activeFluenceBins);
            if (activeFluenceBinCount == 0U) {
                continue;
            }
            const double inverseMinimumDiameterSquared = 1.0 / (minimumDiameter * minimumDiameter);
            const double inverseMaximumDiameterSquared = 1.0 / (maximumDiameter * maximumDiameter);
            const double inverseDiameterSquaredSpan = inverseMaximumDiameterSquared - inverseMinimumDiameterSquared;
            const double conservativeTileWidthMeters = 0.92 * planetRadiusMeters * inverseResolution;
            const double inverseConservativeTileWidth = 1.0 / conservativeTileWidthMeters;
            const double maximumObliqueFactor = computeMaximumObliqueBoundingRadiusFactor();
            const double bandMaximumTileSpan =
                (0.5 * maximumDiameter * simpleEjectaOuterRadiusMultiple * maximumObliqueFactor) *
                inverseConservativeTileWidth * chordPaddingFactor;
            const double bandMaximumTileSpanSquared = bandMaximumTileSpan * bandMaximumTileSpan;
            const double queryScaledU = static_cast<double>(tileCoordinate.tileX) + tileCoordinate.localFractionX;
            const double queryScaledV = static_cast<double>(tileCoordinate.tileY) + tileCoordinate.localFractionY;

            for (std::uint32_t tileCursor = 0U; tileCursor < tileCount; ++tileCursor) {
                const auto& tile = neighborTiles[tileCursor];
                const bool sameFaceAsQuery = (tile.faceIndex == tileCoordinate.faceIndex);
                const std::uint64_t tileKeySeed =
                    generationSeed ^ (static_cast<std::uint64_t>(bandIndex + 1U) * 0x9E3779B97F4A7C15ULL) ^
                    (static_cast<std::uint64_t>(tile.faceIndex) << 48U) ^
                    (static_cast<std::uint64_t>(tile.tileX) << 24U) ^ static_cast<std::uint64_t>(tile.tileY);

                for (std::uint32_t binCursor = 0U; binCursor < activeFluenceBinCount; ++binCursor) {
                    const std::uint64_t binIndex = activeFluenceBins[binCursor];
                    const std::uint64_t binTileSeed = tileKeySeed ^ (binIndex * 0x94D049BB133111EBULL);
                    for (std::uint32_t slotIndex = 0U; slotIndex < mesoscaleSlotsPerFluenceBin; ++slotIndex) {
                        const std::uint64_t hashZero =
                            advanceDeterministicImpactHash(binTileSeed ^ (slotIndex * 0xD1B54A32D192ED03ULL));
                        const double arrivalFluence =
                            (static_cast<double>(binIndex) + hashToUnitOpenClosedDouble(hashZero)) * saturationFluence;
                        if (arrivalFluence >= maximumLocalFluence) {
                            continue;
                        }

                        const std::uint64_t hashFirst = advanceDeterministicImpactHash(hashZero);
                        const std::uint64_t hashSecond = advanceDeterministicImpactHash(hashFirst);
                        const std::uint64_t hashThird = advanceDeterministicImpactHash(hashSecond);
                        const std::uint64_t hashFourth = advanceDeterministicImpactHash(hashThird);
                        const double craterScaledU =
                            static_cast<double>(tile.tileX) + hashToUnitOpenClosedDouble(hashSecond);
                        const double craterScaledV =
                            static_cast<double>(tile.tileY) + hashToUnitOpenClosedDouble(hashThird);
                        const double deltaTileU = craterScaledU - queryScaledU;
                        const double deltaTileV = craterScaledV - queryScaledV;
                        const double deltaTileSquared = deltaTileU * deltaTileU + deltaTileV * deltaTileV;
                        if (sameFaceAsQuery && deltaTileSquared >= bandMaximumTileSpanSquared) {
                            continue;
                        }

                        const double uniformDiameter =
                            std::clamp(hashToUnitOpenClosedDouble(hashFirst), 1.0e-12, 1.0 - 1.0e-12);
                        const double diameterMeters =
                            std::clamp(1.0 / std::sqrt(inverseMinimumDiameterSquared +
                                                       uniformDiameter * inverseDiameterSquaredSpan),
                                       minimumDiameter, maximumDiameter);
                        const double impactAngleRadians =
                            sampleShoemakerImpactAngleRadians(hashToUnitOpenClosedDouble(hashFourth));
                        const double semiMajorFactor = computeObliqueCraterSemiMajorFactor(impactAngleRadians);
                        const double maximumOuterRadiusMeters =
                            0.5 * diameterMeters * simpleEjectaOuterRadiusMultiple * semiMajorFactor;

                        if (sameFaceAsQuery) {
                            const double maximumTileSpan =
                                maximumOuterRadiusMeters * inverseConservativeTileWidth * chordPaddingFactor;
                            if (deltaTileSquared >= maximumTileSpan * maximumTileSpan) {
                                continue;
                            }
                        }

                        const double centerU = -1.0 + 2.0 * craterScaledU * inverseResolution;
                        const double centerV = -1.0 + 2.0 * craterScaledV * inverseResolution;
                        const core::Vector3Double craterMaterialCenter =
                            cubeSphereCoordinateToUnitDirection(tile.faceIndex, centerU, centerV);

                        const double deltaX = materialDirection.coordinateX - craterMaterialCenter.coordinateX;
                        const double deltaY = materialDirection.coordinateY - craterMaterialCenter.coordinateY;
                        const double deltaZ = materialDirection.coordinateZ - craterMaterialCenter.coordinateZ;
                        const double chordSquared = deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ;
                        const double maximumChord =
                            (maximumOuterRadiusMeters / planetRadiusMeters) * chordPaddingFactor;
                        if (chordSquared >= maximumChord * maximumChord) {
                            continue;
                        }

                        const core::Vector3Double craterWorldCenter = mapMaterialDirectionToWorldDirection(
                            surfaceGrid, catalog, craterMaterialCenter, generationId, nearestCellIndex,
                            spatialIndex.hasAnyMaterialOriginDrift);
                        const std::uint32_t ownerCell =
                            locateNearestVoronoiCellFromHint(surfaceGrid, craterWorldCenter, nearestCellIndex);
                        if (readCellSurfaceGenerationId(catalog, ownerCell) != generationId) {
                            continue;
                        }
                        const double ownerFluence =
                            static_cast<double>(catalog.cellImpactFluencePerSquareKilometer[ownerCell]);
                        const double elapsedFluence = ownerFluence - arrivalFluence;
                        const double gardeningRetention =
                            evaluateMesoscaleImpactGardeningRetention(elapsedFluence, saturationFluence);
                        if (!(gardeningRetention > 0.0)) {
                            continue;
                        }

                        const std::uint64_t hashFifth = advanceDeterministicImpactHash(hashFourth);
                        const double materialAzimuthRadians =
                            2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(hashFifth);
                        const double worldAzimuthRadians =
                            spatialIndex.hasAnyMaterialOriginDrift
                                ? transportImpactAzimuthRadians(craterMaterialCenter, craterWorldCenter,
                                                                materialAzimuthRadians)
                                : materialAzimuthRadians;

                        const double burialFillMeters =
                            evaluateBurialFillForArrivalFluence(catalog, ownerCell, arrivalFluence);
                        const double cohortDegradation =
                            evaluateDegradationForArrivalFluence(catalog, ownerCell, arrivalFluence);
                        const double totalRetention = (1.0 - cohortDegradation) * gardeningRetention;
                        if (!(totalRetention > 0.0)) {
                            continue;
                        }
                        const double degradationFraction = std::clamp(1.0 - totalRetention, 0.0, 1.0);

                        const std::uint64_t materialMorphologySeed =
                            hashFifth == 0U ? 0x9E3779B97F4A7C15ULL : hashFifth;
                        const ImpactCraterRecord synthesized = synthesizeMesoscaleCraterRecord(
                            craterWorldCenter, diameterMeters, gravityMetersPerSecondSquared, burialFillMeters,
                            degradationFraction, ownerCell, impactAngleRadians, worldAzimuthRadians,
                            materialMorphologySeed);
                        if (preFloodSampleOut != nullptr && preFloodWeightedEjectaDepthNumeratorOut != nullptr &&
                            floodSplitReferenceBurialMeters > 0.0 && burialFillMeters > 0.0) {
                            const double preFloodWeight = evaluateQuinticSmoothstep(
                                0.05, 0.50, burialFillMeters / floodSplitReferenceBurialMeters);
                            if (preFloodWeight >= 1.0) {
                                accumulateSingleCraterContribution(
                                    synthesized, unitDirection, planetRadiusMeters, *preFloodSampleOut,
                                    *preFloodWeightedEjectaDepthNumeratorOut, gravityMetersPerSecondSquared);
                            } else if (preFloodWeight <= 0.0) {
                                accumulateSingleCraterContribution(synthesized, unitDirection, planetRadiusMeters,
                                                                   sampleInOut, weightedEjectaDepthNumeratorInOut,
                                                                   gravityMetersPerSecondSquared);
                            } else {
                                const PreparedObliqueCraterGeometry geometry =
                                    prepareObliqueCraterGeometry(synthesized);
                                double radialDistanceMeters = 0.0;
                                const CraterProfileEvaluation profile = evaluatePreparedObliqueCraterAtDirection(
                                    synthesized, geometry, unitDirection, planetRadiusMeters, &radialDistanceMeters,
                                    gravityMetersPerSecondSquared);
                                if (profile.elevationDeltaMeters != 0.0 || profile.brecciaDamageBoost != 0.0 ||
                                    profile.wallTalusFraction != 0.0 || profile.ejectaThicknessMeters != 0.0 ||
                                    profile.ejectaRayIntensity != 0.0 || profile.boulderCoverage != 0.0) {
                                    mergeCraterProfileIntoSample(synthesized, geometry, unitDirection, profile,
                                                                 preFloodWeight, *preFloodSampleOut,
                                                                 *preFloodWeightedEjectaDepthNumeratorOut, 1.0);
                                    mergeCraterProfileIntoSample(synthesized, geometry, unitDirection, profile,
                                                                 1.0 - preFloodWeight, sampleInOut,
                                                                 weightedEjectaDepthNumeratorInOut);
                                }
                            }
                        } else {
                            accumulateSingleCraterContribution(synthesized, unitDirection, planetRadiusMeters,
                                                               sampleInOut, weightedEjectaDepthNumeratorInOut,
                                                               gravityMetersPerSecondSquared);
                        }
                    }
                }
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
    std::vector<InteriorCraterFloodConstraint>& overflowFloodConstraintsOut, double& referenceFloodBurialMetersOut) {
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
        accumulateSingleCraterContribution(
            catalog.macroCraters[craterIndex], unitDirection, spatialIndex.planetRadiusMeters, sampleInOut,
            weightedEjectaDepthNumeratorInOut, gravityMetersPerSecondSquared, &floodConstraint);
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

[[nodiscard]] inline ImpactCraterSample evaluateImpactCraterBandsAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, std::uint32_t endBandIndex, bool includeGardenedRegolith) noexcept {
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
                                              referenceFloodBurialMeters);

    if (inlineFloodCount == 0U) {
        accumulateMesoscaleImpactBandsAtDirection(surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex,
                                                  0U, endBandIndex, sample, weightedEjectaDepthNumerator);
        if (includeGardenedRegolith) {
            const GardenedRegolithEvaluation regolith = evaluateImpactGardenedRegolithAtDirection(
                surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex);
            sample.elevationDeltaMeters += regolith.elevationDeltaMeters;
            sample.boulderCoverage = std::max(sample.boulderCoverage, regolith.boulderCoverage);
            sample.ejectaRayIntensity = std::max(sample.ejectaRayIntensity, regolith.ejectaRayIntensity);
            sample.brecciaDamageBoost = std::max(sample.brecciaDamageBoost, regolith.brecciaDamageBoost);
            sample.regolithRoughnessVariation = regolith.roughnessVariation;
        }
    } else {
        ImpactCraterSample preFloodMesoscaleSample{};
        double preFloodWeightedEjectaDepthNumerator = 0.0;
        accumulateMesoscaleImpactBandsAtDirection(surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex,
                                                  0U, endBandIndex, sample, weightedEjectaDepthNumerator,
                                                  referenceFloodBurialMeters, &preFloodMesoscaleSample,
                                                  &preFloodWeightedEjectaDepthNumerator);
        GardenedRegolithEvaluation totalRegolith{};
        GardenedRegolithEvaluation postFloodRegolith{};
        if (includeGardenedRegolith) {
            evaluateChronologicalImpactGardenedRegolithAtDirection(surfaceGrid, catalog, spatialIndex, unitDirection,
                                                                   nearestCellIndex, referenceFloodBurialMeters,
                                                                   totalRegolith, postFloodRegolith);
        }
        const double preFloodRegolithElevationDelta =
            totalRegolith.elevationDeltaMeters - postFloodRegolith.elevationDeltaMeters;
        const double preFloodElevationDelta =
            preFloodMesoscaleSample.elevationDeltaMeters + preFloodRegolithElevationDelta;
        double clampedPreFloodElevation = 0.0;
        double preFloodExposureMask = 1.0;
        double preFloodSlopeMultiplier = 1.0;
        applyActiveInteriorFloodConstraints(inlineFloodConstraints, inlineFloodCount, overflowFloodConstraints,
                                            preFloodElevationDelta, clampedPreFloodElevation, preFloodExposureMask,
                                            preFloodSlopeMultiplier);
        mergeFloodedPreFloodAndPostFloodSamples(preFloodMesoscaleSample, preFloodWeightedEjectaDepthNumerator,
                                                totalRegolith, postFloodRegolith, clampedPreFloodElevation,
                                                preFloodExposureMask, preFloodSlopeMultiplier, sample,
                                                weightedEjectaDepthNumerator);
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
    std::uint32_t nearestCellIndex) noexcept {
    return evaluateImpactCraterBandsAtDirection(surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex, 1U,
                                                false);
}

// Evaluates the COMPLETE authoritative impact crater field (explicit macro craters + all 5 material-bound mesoscale
// bands 40 m - 30 km + fluence-gated gardened regolith) with C^0 continuity across Delaunay edges, remelt boundaries,
// and cube faces (and C^1 continuity on individual smooth crater profiles), flooding older topography jointly with
// basin flood fills while preserving younger post-flood cratering and regolith gardening chronologically.
[[nodiscard]] inline ImpactCraterSample evaluateImpactCraterCatalogAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex) noexcept {
    return evaluateImpactCraterBandsAtDirection(surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex,
                                                mesoscaleBandCount, true);
}

} // namespace derivean::simulation::crustalImpacts
