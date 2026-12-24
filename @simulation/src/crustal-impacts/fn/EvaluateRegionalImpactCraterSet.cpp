#include "crustal-impacts/fn/PrepareRegionalImpactCraterSet.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalImpacts {

ImpactCraterSample evaluateRegionalImpactCraterSetAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const RegionalImpactCraterSet& regionSet,
    const core::Vector3Double& unitDirection, std::uint32_t nearestCellIndex,
    const std::array<std::uint32_t, 3U>* preLocatedVertices, const std::array<double, 3U>* preLocatedWeights,
    std::uint32_t endBandIndex, bool includeGardenedRegolith, bool computeTangentSlopes, bool elevationOnly) noexcept {
    const std::uint32_t clampedEndBand = std::min(endBandIndex, mesoscaleBandCount);
    if (!regionSet.valid || clampedEndBand < regionSet.hoistedEndBandIndex) {
        return evaluateImpactCraterBandsAtDirection(surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex,
                                                    clampedEndBand, includeGardenedRegolith, computeTangentSlopes,
                                                    elevationOnly, preLocatedVertices, preLocatedWeights);
    }

    ImpactCraterSample sample{};
    double weightedEjectaDepthNumerator = 0.0;
    std::array<InteriorCraterFloodConstraint, 8U> inlineFloodConstraints{};
    std::uint32_t inlineFloodCount = 0U;
    std::vector<InteriorCraterFloodConstraint> overflowFloodConstraints;
    double referenceFloodBurialMeters = 0.0;
    const double planetRadiusMeters = regionSet.planetRadiusMeters;
    const double gravityMetersPerSecondSquared = regionSet.gravityMetersPerSecondSquared;

    const auto passesCompactBound = [&unitDirection](const RegionalCraterBoundingSphere& bound) noexcept -> bool {
        const double deltaX = unitDirection.coordinateX - bound.centerDirectionX;
        const double deltaY = unitDirection.coordinateY - bound.centerDirectionY;
        const double deltaZ = unitDirection.coordinateZ - bound.centerDirectionZ;
        return (deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ) < bound.maximumChordSquared;
    };

    for (std::size_t macroIndex = 0U; macroIndex < regionSet.macroCraters.size(); ++macroIndex) {
        if (!passesCompactBound(regionSet.macroBounds[macroIndex])) {
            continue;
        }
        const auto& macroCrater = regionSet.macroCraters[macroIndex];
        InteriorCraterFloodConstraint floodConstraint{};
        accumulatePreparedCraterContribution(macroCrater.record, macroCrater.geometry, unitDirection,
                                             planetRadiusMeters, sample, weightedEjectaDepthNumerator,
                                             gravityMetersPerSecondSquared, &floodConstraint, computeTangentSlopes,
                                             elevationOnly);
        appendActiveInteriorFloodConstraint(floodConstraint, inlineFloodConstraints, inlineFloodCount,
                                            overflowFloodConstraints, referenceFloodBurialMeters);
    }

    // Lazily resolved per-vertex triangle and material-space coordinate cache matching
    // accumulateMesoscaleImpactBandsAtDirection's exact continuous selection & tectonic coherence weights.
    struct VertexGenerationMaterialProjection {
        std::uint32_t generationIdentifier = 0U;
        core::Vector3Double materialDirection{};
        CubeSphereFaceCoordinate faceCoordinate{};
        bool valid = false;
    };

    std::array<std::uint32_t, 3U> vertexCells{};
    std::array<double, 3U> canonicalWeights{};
    bool triangleResolved = false;
    const auto ensureCanonicalTriangle = [&]() noexcept {
        if (triangleResolved) {
            return;
        }
        if (preLocatedVertices != nullptr && preLocatedWeights != nullptr) {
            vertexCells = *preLocatedVertices;
            canonicalWeights = canonicalizeDelaunayBarycentricWeights(*preLocatedWeights);
        } else {
            std::array<double, 3U> rawWeights{};
            locateEnclosingDelaunayTriangleFast(surfaceGrid, unitDirection, nearestCellIndex, vertexCells, rawWeights);
            canonicalWeights = canonicalizeDelaunayBarycentricWeights(rawWeights);
        }
        triangleResolved = true;
    };

    std::array<VertexGenerationMaterialProjection, 2U> cachedProjections{};
    const auto* preNormalizedOrigins = spatialIndex.cellMaterialOriginUnitDirections.empty()
                                           ? nullptr
                                           : &spatialIndex.cellMaterialOriginUnitDirections;
    const double maximumLocalFluence =
        nearestCellIndex < spatialIndex.cellMaximumOneRingFluence.size()
            ? static_cast<double>(spatialIndex.cellMaximumOneRingFluence[nearestCellIndex])
            : 0.0;

    const auto resolveVertexProjection =
        [&](std::uint32_t generationIdentifier) noexcept -> const VertexGenerationMaterialProjection& {
        if (cachedProjections[0U].valid && cachedProjections[0U].generationIdentifier == generationIdentifier) {
            return cachedProjections[0U];
        }
        if (cachedProjections[1U].valid && cachedProjections[1U].generationIdentifier == generationIdentifier) {
            return cachedProjections[1U];
        }
        auto& targetSlot = cachedProjections[0U].valid ? cachedProjections[1U] : cachedProjections[0U];
        targetSlot.generationIdentifier = generationIdentifier;
        targetSlot.materialDirection = evaluateWorldToMaterialDirectionForCanonicalTriangle(
            surfaceGrid, catalog, unitDirection, nearestCellIndex, generationIdentifier,
            spatialIndex.hasAnyMaterialOriginDrift, preNormalizedOrigins, vertexCells, canonicalWeights);
        targetSlot.faceCoordinate = projectUnitDirectionToCubeSphereFace(targetSlot.materialDirection);
        targetSlot.valid = true;
        return targetSlot;
    };

    const auto evaluateExactMesoscaleSelectionWeight = [&](const PreparedRegionalCrater& candidate) noexcept -> double {
        if (!regionSet.homogeneousOneRing || nearestCellIndex != regionSet.homogeneousCellIndex) {
            const double maximumBandLocalFluence =
                (nearestCellIndex < spatialIndex.cellMaximumOneRingBandFluence.size() &&
                 candidate.bandIndex < mesoscaleBandCount)
                    ? static_cast<double>(
                          spatialIndex.cellMaximumOneRingBandFluence[nearestCellIndex][candidate.bandIndex])
                    : maximumLocalFluence;
            if (!(maximumBandLocalFluence > 0.0) || candidate.arrivalFluence >= maximumBandLocalFluence) {
                return 0.0;
            }
            if (!hasOneRingGenerationAndFluenceBin(surfaceGrid, catalog, nearestCellIndex,
                                                   candidate.surfaceGenerationIdentifier, candidate.saturationFluence,
                                                   candidate.fluenceBinIndex, candidate.bandIndex)) {
                return 0.0;
            }
        }
        ensureCanonicalTriangle();
        const double triangleWeight = evaluateMesoscaleTriangleCoherenceWeight(
            catalog, spatialIndex, vertexCells, canonicalWeights, candidate.surfaceGenerationIdentifier,
            candidate.bandIndex, candidate.arrivalFluence, candidate.saturationFluence, candidate.fluenceBinIndex);
        if (!(triangleWeight > 0.0)) {
            return 0.0;
        }
        const auto& projection = resolveVertexProjection(candidate.surfaceGenerationIdentifier);
        const CubeSphereTileCoordinate tileCoordinate =
            quantizeCubeSphereFaceCoordinate(projection.faceCoordinate, candidate.gridResolution);
        const CubeSphereTileKey candidateTile{candidate.tileFaceIndex, candidate.tileX, candidate.tileY};
        if (!isTileInCubeSphereNeighborStencil(tileCoordinate, candidate.gridResolution, candidateTile,
                                               spatialIndex.hasAnyMaterialOriginDrift)) {
            return 0.0;
        }
        if (candidate.tileFaceIndex == tileCoordinate.faceIndex) {
            const double queryScaledU = static_cast<double>(tileCoordinate.tileX) + tileCoordinate.localFractionX;
            const double queryScaledV = static_cast<double>(tileCoordinate.tileY) + tileCoordinate.localFractionY;
            if (!passesSameFaceTileBoundingBox(queryScaledU, queryScaledV, candidate.tileX, candidate.tileY,
                                               candidate.bandMaximumTileSpanSquared)) {
                return 0.0;
            }
            const double deltaTileU = candidate.craterScaledU - queryScaledU;
            const double deltaTileV = candidate.craterScaledV - queryScaledV;
            const double deltaTileSquared = deltaTileU * deltaTileU + deltaTileV * deltaTileV;
            if (deltaTileSquared >= candidate.bandMaximumTileSpanSquared ||
                deltaTileSquared >= candidate.maximumTileSpanSquared) {
                return 0.0;
            }
            if (!candidate.isGrazingAngle &&
                deltaTileSquared * candidate.inverseDiameterSquared >= candidate.circularTileRadiusCoefficientSquared) {
                return 0.0;
            }
        }
        const double materialDeltaX =
            projection.materialDirection.coordinateX - candidate.materialCenterDirection.coordinateX;
        const double materialDeltaY =
            projection.materialDirection.coordinateY - candidate.materialCenterDirection.coordinateY;
        const double materialDeltaZ =
            projection.materialDirection.coordinateZ - candidate.materialCenterDirection.coordinateZ;
        const double materialChordSquared =
            materialDeltaX * materialDeltaX + materialDeltaY * materialDeltaY + materialDeltaZ * materialDeltaZ;
        if (!(materialChordSquared < candidate.maximumMaterialChordSquared)) {
            return 0.0;
        }
        const double materialEnvelopeWeight = evaluateMesoscaleMaterialChordEnvelopeWeight(
            materialChordSquared, candidate.pointMaximumMaterialChord, candidate.gridResolution,
            spatialIndex.hasAnyMaterialOriginDrift);
        return triangleWeight * materialEnvelopeWeight;
    };

    if (inlineFloodCount == 0U) {
        for (std::size_t mesoscaleIndex = 0U; mesoscaleIndex < regionSet.mesoscaleCraters.size(); ++mesoscaleIndex) {
            if (!passesCompactBound(regionSet.mesoscaleBounds[mesoscaleIndex])) {
                continue;
            }
            const auto& mesoscaleCrater = regionSet.mesoscaleCraters[mesoscaleIndex];
            const double contributionWeight = evaluateExactMesoscaleSelectionWeight(mesoscaleCrater);
            if (!(contributionWeight > 0.0)) {
                continue;
            }
            accumulatePreparedCraterContribution(mesoscaleCrater.record, mesoscaleCrater.geometry, unitDirection,
                                                 planetRadiusMeters, sample, weightedEjectaDepthNumerator,
                                                 gravityMetersPerSecondSquared, nullptr, computeTangentSlopes,
                                                 elevationOnly, contributionWeight);
        }
        if (regionSet.hoistedEndBandIndex < clampedEndBand) {
            accumulateMesoscaleImpactBandsAtDirection(
                surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex, regionSet.hoistedEndBandIndex,
                clampedEndBand, sample, weightedEjectaDepthNumerator, 0.0, nullptr, nullptr, computeTangentSlopes,
                elevationOnly, preLocatedVertices, preLocatedWeights);
        }
        if (includeGardenedRegolith) {
            accumulateUnfloodedGardenedRegolith(surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex,
                                                preLocatedVertices, preLocatedWeights, elevationOnly, sample);
        }
    } else {
        ImpactCraterSample preFloodMesoscaleSample{};
        double preFloodWeightedEjectaDepthNumerator = 0.0;
        for (std::size_t mesoscaleIndex = 0U; mesoscaleIndex < regionSet.mesoscaleCraters.size(); ++mesoscaleIndex) {
            if (!passesCompactBound(regionSet.mesoscaleBounds[mesoscaleIndex])) {
                continue;
            }
            const auto& mesoscaleCrater = regionSet.mesoscaleCraters[mesoscaleIndex];
            const double contributionWeight = evaluateExactMesoscaleSelectionWeight(mesoscaleCrater);
            if (!(contributionWeight > 0.0)) {
                continue;
            }
            accumulateSplitCohortPreparedCrater(
                mesoscaleCrater.record, mesoscaleCrater.geometry, mesoscaleCrater.burialFillMeters,
                referenceFloodBurialMeters, unitDirection, planetRadiusMeters, gravityMetersPerSecondSquared, sample,
                weightedEjectaDepthNumerator, &preFloodMesoscaleSample, &preFloodWeightedEjectaDepthNumerator,
                computeTangentSlopes, elevationOnly, contributionWeight);
        }
        if (regionSet.hoistedEndBandIndex < clampedEndBand) {
            accumulateMesoscaleImpactBandsAtDirection(
                surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex, regionSet.hoistedEndBandIndex,
                clampedEndBand, sample, weightedEjectaDepthNumerator, referenceFloodBurialMeters,
                &preFloodMesoscaleSample, &preFloodWeightedEjectaDepthNumerator, computeTangentSlopes, elevationOnly,
                preLocatedVertices, preLocatedWeights);
        }
        finalizeFloodedCraterSample(
            {surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex, preLocatedVertices, preLocatedWeights,
             includeGardenedRegolith, inlineFloodConstraints, inlineFloodCount, overflowFloodConstraints,
             referenceFloodBurialMeters, preFloodMesoscaleSample, preFloodWeightedEjectaDepthNumerator, elevationOnly},
            sample, weightedEjectaDepthNumerator);
    }

    if (sample.ejectaThicknessMeters > 0.0) {
        sample.excavatedEjectaStrataDepthMeters = weightedEjectaDepthNumerator / sample.ejectaThicknessMeters;
    }
    return sample;
}

} // namespace derivean::simulation::crustalImpacts
