#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalImpacts {

void accumulateIndexedMacroCrater(const ImpactCraterCatalog& catalog, const ImpactCraterSpatialIndex& spatialIndex,
                                  std::uint32_t craterIndex, const core::Vector3Double& unitDirection,
                                  double gravityMetersPerSecondSquared, ImpactCraterSample& sampleInOut,
                                  double& weightedEjectaDepthNumeratorInOut,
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

ImpactCraterSample evaluateMacroImpactCratersAtDirection(const ImpactCraterCatalog& catalog,
                                                         const ImpactCraterSpatialIndex& spatialIndex,
                                                         const core::Vector3Double& unitDirection,
                                                         std::uint32_t nearestCellIndex,
                                                         double minimumMacroDiameterMeters, bool computeTangentSlopes,
                                                         bool elevationOnly) noexcept {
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

void accumulateMacroCratersAndFloodConstraints(
    const ImpactCraterCatalog& catalog, const ImpactCraterSpatialIndex& spatialIndex,
    const core::Vector3Double& unitDirection, std::uint32_t nearestCellIndex, double gravityMetersPerSecondSquared,
    ImpactCraterSample& sampleInOut, double& weightedEjectaDepthNumeratorInOut,
    std::array<InteriorCraterFloodConstraint, 8U>& inlineFloodConstraintsOut, std::uint32_t& inlineFloodCountOut,
    std::vector<InteriorCraterFloodConstraint>& overflowFloodConstraintsOut, double& referenceFloodBurialMetersOut,
    bool computeTangentSlopes, bool elevationOnly) {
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
        appendActiveInteriorFloodConstraint(floodConstraint, inlineFloodConstraintsOut, inlineFloodCountOut,
                                            overflowFloodConstraintsOut, referenceFloodBurialMetersOut);
    }
}

ImpactCraterSample evaluateImpactCraterBandsAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, std::uint32_t endBandIndex, bool includeGardenedRegolith, bool computeTangentSlopes,
    bool elevationOnly, const std::array<std::uint32_t, 3U>* preLocatedVertices,
    const std::array<double, 3U>* preLocatedWeights) noexcept {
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
        const FloodedCraterFinalizationRequest finalizationRequest{
            surfaceGrid,
            catalog,
            spatialIndex,
            unitDirection,
            nearestCellIndex,
            preLocatedVertices,
            preLocatedWeights,
            includeGardenedRegolith,
            inlineFloodConstraints,
            inlineFloodCount,
            overflowFloodConstraints,
            referenceFloodBurialMeters,
            preFloodMesoscaleSample,
            preFloodWeightedEjectaDepthNumerator,
            elevationOnly,
        };
        finalizeFloodedCraterSample(finalizationRequest, sample, weightedEjectaDepthNumerator);
    }

    if (sample.ejectaThicknessMeters > 0.0) {
        sample.excavatedEjectaStrataDepthMeters = weightedEjectaDepthNumerator / sample.ejectaThicknessMeters;
    }
    return sample;
}

ImpactCraterSample evaluateMacroAndBandZeroImpactCratersAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, bool computeTangentSlopes, bool elevationOnly) noexcept {
    return evaluateImpactCraterBandsAtDirection(surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex, 1U,
                                                false, computeTangentSlopes, elevationOnly);
}

ImpactCraterSample evaluateImpactCraterCatalogAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, bool computeTangentSlopes, bool elevationOnly,
    const std::array<std::uint32_t, 3U>* preLocatedVertices, const std::array<double, 3U>* preLocatedWeights) noexcept {
    return evaluateImpactCraterBandsAtDirection(surfaceGrid, catalog, spatialIndex, unitDirection, nearestCellIndex,
                                                mesoscaleBandCount, true, computeTangentSlopes, elevationOnly,
                                                preLocatedVertices, preLocatedWeights);
}

} // namespace derivean::simulation::crustalImpacts
