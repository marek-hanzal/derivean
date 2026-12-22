#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <span>

namespace derivean::simulation::crustalImpacts {

// Accumulates material-bound, generation-aware deterministic mesoscale crater bands [beginBandIndex, endBandIndex).
// When floodSplitReferenceBurialMeters > 0 and preFloodSampleOut != nullptr, splits each crater smoothly into pre-flood
// and post-flood cohorts by burial chronology so older mesoscale topography is flooded jointly with basin flood fills
// while younger post-flood craters punch cleanly into the solidified flood surface.
void accumulateMesoscaleImpactBandsAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& unitDirection,
    std::uint32_t nearestCellIndex, std::uint32_t beginBandIndex, std::uint32_t endBandIndex,
    ImpactCraterSample& sampleInOut, double& weightedEjectaDepthNumeratorInOut, double floodSplitReferenceBurialMeters,
    ImpactCraterSample* preFloodSampleOut, double* preFloodWeightedEjectaDepthNumeratorOut, bool computeTangentSlopes,
    bool elevationOnly, const std::array<std::uint32_t, 3U>* preLocatedVertices,
    const std::array<double, 3U>* preLocatedWeights) noexcept {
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
                        MesoscaleTileCandidateGeometry candidate{};
                        if (!tryEvaluateMesoscaleTileSlotCandidate(
                                tile, metrics, materialDirection, 0.0, inversePlanetRadiusMeters, chordPaddingFactor,
                                sameFaceAsQuery, deltaTileSquared, hashFirst, hashThird, craterScaledU, craterScaledV,
                                candidate)) {
                            return;
                        }

                        const core::Vector3Double craterWorldCenter = mapMaterialDirectionToWorldDirection(
                            surfaceGrid, catalog, candidate.craterMaterialCenter, generationIdentifier,
                            nearestCellIndex, spatialIndex.hasAnyMaterialOriginDrift, preNormalizedOrigins);
                        if (spatialIndex.hasAnyMaterialOriginDrift) {
                            const double worldDeltaX = unitDirection.coordinateX - craterWorldCenter.coordinateX;
                            const double worldDeltaY = unitDirection.coordinateY - craterWorldCenter.coordinateY;
                            const double worldDeltaZ = unitDirection.coordinateZ - craterWorldCenter.coordinateZ;
                            const double worldChordSquared =
                                worldDeltaX * worldDeltaX + worldDeltaY * worldDeltaY + worldDeltaZ * worldDeltaZ;
                            const double maximumWorldChord =
                                candidate.maximumOuterRadiusMeters * inversePlanetRadiusMeters;
                            if (worldChordSquared >= maximumWorldChord * maximumWorldChord * 1.02) {
                                return;
                            }
                        }
                        ImpactCraterRecord synthesized{};
                        PreparedObliqueCraterGeometry geometry{};
                        double burialFillMeters = 0.0;
                        if (!trySynthesizePreparedMesoscaleCrater(
                                surfaceGrid, catalog, spatialIndex, candidate.craterMaterialCenter, craterWorldCenter,
                                generationIdentifier, nearestCellIndex, arrivalFluence, metrics.saturationFluence,
                                candidate.hashFourth, candidate.diameterMeters, candidate.impactAngleRadians,
                                gravityMetersPerSecondSquared, synthesized, geometry, burialFillMeters, bandIndex)) {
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

} // namespace derivean::simulation::crustalImpacts
