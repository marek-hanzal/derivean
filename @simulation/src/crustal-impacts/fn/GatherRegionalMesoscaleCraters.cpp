#include "crustal-impacts/fn/RegionalImpactCraterInternal.hpp"

#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "crustal-impacts/fn/MesoscaleCraterTileSynthesis.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::crustalImpacts::detail {

std::uint32_t gatherRegionalMesoscaleCraters(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const RegionalImpactCellCoverage& coverage,
    const RegionalActiveGenerationTable& generationTable, const core::Vector3Double& regionCenterUnit,
    double safeRegionRadiusMeters, double planetRadiusMeters, double inversePlanetRadiusMeters,
    double gravityMetersPerSecondSquared, double chordPaddingFactor, RegionalImpactCraterSet& regionSetOut) {
    const auto* preNormalizedOrigins = spatialIndex.cellMaterialOriginUnitDirections.empty()
                                           ? nullptr
                                           : &spatialIndex.cellMaterialOriginUnitDirections;
    std::uint32_t hoistedBandLimit = generationTable.hoistedBandLimit;

    // Iterate bands OUTER and generations INNER so any capacity overflow cleanly rolls back only the current band
    // and falls back seamlessly to per-vertex evaluation for [bandIndex, clampedEndBand).
    for (std::uint32_t bandIndex = 0U; bandIndex < hoistedBandLimit; ++bandIndex) {
        const std::uint32_t gridResolution = spatialIndex.mesoscaleBandGridResolutions[bandIndex];
        if (gridResolution == 0U) {
            continue;
        }
        double maximumRegionBandFluence = 0.0;
        for (std::uint32_t cellSlot = 0U; cellSlot < coverage.uniqueCellCount; ++cellSlot) {
            const std::uint32_t cellIndex = coverage.uniqueRegionCells[cellSlot];
            if (cellIndex < spatialIndex.cellMaximumOneRingBandFluence.size()) {
                maximumRegionBandFluence =
                    std::max(maximumRegionBandFluence,
                             static_cast<double>(spatialIndex.cellMaximumOneRingBandFluence[cellIndex][bandIndex]));
            } else if (cellIndex < spatialIndex.cellMaximumOneRingFluence.size()) {
                maximumRegionBandFluence = std::max(
                    maximumRegionBandFluence, static_cast<double>(spatialIndex.cellMaximumOneRingFluence[cellIndex]));
            }
        }
        if (!(maximumRegionBandFluence > 0.0)) {
            continue;
        }
        const std::size_t bandStartCraterCount = regionSetOut.mesoscaleCraters.size();
        const MesoscaleBandTileMetrics metrics =
            computeMesoscaleBandTileMetrics(bandIndex, gridResolution, planetRadiusMeters, chordPaddingFactor);
        bool bandOverflowed = false;

        for (std::uint32_t generationSlot = 0U; generationSlot < generationTable.generationCount; ++generationSlot) {
            const std::uint32_t generationIdentifier = generationTable.activeGenerations[generationSlot];
            const std::uint32_t witnessCellIndex = generationTable.generationWitnessCells[generationSlot];
            const auto& envelope = generationTable.generationEnvelopes[generationSlot];
            const core::Vector3Double anchorMaterial = envelope.materialPoints[0U];
            const std::uint64_t generationSeed =
                catalog.bombardmentSeed ^ (static_cast<std::uint64_t>(generationIdentifier) * 0xBF58476D1CE4E5B9ULL);

            std::array<std::uint64_t, maximumRegionActiveFluenceBinCount> activeFluenceBins{};
            std::uint32_t activeFluenceBinCount = 0U;
            if (!collectRegionActiveFluenceBins(surfaceGrid, catalog, coverage, generationIdentifier,
                                                metrics.saturationFluence, bandIndex, activeFluenceBins,
                                                activeFluenceBinCount)) {
                bandOverflowed = true;
                break;
            }
            if (activeFluenceBinCount == 0U) {
                continue;
            }

            std::array<CubeSphereTileKey, maximumHoistedFallbackTileCount> uniqueTiles{};
            std::uint32_t uniqueTileCount = 0U;
            RegionalFaceTileBox paddedTileBox{};
            bool hasSameFaceTileBox = false;
            if (!collectRegionBandTiles(envelope, gridResolution, metrics, uniqueTiles, uniqueTileCount, paddedTileBox,
                                        hasSameFaceTileBox)) {
                bandOverflowed = true;
                break;
            }

            const std::span<const std::uint64_t> activeBinSpan(activeFluenceBins.data(), activeFluenceBinCount);
            for (std::uint32_t tileCursor = 0U; tileCursor < uniqueTileCount; ++tileCursor) {
                const auto& tile = uniqueTiles[tileCursor];
                forEachActiveMesoscaleTileSlot(
                    tile, generationSeed, bandIndex, activeBinSpan, metrics.saturationFluence, maximumRegionBandFluence,
                    [&](std::uint64_t binIndex, double arrivalFluence, std::uint64_t hashFirst, std::uint64_t hashThird,
                        double craterScaledU, double craterScaledV) {
                        double boxDistanceSquared = 0.0;
                        if (hasSameFaceTileBox) {
                            double deltaBoxU = 0.0;
                            if (craterScaledU < paddedTileBox.boxMinimumScaledU) {
                                deltaBoxU = paddedTileBox.boxMinimumScaledU - craterScaledU;
                            } else if (craterScaledU > paddedTileBox.boxMaximumScaledU) {
                                deltaBoxU = craterScaledU - paddedTileBox.boxMaximumScaledU;
                            }
                            double deltaBoxV = 0.0;
                            if (craterScaledV < paddedTileBox.boxMinimumScaledV) {
                                deltaBoxV = paddedTileBox.boxMinimumScaledV - craterScaledV;
                            } else if (craterScaledV > paddedTileBox.boxMaximumScaledV) {
                                deltaBoxV = craterScaledV - paddedTileBox.boxMaximumScaledV;
                            }
                            boxDistanceSquared = deltaBoxU * deltaBoxU + deltaBoxV * deltaBoxV;
                        }

                        MesoscaleTileCandidateGeometry candidate{};
                        if (!tryEvaluateMesoscaleTileSlotCandidate(
                                tile, metrics, anchorMaterial, envelope.materialRadiusMeters, inversePlanetRadiusMeters,
                                chordPaddingFactor, hasSameFaceTileBox, boxDistanceSquared, hashFirst, hashThird,
                                craterScaledU, craterScaledV, candidate)) {
                            return;
                        }

                        const core::Vector3Double craterWorldCenter = mapMaterialDirectionToWorldDirection(
                            surfaceGrid, catalog, candidate.craterMaterialCenter, generationIdentifier,
                            witnessCellIndex, spatialIndex.hasAnyMaterialOriginDrift, preNormalizedOrigins);
                        const double worldDeltaX = regionCenterUnit.coordinateX - craterWorldCenter.coordinateX;
                        const double worldDeltaY = regionCenterUnit.coordinateY - craterWorldCenter.coordinateY;
                        const double worldDeltaZ = regionCenterUnit.coordinateZ - craterWorldCenter.coordinateZ;
                        const double worldChordSquared =
                            worldDeltaX * worldDeltaX + worldDeltaY * worldDeltaY + worldDeltaZ * worldDeltaZ;
                        const double maximumWorldChord =
                            ((candidate.maximumOuterRadiusMeters + safeRegionRadiusMeters) *
                             inversePlanetRadiusMeters) *
                            1.04;
                        if (worldChordSquared >= maximumWorldChord * maximumWorldChord) {
                            return;
                        }

                        ImpactCraterRecord synthesized{};
                        PreparedObliqueCraterGeometry preparedGeometry{};
                        double burialFillMeters = 0.0;
                        if (!trySynthesizePreparedMesoscaleCrater(
                                surfaceGrid, catalog, spatialIndex, candidate.craterMaterialCenter, craterWorldCenter,
                                generationIdentifier, witnessCellIndex, arrivalFluence, metrics.saturationFluence,
                                candidate.hashFourth, candidate.diameterMeters, candidate.impactAngleRadians,
                                gravityMetersPerSecondSquared, synthesized, preparedGeometry, burialFillMeters,
                                bandIndex)) {
                            return;
                        }
                        appendRegionalCraterBound(regionSetOut.mesoscaleBounds, preparedGeometry,
                                                  inversePlanetRadiusMeters);
                        regionSetOut.mesoscaleCraters.push_back(PreparedRegionalCrater{
                            .record = synthesized,
                            .geometry = preparedGeometry,
                            .burialFillMeters = burialFillMeters,
                            .materialCenterDirection = candidate.craterMaterialCenter,
                            .pointMaximumMaterialChord = candidate.pointMaximumMaterialChord,
                            .maximumMaterialChordSquared =
                                candidate.pointMaximumMaterialChord * candidate.pointMaximumMaterialChord,
                            .craterScaledU = craterScaledU,
                            .craterScaledV = craterScaledV,
                            .inverseDiameterSquared = candidate.inverseDiameterSquared,
                            .maximumTileSpanSquared = candidate.maximumTileSpanSquared,
                            .bandMaximumTileSpanSquared = metrics.bandMaximumTileSpanSquared,
                            .circularTileRadiusCoefficientSquared = metrics.circularTileRadiusCoefficientSquared,
                            .arrivalFluence = arrivalFluence,
                            .saturationFluence = metrics.saturationFluence,
                            .fluenceBinIndex = binIndex,
                            .surfaceGenerationIdentifier = generationIdentifier,
                            .bandIndex = bandIndex,
                            .gridResolution = gridResolution,
                            .tileX = tile.tileX,
                            .tileY = tile.tileY,
                            .tileFaceIndex = tile.faceIndex,
                            .isGrazingAngle = candidate.isGrazingAngle,
                        });
                    });
            }
        }

        if (bandOverflowed) {
            regionSetOut.mesoscaleCraters.resize(bandStartCraterCount);
            regionSetOut.mesoscaleBounds.resize(bandStartCraterCount);
            hoistedBandLimit = bandIndex;
            break;
        }
    }

    return hoistedBandLimit;
}

} // namespace derivean::simulation::crustalImpacts::detail
