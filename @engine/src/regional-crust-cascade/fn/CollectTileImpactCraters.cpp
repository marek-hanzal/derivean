// Cohesive single-owner bounded crater collector (~425 lines): collects authoritative macro craters plus
// material-bound, generation-aware Neukum-Ivanov-Hartmann (2001) mesoscale (40 m-4 km) and Stage C micro (4.5-40 m)
// craters using K1 fluence-binned equilibrium windows, post-arrival cohort burial/degradation queries, and exact
// tile-independent inverse Lagrangian mapping matching EvaluateImpactCraterCatalog.hpp.
#include "regional-crust-cascade/fn/CollectTileImpactCraters.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/CubeSphereTileProjection.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <tuple>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
namespace {

using namespace simulation::crustalImpacts;

struct CubeTileOrdering {
    [[nodiscard]] bool operator()(const CubeSphereTileKey& left, const CubeSphereTileKey& right) const noexcept {
        return std::tie(left.faceIndex, left.tileX, left.tileY) < std::tie(right.faceIndex, right.tileX, right.tileY);
    }
};

void tryAppendBoundedCrater(const ImpactCraterRecord& record, std::uint8_t tileFaceIndex, double tileOriginU,
                            double tileOriginV, double inverseCellStep, double planetRadiusMeters,
                            std::vector<BoundedSplatCrater>& boundedOut) {
    if (!(record.rimRadiusMeters > 0.0f)) {
        return;
    }
    const core::Vector3Double craterCenter{
        static_cast<double>(record.centerDirectionX),
        static_cast<double>(record.centerDirectionY),
        static_cast<double>(record.centerDirectionZ),
    };
    double craterCoordinateU = 0.0;
    double craterCoordinateV = 0.0;
    if (!projectUnitDirectionToFaceExtended(tileFaceIndex, craterCenter, craterCoordinateU, craterCoordinateV)) {
        return;
    }
    const double outerRadiusMeters = computeCraterMaximumBoundingRadiusMeters(record);
    const double coordinateRadius = (2.45 * outerRadiusMeters) / std::max(planetRadiusMeters, 1.0);
    const double centerColumn = (craterCoordinateU - tileOriginU) * inverseCellStep;
    const double centerRow = (craterCoordinateV - tileOriginV) * inverseCellStep;
    const double cellRadius = coordinateRadius * inverseCellStep + 2.0;

    const double maximumGridCoordinate = static_cast<double>(regionalTileTotalSideCells - 1U);
    if (centerColumn + cellRadius < 0.0 || centerColumn - cellRadius > maximumGridCoordinate ||
        centerRow + cellRadius < 0.0 || centerRow - cellRadius > maximumGridCoordinate) {
        return;
    }
    const auto clampCell = [&](double value) noexcept {
        return static_cast<std::uint32_t>(std::clamp(value, 0.0, maximumGridCoordinate));
    };
    boundedOut.push_back(BoundedSplatCrater{
        .record = record,
        .minimumColumn = clampCell(std::floor(centerColumn - cellRadius)),
        .maximumColumn = clampCell(std::ceil(centerColumn + cellRadius)),
        .minimumRow = clampCell(std::floor(centerRow - cellRadius)),
        .maximumRow = clampCell(std::ceil(centerRow + cellRadius)),
    });
}

void appendOverlappingFaceBandTiles(std::uint8_t faceIndex, double minimumU, double maximumU, double minimumV,
                                    double maximumV, double coordinatePadding, std::uint32_t bandResolution,
                                    std::vector<CubeSphereTileKey>& tilesOut) {
    if (bandResolution == 0U) {
        return;
    }
    const double resolutionDouble = static_cast<double>(bandResolution);
    const auto toBandIndex = [&](double coordinate) noexcept {
        return static_cast<std::int32_t>(std::floor(0.5 * (coordinate + 1.0) * resolutionDouble));
    };
    const std::int32_t minimumX = toBandIndex(minimumU - coordinatePadding);
    const std::int32_t maximumX = toBandIndex(maximumU + coordinatePadding);
    const std::int32_t minimumY = toBandIndex(minimumV - coordinatePadding);
    const std::int32_t maximumY = toBandIndex(maximumV + coordinatePadding);
    const double inverseResolution = 1.0 / resolutionDouble;
    const auto resolutionSigned = static_cast<std::int32_t>(bandResolution);

    std::array<CubeSphereTileKey, 9U> crossFaceNeighbors{};
    for (std::int32_t candidateY = minimumY; candidateY <= maximumY; ++candidateY) {
        for (std::int32_t candidateX = minimumX; candidateX <= maximumX; ++candidateX) {
            if (candidateX >= 0 && candidateX < resolutionSigned && candidateY >= 0 && candidateY < resolutionSigned) {
                tilesOut.push_back(
                    {faceIndex, static_cast<std::uint32_t>(candidateX), static_cast<std::uint32_t>(candidateY)});
            } else {
                const double centerU = -1.0 + 2.0 * (static_cast<double>(candidateX) + 0.5) * inverseResolution;
                const double centerV = -1.0 + 2.0 * (static_cast<double>(candidateY) + 0.5) * inverseResolution;
                const auto projected = projectUnitDirectionToCubeSphereTile(
                    cubeSphereCoordinateToUnitDirection(faceIndex, centerU, centerV), bandResolution);
                const std::uint32_t neighborCount =
                    collectCubeSphereNeighborTiles(projected, bandResolution, crossFaceNeighbors);
                tilesOut.insert(tilesOut.end(), crossFaceNeighbors.begin(), crossFaceNeighbors.begin() + neighborCount);
            }
        }
    }
}

void collectOverlappingMaterialBandTiles(const ImpactCraterCatalog& catalog,
                                         const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                         std::uint8_t tileFaceIndex, double tileMinimumU, double tileMaximumU,
                                         double tileMinimumV, double tileMaximumV, double coordinatePadding,
                                         std::uint32_t bandResolution, std::uint32_t generationId,
                                         bool hasMaterialOriginDrift, std::uint32_t initialVoronoiHint,
                                         std::vector<CubeSphereTileKey>& uniqueTilesOut) {
    uniqueTilesOut.clear();
    if (!hasMaterialOriginDrift) {
        appendOverlappingFaceBandTiles(tileFaceIndex, tileMinimumU, tileMaximumU, tileMinimumV, tileMaximumV,
                                       coordinatePadding, bandResolution, uniqueTilesOut);
    } else {
        const double midU = 0.5 * (tileMinimumU + tileMaximumU);
        const double midV = 0.5 * (tileMinimumV + tileMaximumV);
        const std::array<std::pair<double, double>, 5U> probeCoordinates{{
            {tileMinimumU, tileMinimumV},
            {tileMaximumU, tileMinimumV},
            {tileMinimumU, tileMaximumV},
            {tileMaximumU, tileMaximumV},
            {midU, midV},
        }};
        std::array<bool, 6U> faceActive{};
        std::array<double, 6U> faceMinU{};
        std::array<double, 6U> faceMaxU{};
        std::array<double, 6U> faceMinV{};
        std::array<double, 6U> faceMaxV{};
        std::uint32_t hintCell = initialVoronoiHint;
        for (const auto& [probeU, probeV] : probeCoordinates) {
            const core::Vector3Double worldDir = cubeSphereCoordinateToUnitDirection(tileFaceIndex, probeU, probeV);
            hintCell = locateNearestVoronoiCellFromHint(surfaceGrid, worldDir, hintCell);
            const core::Vector3Double materialDir = evaluateWorldToMaterialDirectionForGeneration(
                surfaceGrid, catalog, worldDir, hintCell, generationId, true);
            const CubeSphereFaceCoordinate projected = projectUnitDirectionToCubeSphereFace(materialDir);
            const std::uint8_t face = projected.faceIndex;
            if (!faceActive[face]) {
                faceActive[face] = true;
                faceMinU[face] = projected.coordinateU;
                faceMaxU[face] = projected.coordinateU;
                faceMinV[face] = projected.coordinateV;
                faceMaxV[face] = projected.coordinateV;
            } else {
                faceMinU[face] = std::min(faceMinU[face], projected.coordinateU);
                faceMaxU[face] = std::max(faceMaxU[face], projected.coordinateU);
                faceMinV[face] = std::min(faceMinV[face], projected.coordinateV);
                faceMaxV[face] = std::max(faceMaxV[face], projected.coordinateV);
            }
        }
        const double driftPadding = coordinatePadding + 0.015 * std::max(tileMaximumU - tileMinimumU, 0.002);
        for (std::uint8_t face = 0U; face < 6U; ++face) {
            if (faceActive[face]) {
                appendOverlappingFaceBandTiles(face, faceMinU[face], faceMaxU[face], faceMinV[face], faceMaxV[face],
                                               driftPadding, bandResolution, uniqueTilesOut);
            }
        }
    }
    std::sort(uniqueTilesOut.begin(), uniqueTilesOut.end(), CubeTileOrdering{});
    uniqueTilesOut.erase(std::unique(uniqueTilesOut.begin(), uniqueTilesOut.end()), uniqueTilesOut.end());
}

struct DeterministicImpactBandDescriptor {
    std::uint32_t bandIdentifier = 0U;
    std::uint32_t bandResolution = 0U;
    std::uint32_t slotsPerTile = mesoscaleSlotsPerTile;
    double minimumDiameterMeters = 40.0;
    double maximumDiameterMeters = 130.0;
    double saturationFluence = 0.006;
};

[[nodiscard]] std::uint32_t computeMicroImpactBandResolution(double planetRadiusMeters,
                                                             double maximumDiameterMeters) noexcept {
    constexpr double safetyCoefficient = std::numbers::pi / (2.0 * std::numbers::sqrt2 * 2.15);
    const double maximumEjectaRadius =
        0.5 * maximumDiameterMeters * simpleEjectaOuterRadiusMultiple * computeMaximumObliqueBoundingRadiusFactor();
    const double rawCount =
        std::floor((safetyCoefficient * std::max(planetRadiusMeters, 1'000.0)) / std::max(maximumEjectaRadius, 1.0));
    return static_cast<std::uint32_t>(std::clamp(rawCount, 32.0, 262'144.0));
}

void appendDeterministicImpactBandCraters(
    const ImpactCraterCatalog& catalog, const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    std::uint8_t tileFaceIndex, double tileOriginU, double tileEndU, double tileOriginV, double tileEndV,
    double inverseCellStep, double planetRadiusMeters, double gravityMetersPerSecondSquared,
    std::uint32_t initialVoronoiHint, bool hasMaterialOriginDrift, std::span<const std::uint32_t> touchedVoronoiCells,
    std::span<const std::uint32_t> activeGenerations, const DeterministicImpactBandDescriptor& band,
    std::vector<CubeSphereTileKey>& bandTilesScratch, std::vector<std::uint64_t>& activeFluenceBinsScratch,
    std::vector<BoundedSplatCrater>& activeCratersOut) {
    if (band.bandResolution == 0U || activeGenerations.empty() || !(band.saturationFluence > 0.0)) {
        return;
    }
    const double inverseMinimumDiameterSquared = 1.0 / (band.minimumDiameterMeters * band.minimumDiameterMeters);
    const double inverseMaximumDiameterSquared = 1.0 / (band.maximumDiameterMeters * band.maximumDiameterMeters);
    const double inverseDiameterSquaredSpan = inverseMaximumDiameterSquared - inverseMinimumDiameterSquared;
    const double maximumOuterRadius = 0.5 * band.maximumDiameterMeters * simpleEjectaOuterRadiusMultiple *
                                      computeMaximumObliqueBoundingRadiusFactor();
    const double coordinatePadding = (2.45 * maximumOuterRadius) / std::max(planetRadiusMeters, 1.0);
    const double inverseBandResolution = 1.0 / static_cast<double>(band.bandResolution);
    std::array<std::uint64_t, maximumOneRingActiveFluenceBinCount> cellFluenceBins{};

    for (const std::uint32_t generationId : activeGenerations) {
        activeFluenceBinsScratch.clear();
        const auto appendCellAndOneRingBins = [&](std::uint32_t centerCell) {
            const std::uint32_t binCount = collectOneRingActiveFluenceBins(
                surfaceGrid, catalog, centerCell, generationId, band.saturationFluence, cellFluenceBins);
            activeFluenceBinsScratch.insert(activeFluenceBinsScratch.end(), cellFluenceBins.begin(),
                                            cellFluenceBins.begin() + binCount);
        };
        for (const std::uint32_t voronoiCell : touchedVoronoiCells) {
            appendCellAndOneRingBins(voronoiCell);
            if (voronoiCell < surfaceGrid.totalCellCount) {
                const std::uint8_t neighborCount =
                    std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[voronoiCell], 6U);
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    appendCellAndOneRingBins(surfaceGrid.cellNeighborIndices[voronoiCell][slot]);
                }
            }
        }
        if (activeFluenceBinsScratch.empty()) {
            continue;
        }
        std::sort(activeFluenceBinsScratch.begin(), activeFluenceBinsScratch.end());
        activeFluenceBinsScratch.erase(std::unique(activeFluenceBinsScratch.begin(), activeFluenceBinsScratch.end()),
                                       activeFluenceBinsScratch.end());

        collectOverlappingMaterialBandTiles(catalog, surfaceGrid, tileFaceIndex, tileOriginU, tileEndU, tileOriginV,
                                            tileEndV, coordinatePadding, band.bandResolution, generationId,
                                            hasMaterialOriginDrift, initialVoronoiHint, bandTilesScratch);
        const std::uint64_t generationSeed =
            catalog.bombardmentSeed ^ (static_cast<std::uint64_t>(generationId) * 0xBF58476D1CE4E5B9ULL);
        std::uint32_t hintCell = initialVoronoiHint;
        for (const auto& bandTile : bandTilesScratch) {
            const std::uint64_t tileKeySeed =
                generationSeed ^ (static_cast<std::uint64_t>(band.bandIdentifier + 1U) * 0x9E3779B97F4A7C15ULL) ^
                (static_cast<std::uint64_t>(bandTile.faceIndex) << 48U) ^
                (static_cast<std::uint64_t>(bandTile.tileX) << 24U) ^ static_cast<std::uint64_t>(bandTile.tileY);
            for (const std::uint64_t binIndex : activeFluenceBinsScratch) {
                const std::uint64_t binTileSeed = tileKeySeed ^ (binIndex * 0x94D049BB133111EBULL);
                for (std::uint32_t slotIndex = 0U; slotIndex < band.slotsPerTile; ++slotIndex) {
                    const std::uint64_t hashZero =
                        advanceDeterministicImpactHash(binTileSeed ^ (slotIndex * 0xD1B54A32D192ED03ULL));
                    const double arrivalFluence =
                        (static_cast<double>(binIndex) + hashToUnitOpenClosedDouble(hashZero)) * band.saturationFluence;
                    const std::uint64_t hashFirst = advanceDeterministicImpactHash(hashZero);
                    const std::uint64_t hashSecond = advanceDeterministicImpactHash(hashFirst);
                    const std::uint64_t hashThird = advanceDeterministicImpactHash(hashSecond);
                    const double uniformDiameter =
                        std::clamp(hashToUnitOpenClosedDouble(hashFirst), 1.0e-12, 1.0 - 1.0e-12);
                    const double diameterMeters = std::clamp(
                        1.0 / std::sqrt(inverseMinimumDiameterSquared + uniformDiameter * inverseDiameterSquaredSpan),
                        band.minimumDiameterMeters, band.maximumDiameterMeters);
                    const double centerU =
                        -1.0 + 2.0 * (static_cast<double>(bandTile.tileX) + hashToUnitOpenClosedDouble(hashSecond)) *
                                   inverseBandResolution;
                    const double centerV =
                        -1.0 + 2.0 * (static_cast<double>(bandTile.tileY) + hashToUnitOpenClosedDouble(hashThird)) *
                                   inverseBandResolution;
                    const core::Vector3Double craterMaterialCenter =
                        cubeSphereCoordinateToUnitDirection(bandTile.faceIndex, centerU, centerV);
                    const core::Vector3Double craterWorldCenter = mapMaterialDirectionToWorldDirection(
                        surfaceGrid, catalog, craterMaterialCenter, generationId, hintCell, hasMaterialOriginDrift);
                    hintCell = locateNearestVoronoiCellFromHint(surfaceGrid, craterWorldCenter, hintCell);

                    if (readCellSurfaceGenerationId(catalog, hintCell) != generationId) {
                        continue;
                    }
                    const double ownerFluence =
                        static_cast<double>(catalog.cellImpactFluencePerSquareKilometer[hintCell]);
                    const double elapsedFluence = ownerFluence - arrivalFluence;
                    const double gardeningRetention =
                        evaluateMesoscaleImpactGardeningRetention(elapsedFluence, band.saturationFluence);
                    if (!(gardeningRetention > 0.0)) {
                        continue;
                    }
                    const std::uint64_t hashFourth = advanceDeterministicImpactHash(hashThird);
                    const std::uint64_t hashFifth = advanceDeterministicImpactHash(hashFourth);
                    const double impactAngleRadians =
                        sampleShoemakerImpactAngleRadians(hashToUnitOpenClosedDouble(hashFourth));
                    const double materialAzimuthRadians =
                        2.0 * std::numbers::pi * hashToUnitOpenClosedDouble(hashFifth);
                    const double worldAzimuthRadians =
                        hasMaterialOriginDrift ? transportImpactAzimuthRadians(craterMaterialCenter, craterWorldCenter,
                                                                               materialAzimuthRadians)
                                               : materialAzimuthRadians;
                    const double burialFillMeters =
                        evaluateBurialFillForArrivalFluence(catalog, hintCell, arrivalFluence);
                    const double cohortDegradation =
                        evaluateDegradationForArrivalFluence(catalog, hintCell, arrivalFluence);
                    const double totalRetention = (1.0 - cohortDegradation) * gardeningRetention;
                    if (!(totalRetention > 0.0)) {
                        continue;
                    }
                    const double degradationFraction = std::clamp(1.0 - totalRetention, 0.0, 1.0);
                    tryAppendBoundedCrater(
                        synthesizeMesoscaleCraterRecord(
                            craterWorldCenter, diameterMeters, gravityMetersPerSecondSquared, burialFillMeters,
                            degradationFraction, hintCell, impactAngleRadians, worldAzimuthRadians),
                        tileFaceIndex, tileOriginU, tileOriginV, inverseCellStep, planetRadiusMeters, activeCratersOut);
                }
            }
        }
    }
}

} // namespace

std::vector<BoundedSplatCrater> collectBoundedTileImpactCraters(
    const RegionalCrustSourceView& sourceView, std::uint8_t tileFaceIndex, std::uint32_t tileX, std::uint32_t tileY,
    std::uint32_t faceGridResolution, std::span<const std::uint32_t> touchedVoronoiCells, bool includeMacroCraters,
    std::uint32_t beginMesoscaleBand, std::uint32_t endMesoscaleBand, bool includeStageCMicroBands) {
    std::vector<BoundedSplatCrater> activeCraters;
    const auto* catalog = sourceView.impactCatalog;
    const auto* spatialIndex = sourceView.impactSpatialIndex;
    const auto* surfaceGrid = sourceView.surfaceGrid;
    if (catalog == nullptr || spatialIndex == nullptr || surfaceGrid == nullptr || !spatialIndex->hasAnyActiveCraters ||
        faceGridResolution == 0U) {
        return activeCraters;
    }

    const double tileOriginU = computeTileCellCoordinate(tileX, faceGridResolution, 0U);
    const double tileOriginV = computeTileCellCoordinate(tileY, faceGridResolution, 0U);
    const double tileEndU = computeTileCellCoordinate(tileX, faceGridResolution, regionalTileTotalSideCells - 1U);
    const double tileEndV = computeTileCellCoordinate(tileY, faceGridResolution, regionalTileTotalSideCells - 1U);
    const double cellStep =
        2.0 / (static_cast<double>(faceGridResolution) * static_cast<double>(regionalTileCoreSideCells));
    const double inverseCellStep = 1.0 / cellStep;
    const double planetRadiusMeters = spatialIndex->planetRadiusMeters;

    activeCraters.reserve(128U);
    if (includeMacroCraters && !catalog->macroCraters.empty() && !touchedVoronoiCells.empty()) {
        std::vector<std::uint32_t> uniqueMacroIndices;
        for (const std::uint32_t voronoiCell : touchedVoronoiCells) {
            if (voronoiCell + 1U >= spatialIndex->macroCellOffsets.size()) {
                continue;
            }
            const std::uint32_t beginOffset = spatialIndex->macroCellOffsets[voronoiCell];
            const std::uint32_t endOffset = spatialIndex->macroCellOffsets[voronoiCell + 1U];
            for (std::uint32_t slot = beginOffset; slot < endOffset; ++slot) {
                uniqueMacroIndices.push_back(spatialIndex->macroIndicesByCell[slot]);
            }
        }
        std::sort(uniqueMacroIndices.begin(), uniqueMacroIndices.end());
        uniqueMacroIndices.erase(std::unique(uniqueMacroIndices.begin(), uniqueMacroIndices.end()),
                                 uniqueMacroIndices.end());
        for (const std::uint32_t craterIndex : uniqueMacroIndices) {
            if (craterIndex < catalog->macroCraters.size()) {
                tryAppendBoundedCrater(catalog->macroCraters[craterIndex], tileFaceIndex, tileOriginU, tileOriginV,
                                       inverseCellStep, planetRadiusMeters, activeCraters);
            }
        }
    }

    double maximumTileFluence = 0.0;
    std::vector<std::uint32_t> activeGenerations;
    std::array<std::uint32_t, 8U> cellGenerations{};
    for (const std::uint32_t voronoiCell : touchedVoronoiCells) {
        if (voronoiCell < spatialIndex->cellMaximumOneRingFluence.size()) {
            maximumTileFluence =
                std::max(maximumTileFluence, static_cast<double>(spatialIndex->cellMaximumOneRingFluence[voronoiCell]));
        }
        const std::uint32_t count =
            collectOneRingActiveSurfaceGenerations(*surfaceGrid, *catalog, voronoiCell, cellGenerations);
        activeGenerations.insert(activeGenerations.end(), cellGenerations.begin(), cellGenerations.begin() + count);
    }
    std::sort(activeGenerations.begin(), activeGenerations.end());
    activeGenerations.erase(std::unique(activeGenerations.begin(), activeGenerations.end()), activeGenerations.end());

    const std::uint32_t clampedEndBand = std::min(endMesoscaleBand, mesoscaleBandCount);
    const bool hasMesoscaleWork = beginMesoscaleBand < clampedEndBand;
    if (!(maximumTileFluence > 0.0) || (!hasMesoscaleWork && !includeStageCMicroBands) ||
        catalog->cellImpactFluencePerSquareKilometer.size() != surfaceGrid->totalCellCount) {
        return activeCraters;
    }

    const double gravityMetersPerSecondSquared =
        std::clamp(catalog->referenceGravityMetersPerSecondSquared, 0.1, 100.0);
    const std::uint32_t initialVoronoiHint = touchedVoronoiCells.empty() ? 0U : touchedVoronoiCells.front();
    const bool hasDrift = spatialIndex->hasAnyMaterialOriginDrift;
    std::vector<CubeSphereTileKey> bandTiles;
    std::vector<std::uint64_t> activeFluenceBins;

    for (std::uint32_t bandIndex = beginMesoscaleBand; bandIndex < clampedEndBand; ++bandIndex) {
        const DeterministicImpactBandDescriptor band{
            .bandIdentifier = bandIndex,
            .bandResolution = spatialIndex->mesoscaleBandGridResolutions[bandIndex],
            .slotsPerTile = mesoscaleSlotsPerFluenceBin,
            .minimumDiameterMeters = mesoscaleBandMinimumDiameterMeters[bandIndex],
            .maximumDiameterMeters = mesoscaleBandMaximumDiameterMeters[bandIndex],
            .saturationFluence = mesoscaleBandSaturationFluence[bandIndex],
        };
        appendDeterministicImpactBandCraters(
            *catalog, *surfaceGrid, tileFaceIndex, tileOriginU, tileEndU, tileOriginV, tileEndV, inverseCellStep,
            planetRadiusMeters, gravityMetersPerSecondSquared, initialVoronoiHint, hasDrift, touchedVoronoiCells,
            activeGenerations, band, bandTiles, activeFluenceBins, activeCraters);
    }

    if (includeStageCMicroBands) {
        const std::array<DeterministicImpactBandDescriptor, 2U> stageCBands{{
            {
                .bandIdentifier = mesoscaleBandCount,
                .bandResolution = computeMicroImpactBandResolution(planetRadiusMeters, 40.0),
                .slotsPerTile = mesoscaleSlotsPerFluenceBin,
                .minimumDiameterMeters = 14.0,
                .maximumDiameterMeters = 40.0,
                .saturationFluence = 0.0045,
            },
            {
                .bandIdentifier = mesoscaleBandCount + 1U,
                .bandResolution = computeMicroImpactBandResolution(planetRadiusMeters, 14.0),
                .slotsPerTile = 3U,
                .minimumDiameterMeters = 4.5,
                .maximumDiameterMeters = 14.0,
                .saturationFluence = 0.0035,
            },
        }};
        for (const auto& band : stageCBands) {
            appendDeterministicImpactBandCraters(
                *catalog, *surfaceGrid, tileFaceIndex, tileOriginU, tileEndU, tileOriginV, tileEndV, inverseCellStep,
                planetRadiusMeters, gravityMetersPerSecondSquared, initialVoronoiHint, hasDrift, touchedVoronoiCells,
                activeGenerations, band, bandTiles, activeFluenceBins, activeCraters);
        }
    }
    return activeCraters;
}

} // namespace derivean::engine::regionalCrustCascade
