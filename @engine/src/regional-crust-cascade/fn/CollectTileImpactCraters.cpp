#include "regional-crust-cascade/fn/CollectTileImpactCraters.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/CubeSphereTileProjection.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"

#include <algorithm>
#include <array>
#include <cmath>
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
    const double outerMultiple = computeEjectaOuterRadiusMultiple(static_cast<double>(record.complexityBlend));
    const double outerRadiusMeters = static_cast<double>(record.rimRadiusMeters) * outerMultiple;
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

void collectOverlappingMesoscaleTiles(std::uint8_t tileFaceIndex, double tileMinimumU, double tileMaximumU,
                                      double tileMinimumV, double tileMaximumV, double coordinatePadding,
                                      std::uint32_t bandResolution, std::vector<CubeSphereTileKey>& uniqueTilesOut) {
    uniqueTilesOut.clear();
    if (bandResolution == 0U) {
        return;
    }
    const double resolutionDouble = static_cast<double>(bandResolution);
    const auto toBandIndex = [&](double coordinate) noexcept {
        return static_cast<std::int32_t>(std::floor(0.5 * (coordinate + 1.0) * resolutionDouble));
    };
    const std::int32_t minimumX = toBandIndex(tileMinimumU - coordinatePadding);
    const std::int32_t maximumX = toBandIndex(tileMaximumU + coordinatePadding);
    const std::int32_t minimumY = toBandIndex(tileMinimumV - coordinatePadding);
    const std::int32_t maximumY = toBandIndex(tileMaximumV + coordinatePadding);
    const double inverseResolution = 1.0 / resolutionDouble;
    const auto resolutionSigned = static_cast<std::int32_t>(bandResolution);

    std::array<CubeSphereTileKey, 9U> crossFaceNeighbors{};
    for (std::int32_t candidateY = minimumY; candidateY <= maximumY; ++candidateY) {
        for (std::int32_t candidateX = minimumX; candidateX <= maximumX; ++candidateX) {
            if (candidateX >= 0 && candidateX < resolutionSigned && candidateY >= 0 && candidateY < resolutionSigned) {
                uniqueTilesOut.push_back(
                    {tileFaceIndex, static_cast<std::uint32_t>(candidateX), static_cast<std::uint32_t>(candidateY)});
            } else {
                const double centerU = -1.0 + 2.0 * (static_cast<double>(candidateX) + 0.5) * inverseResolution;
                const double centerV = -1.0 + 2.0 * (static_cast<double>(candidateY) + 0.5) * inverseResolution;
                const auto projected = projectUnitDirectionToCubeSphereTile(
                    cubeSphereCoordinateToUnitDirection(tileFaceIndex, centerU, centerV), bandResolution);
                const std::uint32_t neighborCount =
                    collectCubeSphereNeighborTiles(projected, bandResolution, crossFaceNeighbors);
                uniqueTilesOut.insert(uniqueTilesOut.end(), crossFaceNeighbors.begin(),
                                      crossFaceNeighbors.begin() + neighborCount);
            }
        }
    }
    std::sort(uniqueTilesOut.begin(), uniqueTilesOut.end(), CubeTileOrdering{});
    uniqueTilesOut.erase(std::unique(uniqueTilesOut.begin(), uniqueTilesOut.end()), uniqueTilesOut.end());
}

} // namespace

std::vector<BoundedSplatCrater> collectBoundedTileImpactCraters(
    const RegionalCrustSourceView& sourceView, std::uint8_t tileFaceIndex, std::uint32_t tileX, std::uint32_t tileY,
    std::uint32_t faceGridResolution, std::span<const std::uint32_t> touchedVoronoiCells, bool includeMacroCraters,
    std::uint32_t beginMesoscaleBand, std::uint32_t endMesoscaleBand) {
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
    for (const std::uint32_t voronoiCell : touchedVoronoiCells) {
        if (voronoiCell < spatialIndex->cellMaximumOneRingFluence.size()) {
            maximumTileFluence =
                std::max(maximumTileFluence, static_cast<double>(spatialIndex->cellMaximumOneRingFluence[voronoiCell]));
        }
    }
    const std::uint32_t clampedEndBand = std::min(endMesoscaleBand, mesoscaleBandCount);
    if (!(maximumTileFluence > 0.0) || beginMesoscaleBand >= clampedEndBand ||
        catalog->cellImpactFluencePerSquareKilometer.size() != surfaceGrid->totalCellCount) {
        return activeCraters;
    }

    const double gravityMetersPerSecondSquared =
        std::clamp(catalog->referenceGravityMetersPerSecondSquared, 0.1, 100.0);
    const std::uint32_t initialVoronoiHint = touchedVoronoiCells.empty() ? 0U : touchedVoronoiCells.front();
    std::vector<CubeSphereTileKey> bandTiles;

    for (std::uint32_t bandIndex = beginMesoscaleBand; bandIndex < clampedEndBand; ++bandIndex) {
        const std::uint32_t bandResolution = spatialIndex->mesoscaleBandGridResolutions[bandIndex];
        if (bandResolution == 0U) {
            continue;
        }
        const double minimumDiameter = mesoscaleBandMinimumDiameterMeters[bandIndex];
        const double maximumDiameter = mesoscaleBandMaximumDiameterMeters[bandIndex];
        const double saturationFluence = mesoscaleBandSaturationFluence[bandIndex];
        const double maximumUniformThreshold = -std::expm1(-maximumTileFluence / saturationFluence);
        const double inverseMinimumDiameterSquared = 1.0 / (minimumDiameter * minimumDiameter);
        const double inverseMaximumDiameterSquared = 1.0 / (maximumDiameter * maximumDiameter);
        const double inverseDiameterSquaredSpan = inverseMaximumDiameterSquared - inverseMinimumDiameterSquared;
        const double maximumOuterRadius = 0.5 * maximumDiameter * simpleEjectaOuterRadiusMultiple;
        const double coordinatePadding = (2.45 * maximumOuterRadius) / std::max(planetRadiusMeters, 1.0);
        collectOverlappingMesoscaleTiles(tileFaceIndex, tileOriginU, tileEndU, tileOriginV, tileEndV, coordinatePadding,
                                         bandResolution, bandTiles);

        const double inverseBandResolution = 1.0 / static_cast<double>(bandResolution);
        std::uint32_t hintCell = initialVoronoiHint;
        for (const auto& bandTile : bandTiles) {
            const std::uint64_t tileKeySeed =
                catalog->bombardmentSeed ^ (static_cast<std::uint64_t>(bandIndex + 1U) * 0x9E3779B97F4A7C15ULL) ^
                (static_cast<std::uint64_t>(bandTile.faceIndex) << 48U) ^
                (static_cast<std::uint64_t>(bandTile.tileX) << 24U) ^ static_cast<std::uint64_t>(bandTile.tileY);
            for (std::uint32_t slotIndex = 0U; slotIndex < mesoscaleSlotsPerTile; ++slotIndex) {
                const std::uint64_t hashZero =
                    advanceDeterministicImpactHash(tileKeySeed ^ (slotIndex * 0xD1B54A32D192ED03ULL));
                const double uniformArrival = hashToUnitOpenClosedDouble(hashZero);
                if (uniformArrival >= maximumUniformThreshold) {
                    continue;
                }
                const std::uint64_t hashFirst = advanceDeterministicImpactHash(hashZero);
                const std::uint64_t hashSecond = advanceDeterministicImpactHash(hashFirst);
                const std::uint64_t hashThird = advanceDeterministicImpactHash(hashSecond);
                const double uniformDiameter =
                    std::clamp(hashToUnitOpenClosedDouble(hashFirst), 1.0e-12, 1.0 - 1.0e-12);
                const double diameterMeters = std::clamp(
                    1.0 / std::sqrt(inverseMinimumDiameterSquared + uniformDiameter * inverseDiameterSquaredSpan),
                    minimumDiameter, maximumDiameter);
                const double centerU =
                    -1.0 + 2.0 * (static_cast<double>(bandTile.tileX) + hashToUnitOpenClosedDouble(hashSecond)) *
                               inverseBandResolution;
                const double centerV =
                    -1.0 + 2.0 * (static_cast<double>(bandTile.tileY) + hashToUnitOpenClosedDouble(hashThird)) *
                               inverseBandResolution;
                const core::Vector3Double craterCenter =
                    cubeSphereCoordinateToUnitDirection(bandTile.faceIndex, centerU, centerV);
                hintCell = locateNearestVoronoiCellFromHint(*surfaceGrid, craterCenter, hintCell);

                const double arrivalFluence = -saturationFluence * std::log(std::max(1.0 - uniformArrival, 1.0e-12));
                if (static_cast<double>(catalog->cellImpactFluencePerSquareKilometer[hintCell]) <= arrivalFluence) {
                    continue;
                }
                const bool isBuried =
                    hintCell < catalog->cellImpactBurialFluenceCeiling.size() &&
                    hintCell < catalog->cellImpactBurialDepthMeters.size() &&
                    arrivalFluence <= static_cast<double>(catalog->cellImpactBurialFluenceCeiling[hintCell]);
                const double burialFillMeters =
                    isBuried ? static_cast<double>(catalog->cellImpactBurialDepthMeters[hintCell]) : 0.0;
                const double degradation = hintCell < catalog->cellImpactDegradation.size()
                                               ? static_cast<double>(catalog->cellImpactDegradation[hintCell])
                                               : 0.0;
                tryAppendBoundedCrater(
                    synthesizeMesoscaleCraterRecord(craterCenter, diameterMeters, gravityMetersPerSecondSquared,
                                                    burialFillMeters, degradation, hintCell),
                    tileFaceIndex, tileOriginU, tileOriginV, inverseCellStep, planetRadiusMeters, activeCraters);
            }
        }
    }
    return activeCraters;
}

} // namespace derivean::engine::regionalCrustCascade
