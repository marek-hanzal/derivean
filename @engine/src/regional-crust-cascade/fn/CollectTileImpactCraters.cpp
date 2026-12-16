// Cohesive single-owner bounded crater collector (~315 lines): collects authoritative macro craters plus
// Neukum-Ivanov-Hartmann (2001) deterministic mesoscale (40 m-4 km) and Stage C micro-scale (4.5-40 m) craters.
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
    const double maximumEjectaRadius = 0.5 * maximumDiameterMeters * simpleEjectaOuterRadiusMultiple;
    const double rawCount =
        std::floor((safetyCoefficient * std::max(planetRadiusMeters, 1'000.0)) / std::max(maximumEjectaRadius, 1.0));
    return static_cast<std::uint32_t>(std::clamp(rawCount, 32.0, 262'144.0));
}

void appendDeterministicImpactBandCraters(
    const ImpactCraterCatalog& catalog, const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    std::uint8_t tileFaceIndex, double tileOriginU, double tileEndU, double tileOriginV, double tileEndV,
    double inverseCellStep, double planetRadiusMeters, double gravityMetersPerSecondSquared, double maximumTileFluence,
    std::uint32_t initialVoronoiHint, const DeterministicImpactBandDescriptor& band,
    std::vector<CubeSphereTileKey>& bandTilesScratch, std::vector<BoundedSplatCrater>& activeCratersOut) {
    if (band.bandResolution == 0U) {
        return;
    }
    const double maximumUniformThreshold = -std::expm1(-maximumTileFluence / band.saturationFluence);
    const double inverseMinimumDiameterSquared = 1.0 / (band.minimumDiameterMeters * band.minimumDiameterMeters);
    const double inverseMaximumDiameterSquared = 1.0 / (band.maximumDiameterMeters * band.maximumDiameterMeters);
    const double inverseDiameterSquaredSpan = inverseMaximumDiameterSquared - inverseMinimumDiameterSquared;
    const double maximumOuterRadius = 0.5 * band.maximumDiameterMeters * simpleEjectaOuterRadiusMultiple;
    const double coordinatePadding = (2.45 * maximumOuterRadius) / std::max(planetRadiusMeters, 1.0);
    collectOverlappingMesoscaleTiles(tileFaceIndex, tileOriginU, tileEndU, tileOriginV, tileEndV, coordinatePadding,
                                     band.bandResolution, bandTilesScratch);

    const double inverseBandResolution = 1.0 / static_cast<double>(band.bandResolution);
    std::uint32_t hintCell = initialVoronoiHint;
    for (const auto& bandTile : bandTilesScratch) {
        const std::uint64_t tileKeySeed =
            catalog.bombardmentSeed ^ (static_cast<std::uint64_t>(band.bandIdentifier + 1U) * 0x9E3779B97F4A7C15ULL) ^
            (static_cast<std::uint64_t>(bandTile.faceIndex) << 48U) ^
            (static_cast<std::uint64_t>(bandTile.tileX) << 24U) ^ static_cast<std::uint64_t>(bandTile.tileY);
        for (std::uint32_t slotIndex = 0U; slotIndex < band.slotsPerTile; ++slotIndex) {
            const std::uint64_t hashZero =
                advanceDeterministicImpactHash(tileKeySeed ^ (slotIndex * 0xD1B54A32D192ED03ULL));
            const double uniformArrival = hashToUnitOpenClosedDouble(hashZero);
            if (uniformArrival >= maximumUniformThreshold) {
                continue;
            }
            const std::uint64_t hashFirst = advanceDeterministicImpactHash(hashZero);
            const std::uint64_t hashSecond = advanceDeterministicImpactHash(hashFirst);
            const std::uint64_t hashThird = advanceDeterministicImpactHash(hashSecond);
            const double uniformDiameter = std::clamp(hashToUnitOpenClosedDouble(hashFirst), 1.0e-12, 1.0 - 1.0e-12);
            const double diameterMeters = std::clamp(
                1.0 / std::sqrt(inverseMinimumDiameterSquared + uniformDiameter * inverseDiameterSquaredSpan),
                band.minimumDiameterMeters, band.maximumDiameterMeters);
            const double centerU =
                -1.0 + 2.0 * (static_cast<double>(bandTile.tileX) + hashToUnitOpenClosedDouble(hashSecond)) *
                           inverseBandResolution;
            const double centerV =
                -1.0 + 2.0 * (static_cast<double>(bandTile.tileY) + hashToUnitOpenClosedDouble(hashThird)) *
                           inverseBandResolution;
            const core::Vector3Double craterCenter =
                cubeSphereCoordinateToUnitDirection(bandTile.faceIndex, centerU, centerV);
            hintCell = locateNearestVoronoiCellFromHint(surfaceGrid, craterCenter, hintCell);

            const double arrivalFluence = -band.saturationFluence * std::log(std::max(1.0 - uniformArrival, 1.0e-12));
            if (static_cast<double>(catalog.cellImpactFluencePerSquareKilometer[hintCell]) <= arrivalFluence) {
                continue;
            }
            const bool isBuried =
                hintCell < catalog.cellImpactBurialFluenceCeiling.size() &&
                hintCell < catalog.cellImpactBurialDepthMeters.size() &&
                arrivalFluence <= static_cast<double>(catalog.cellImpactBurialFluenceCeiling[hintCell]);
            const double burialFillMeters =
                isBuried ? static_cast<double>(catalog.cellImpactBurialDepthMeters[hintCell]) : 0.0;
            const double degradation = hintCell < catalog.cellImpactDegradation.size()
                                           ? static_cast<double>(catalog.cellImpactDegradation[hintCell])
                                           : 0.0;
            tryAppendBoundedCrater(
                synthesizeMesoscaleCraterRecord(craterCenter, diameterMeters, gravityMetersPerSecondSquared,
                                                burialFillMeters, degradation, hintCell),
                tileFaceIndex, tileOriginU, tileOriginV, inverseCellStep, planetRadiusMeters, activeCratersOut);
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
    for (const std::uint32_t voronoiCell : touchedVoronoiCells) {
        if (voronoiCell < spatialIndex->cellMaximumOneRingFluence.size()) {
            maximumTileFluence =
                std::max(maximumTileFluence, static_cast<double>(spatialIndex->cellMaximumOneRingFluence[voronoiCell]));
        }
    }
    const std::uint32_t clampedEndBand = std::min(endMesoscaleBand, mesoscaleBandCount);
    const bool hasMesoscaleWork = beginMesoscaleBand < clampedEndBand;
    if (!(maximumTileFluence > 0.0) || (!hasMesoscaleWork && !includeStageCMicroBands) ||
        catalog->cellImpactFluencePerSquareKilometer.size() != surfaceGrid->totalCellCount) {
        return activeCraters;
    }

    const double gravityMetersPerSecondSquared =
        std::clamp(catalog->referenceGravityMetersPerSecondSquared, 0.1, 100.0);
    const std::uint32_t initialVoronoiHint = touchedVoronoiCells.empty() ? 0U : touchedVoronoiCells.front();
    std::vector<CubeSphereTileKey> bandTiles;

    for (std::uint32_t bandIndex = beginMesoscaleBand; bandIndex < clampedEndBand; ++bandIndex) {
        const DeterministicImpactBandDescriptor band{
            .bandIdentifier = bandIndex,
            .bandResolution = spatialIndex->mesoscaleBandGridResolutions[bandIndex],
            .slotsPerTile = mesoscaleSlotsPerTile,
            .minimumDiameterMeters = mesoscaleBandMinimumDiameterMeters[bandIndex],
            .maximumDiameterMeters = mesoscaleBandMaximumDiameterMeters[bandIndex],
            .saturationFluence = mesoscaleBandSaturationFluence[bandIndex],
        };
        appendDeterministicImpactBandCraters(*catalog, *surfaceGrid, tileFaceIndex, tileOriginU, tileEndU, tileOriginV,
                                             tileEndV, inverseCellStep, planetRadiusMeters,
                                             gravityMetersPerSecondSquared, maximumTileFluence, initialVoronoiHint,
                                             band, bandTiles, activeCraters);
    }

    if (includeStageCMicroBands) {
        // Neukum, Ivanov & Hartmann (2001) sub-40 m small-crater continuation into Stage C (14-40 m & 4.5-14 m).
        const std::array<DeterministicImpactBandDescriptor, 2U> stageCBands{{
            {
                .bandIdentifier = mesoscaleBandCount,
                .bandResolution = computeMicroImpactBandResolution(planetRadiusMeters, 40.0),
                .slotsPerTile = 8U,
                .minimumDiameterMeters = 14.0,
                .maximumDiameterMeters = 40.0,
                .saturationFluence = 0.0045,
            },
            {
                .bandIdentifier = mesoscaleBandCount + 1U,
                .bandResolution = computeMicroImpactBandResolution(planetRadiusMeters, 14.0),
                .slotsPerTile = 4U,
                .minimumDiameterMeters = 4.5,
                .maximumDiameterMeters = 14.0,
                .saturationFluence = 0.0035,
            },
        }};
        for (const auto& band : stageCBands) {
            appendDeterministicImpactBandCraters(*catalog, *surfaceGrid, tileFaceIndex, tileOriginU, tileEndU,
                                                 tileOriginV, tileEndV, inverseCellStep, planetRadiusMeters,
                                                 gravityMetersPerSecondSquared, maximumTileFluence, initialVoronoiHint,
                                                 band, bandTiles, activeCraters);
        }
    }
    return activeCraters;
}

} // namespace derivean::engine::regionalCrustCascade
