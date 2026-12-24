#include "crustal-impacts/fn/MesoscaleCraterTileSynthesis.hpp"

#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::crustalImpacts {

MesoscaleBandTileMetrics computeMesoscaleBandTileMetrics(std::uint32_t bandIndex, std::uint32_t gridResolution,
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

bool tryEvaluateMesoscaleTileSlotCandidate(const CubeSphereTileKey& tile, const MesoscaleBandTileMetrics& metrics,
                                           const core::Vector3Double& anchorMaterialDirection,
                                           double materialRadiusPaddingMeters, double inversePlanetRadiusMeters,
                                           double chordPaddingFactor, bool applySameFaceTileCull,
                                           double tileDistanceSquared, std::uint64_t hashFirst, std::uint64_t hashThird,
                                           double craterScaledU, double craterScaledV,
                                           MesoscaleTileCandidateGeometry& candidateOut) noexcept {
    if (applySameFaceTileCull && tileDistanceSquared >= metrics.bandMaximumTileSpanSquared) {
        return false;
    }
    const std::uint64_t hashFourth = advanceDeterministicImpactHash(hashThird);
    const double uniformDiameter = std::clamp(hashToUnitOpenClosedDouble(hashFirst), 1.0e-12, 1.0 - 1.0e-12);
    const double inverseDiameterSquared =
        metrics.inverseMinimumDiameterSquared + uniformDiameter * metrics.inverseDiameterSquaredSpan;
    const double uniformAngle = hashToUnitOpenClosedDouble(hashFourth);
    const bool isGrazingAngle = uniformAngle < mesoscaleGrazingUniformThreshold;
    if (applySameFaceTileCull && !isGrazingAngle &&
        tileDistanceSquared * inverseDiameterSquared >= metrics.circularTileRadiusCoefficientSquared) {
        return false;
    }

    const double diameterMeters = std::clamp(1.0 / std::sqrt(inverseDiameterSquared), metrics.minimumDiameterMeters,
                                             metrics.maximumDiameterMeters);
    const double impactAngleRadians = sampleShoemakerImpactAngleRadians(uniformAngle);
    const double semiMajorFactor = isGrazingAngle ? computeObliqueCraterSemiMajorFactor(impactAngleRadians) : 1.0;
    const double maximumOuterRadiusMeters = 0.5 * diameterMeters * simpleEjectaOuterRadiusMultiple * semiMajorFactor;
    const double maximumTileSpan = maximumOuterRadiusMeters * metrics.inverseConservativeTileWidth * chordPaddingFactor;
    const double maximumTileSpanSquared = maximumTileSpan * maximumTileSpan;
    if (applySameFaceTileCull && tileDistanceSquared >= maximumTileSpanSquared) {
        return false;
    }

    const double centerU = -1.0 + 2.0 * craterScaledU * metrics.inverseResolution;
    const double centerV = -1.0 + 2.0 * craterScaledV * metrics.inverseResolution;
    const core::Vector3Double craterMaterialCenter =
        cubeSphereCoordinateToUnitDirection(tile.faceIndex, centerU, centerV);
    const double deltaX = anchorMaterialDirection.coordinateX - craterMaterialCenter.coordinateX;
    const double deltaY = anchorMaterialDirection.coordinateY - craterMaterialCenter.coordinateY;
    const double deltaZ = anchorMaterialDirection.coordinateZ - craterMaterialCenter.coordinateZ;
    const double chordSquared = deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ;
    const double pointMaximumMaterialChord =
        (maximumOuterRadiusMeters * inversePlanetRadiusMeters) * chordPaddingFactor;
    const double effectiveMaximumMaterialChord =
        materialRadiusPaddingMeters > 0.0
            ? (((maximumOuterRadiusMeters + materialRadiusPaddingMeters) * inversePlanetRadiusMeters) *
               chordPaddingFactor)
            : pointMaximumMaterialChord;
    if (chordSquared >= effectiveMaximumMaterialChord * effectiveMaximumMaterialChord) {
        return false;
    }

    candidateOut = MesoscaleTileCandidateGeometry{
        .craterMaterialCenter = craterMaterialCenter,
        .diameterMeters = diameterMeters,
        .impactAngleRadians = impactAngleRadians,
        .inverseDiameterSquared = inverseDiameterSquared,
        .maximumOuterRadiusMeters = maximumOuterRadiusMeters,
        .maximumTileSpanSquared = maximumTileSpanSquared,
        .pointMaximumMaterialChord = pointMaximumMaterialChord,
        .hashFourth = hashFourth,
        .isGrazingAngle = isGrazingAngle,
    };
    return true;
}

bool trySynthesizePreparedMesoscaleCrater(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const ImpactCraterSpatialIndex& spatialIndex, const core::Vector3Double& craterMaterialCenter,
    const core::Vector3Double& craterWorldCenter, std::uint32_t generationIdentifier, std::uint32_t hintCellIndex,
    double arrivalFluence, double saturationFluence, std::uint64_t hashFourth, double diameterMeters,
    double impactAngleRadians, double gravityMetersPerSecondSquared, ImpactCraterRecord& synthesizedOut,
    PreparedObliqueCraterGeometry& geometryOut, double& burialFillMetersOut, std::uint32_t bandIndex) noexcept {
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
    const double ownerRigidCoherence =
        (spatialIndex.hasAnyMaterialOriginDrift && ownerCell < spatialIndex.cellMaterialRigidCoherence.size())
            ? spatialIndex.cellMaterialRigidCoherence[ownerCell]
            : 1.0;
    const double totalRetention = (1.0 - cohortDegradation) * gardeningRetention * ownerRigidCoherence;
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

double evaluateMesoscaleTriangleCoherenceWeight(const ImpactCraterCatalog& catalog,
                                                const ImpactCraterSpatialIndex& spatialIndex,
                                                const std::array<std::uint32_t, 3U>& vertexCells,
                                                const std::array<double, 3U>& canonicalWeights,
                                                std::uint32_t generationIdentifier, std::uint32_t bandIndex,
                                                double arrivalFluence, double saturationFluence,
                                                std::uint64_t fluenceBinIndex) noexcept {
    if (!(saturationFluence > 0.0)) {
        return 0.0;
    }
    const bool useRigidCoherence =
        spatialIndex.hasAnyMaterialOriginDrift &&
        spatialIndex.cellMaterialRigidCoherence.size() == catalog.cellImpactFluencePerSquareKilometer.size();
    const double horizonFluence = mesoscaleGardeningHorizonSaturationMultiple * saturationFluence;
    double supportWeight = 0.0;
    double coherentSupportWeight = 0.0;
    bool allActiveCornersFullSupport = true;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const double weight = canonicalWeights[corner];
        if (!(weight > 0.0)) {
            continue;
        }
        const std::uint32_t cellIndex = vertexCells[corner];
        bool cornerSupports = false;
        if (readCellSurfaceGenerationId(catalog, cellIndex) == generationIdentifier) {
            const double cellFluence = readCellMesoscaleBandFluence(catalog, cellIndex, bandIndex);
            if (cellFluence > arrivalFluence) {
                const double minimumActiveFluence = std::max(0.0, cellFluence - horizonFluence);
                const std::uint64_t minimumBin =
                    static_cast<std::uint64_t>(std::floor(minimumActiveFluence / saturationFluence));
                if (fluenceBinIndex >= minimumBin) {
                    cornerSupports = true;
                }
            }
        }
        if (!cornerSupports) {
            allActiveCornersFullSupport = false;
            continue;
        }
        supportWeight += weight;
        const double cornerCoherence = useRigidCoherence ? spatialIndex.cellMaterialRigidCoherence[cellIndex] : 1.0;
        if (cornerCoherence < 1.0) {
            allActiveCornersFullSupport = false;
        }
        coherentSupportWeight += weight * cornerCoherence;
    }
    if (allActiveCornersFullSupport && supportWeight > 0.0) {
        return 1.0;
    }
    if (!(supportWeight > 0.0) || !(coherentSupportWeight > 0.0)) {
        return 0.0;
    }
    const double supportEnvelope = evaluateQuinticSmoothstep(0.0, 0.25, supportWeight);
    const double localRigidCoherence = std::clamp(coherentSupportWeight / supportWeight, 0.0, 1.0);
    return supportEnvelope * localRigidCoherence;
}

bool hasCoherentTriangleGenerationSupport(const ImpactCraterCatalog& catalog,
                                          const ImpactCraterSpatialIndex& spatialIndex,
                                          const std::array<std::uint32_t, 3U>& vertexCells,
                                          const std::array<double, 3U>& canonicalWeights,
                                          std::uint32_t generationIdentifier) noexcept {
    const bool useRigidCoherence =
        spatialIndex.hasAnyMaterialOriginDrift &&
        spatialIndex.cellMaterialRigidCoherence.size() == catalog.cellImpactFluencePerSquareKilometer.size();
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        if (!(canonicalWeights[corner] > 0.0)) {
            continue;
        }
        const std::uint32_t cellIndex = vertexCells[corner];
        if (readCellSurfaceGenerationId(catalog, cellIndex) != generationIdentifier) {
            continue;
        }
        if (!useRigidCoherence || spatialIndex.cellMaterialRigidCoherence[cellIndex] > 0.0) {
            return true;
        }
    }
    return false;
}

} // namespace derivean::simulation::crustalImpacts
