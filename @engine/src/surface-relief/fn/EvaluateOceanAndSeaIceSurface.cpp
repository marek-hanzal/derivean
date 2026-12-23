#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/InternalMagmaCrustVoronoi.hpp"
#include "surface-relief/fn/InterpolateOceanWindWaveDecomposition.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

struct SeaIceFloeScaleDescriptor {
    double cellSizeMeters;
    double baseLeadHalfWidthMeters;
    double reliefWeight;
    double albedoWeight;
    std::uint64_t seedSalt;
};

// Three-scale jagged polygonal sea-ice floe cascade reusing detail::evaluateVoronoiPlate3d: brash/pancake floes
// (16 m), coastal pack floes (75 m), and macro tabular floes (420 m).
constexpr std::array<SeaIceFloeScaleDescriptor, 3U> seaIceFloeScaleCascade{{
    {16.0, 0.35, 0.35, 0.45, 0x41B2C3D4E5F60718ULL},
    {75.0, 1.40, 0.45, 0.65, 0x92A3B4C5D6E7F809ULL},
    {420.0, 6.50, 0.20, 0.35, 0xE3F405162738495AULL},
}};

} // namespace

void applyOceanAndSeaIceSurfaceOverlay(const SurfaceHydrosphereReliefFields& hydrosphere,
                                       const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                       const std::array<double, 3U>& barycentricWeights,
                                       glm::dvec3 surfaceDirectionUnit, double planetRadiusMeters,
                                       std::uint64_t planetSeed, double surfaceTemperatureKelvin,
                                       double& elevationMetersInOut, glm::vec3* matteAlbedoRgbInOut,
                                       double filterWidthMeters,
                                       OceanAndSeaIceSurfaceDecomposition* decompositionOut) noexcept {
    if (decompositionOut != nullptr) {
        *decompositionOut = OceanAndSeaIceSurfaceDecomposition{
            .solidBedElevationMeters = elevationMetersInOut,
            .dryBedAlbedoRgb = matteAlbedoRgbInOut != nullptr ? *matteAlbedoRgbInOut : glm::vec3{0.0f},
        };
    }
    const std::size_t cellCount = hydrosphere.cellWaterDepthMeters.size();
    if (cellCount == 0U || hydrosphere.cellWaterSurfaceElevationMeters.size() != cellCount ||
        vertexCellIndices[0U] >= cellCount || vertexCellIndices[1U] >= cellCount ||
        vertexCellIndices[2U] >= cellCount) {
        return;
    }

    double wetWeightSum = 0.0;
    double weightedWaterSurfaceElevation = 0.0;
    double weightedIceFraction = 0.0;
    double weightedIceThickness = 0.0;
    const bool hasIceData = hydrosphere.cellSurfaceIceFraction.size() == cellCount &&
                            hydrosphere.cellSeaIceThicknessMeters.size() == cellCount;

    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = vertexCellIndices[corner];
        if (static_cast<double>(hydrosphere.cellWaterDepthMeters[cellIndex]) > 0.0) {
            const double weight = std::max(0.0, barycentricWeights[corner]);
            wetWeightSum += weight;
            weightedWaterSurfaceElevation += weight * hydrosphere.cellWaterSurfaceElevationMeters[cellIndex];
            if (hasIceData) {
                weightedIceFraction += weight * static_cast<double>(hydrosphere.cellSurfaceIceFraction[cellIndex]);
                weightedIceThickness += weight * static_cast<double>(hydrosphere.cellSeaIceThicknessMeters[cellIndex]);
            }
        }
    }
    if (!(wetWeightSum > 1.0e-9)) {
        return;
    }

    const bool elevationOnly = (matteAlbedoRgbInOut == nullptr);
    const double localWaterSurfaceElevationMeters = weightedWaterSurfaceElevation / wetWeightSum;
    const double rawWaterDepthMeters = localWaterSurfaceElevationMeters - elevationMetersInOut;
    if (elevationOnly && decompositionOut == nullptr && !(rawWaterDepthMeters > 0.0)) {
        return;
    }

    const double wetDomainWeight = computeHydrosphereWetDomainWeight(hydrosphere, vertexCellIndices, barycentricWeights,
                                                                     wetWeightSum, localWaterSurfaceElevationMeters);
    if (!(wetDomainWeight > 0.0)) {
        return;
    }
    if (decompositionOut != nullptr) {
        decompositionOut->waterSurfaceReferenceElevationMeters = localWaterSurfaceElevationMeters;
        decompositionOut->hasNearbyWaterSurface = true;
    }
    const double wetCornerIceFraction = hasIceData ? std::clamp(weightedIceFraction / wetWeightSum, 0.0, 1.0) : 0.0;
    const double localIceFraction = wetCornerIceFraction * wetDomainWeight;
    const double liquidShoreFactor = 1.0 - magmaCrustSmoothRamp(localIceFraction, 0.65, 0.90);
    if (!(rawWaterDepthMeters > 0.0)) {
        if (!elevationOnly && liquidShoreFactor > 1.0e-4) {
            const double localWaveHeightMeters = interpolateWetCornerSignificantWaveHeightMeters(
                hydrosphere, vertexCellIndices, barycentricWeights, wetWeightSum);
            applyCoastalSwashWetRockAlbedo(*matteAlbedoRgbInOut, -rawWaterDepthMeters, localWaveHeightMeters,
                                           wetDomainWeight * liquidShoreFactor);
        }
        return;
    }

    const double effectiveWaterDepthMeters = rawWaterDepthMeters * wetDomainWeight;
    const double seabedWetnessFraction =
        wetDomainWeight * std::max(liquidShoreFactor, magmaCrustSmoothRamp(effectiveWaterDepthMeters, 0.0, 0.05));
    elevationMetersInOut += effectiveWaterDepthMeters;
    if (decompositionOut != nullptr) {
        decompositionOut->effectiveWaterDepthMeters = effectiveWaterDepthMeters;
        decompositionOut->waterSurfaceReferenceElevationMeters =
            decompositionOut->solidBedElevationMeters + effectiveWaterDepthMeters;
        decompositionOut->seabedWetnessFraction = static_cast<float>(seabedWetnessFraction);
        decompositionOut->hasWater = true;
        populateOceanWindWaveDecomposition(hydrosphere, vertexCellIndices, barycentricWeights, wetWeightSum,
                                           wetDomainWeight, *decompositionOut);
    }
    glm::vec3 waterAlbedo{};
    if (!elevationOnly) {
        waterAlbedo =
            evaluatePopeFryWaterAlbedoRgb(*matteAlbedoRgbInOut, effectiveWaterDepthMeters, seabedWetnessFraction);
        *matteAlbedoRgbInOut = waterAlbedo;
    }
    if (!hasIceData || !(localIceFraction > 1.0e-4)) {
        return;
    }

    // Recover physical in-floe thickness from cell-average sea-ice thickness, clamp grounded coastal ice by available
    // seawater depth (Archimedes draft ratio rho_ice / rho_sw), and taper freeboard smoothly at shores and ice margins.
    const double maximumFloatingThicknessMeters =
        effectiveWaterDepthMeters / simulation::columnHydrosphere::archimedesSeaIceDraftRatio;
    const double cellAverageIceThicknessMeters = std::max(0.0, weightedIceThickness / wetWeightSum);
    const double inFloeIceThicknessMeters =
        std::min(cellAverageIceThicknessMeters / std::max(wetCornerIceFraction, 0.05), maximumFloatingThicknessMeters);
    const double shorelineIceTaper = magmaCrustSmoothRamp(effectiveWaterDepthMeters, 0.05, 0.60);
    const double iceMarginTaper = magmaCrustSmoothRamp(localIceFraction, 1.0e-4, 0.08);
    const double archimedesFreeboardMeters =
        std::min(inFloeIceThicknessMeters * simulation::columnHydrosphere::archimedesSeaIceFreeboardRatio, 2.5) *
        shorelineIceTaper * iceMarginTaper;

    // Canonical 0.25 m elevation filter width ensures exact agreement across LOD seams and collision samplers.
    constexpr double canonicalElevationFilterWidthMeters = 0.25;
    const double effectiveAlbedoFilterWidthMeters = filterWidthMeters <= 0.55 ? 0.25 : filterWidthMeters;
    const glm::dvec3 worldMeters = surfaceDirectionUnit * std::max(planetRadiusMeters, 10'000.0);
    const std::uint64_t seaIceSeed = derivePlanetarySeaIceFloeSeed(planetSeed);
    const double localFlexuralBreakup =
        interpolateSeaIceFlexuralBreakupFraction(hydrosphere, vertexCellIndices, barycentricWeights, wetWeightSum);
    const std::array<double, 3U> flexuralReliefWeights = computeSeaIceFlexuralScaleWeights(localFlexuralBreakup);
    // Area-conserving 3D Voronoi floe union: each scale targets ice fraction p_i = 1 - (1 - c)^w_i via the 3D Voronoi
    // erosion law w_lead / L = 0.60 * (1 - cbrt(p_i)), so prod(1 - p_i) = 1 - c while every discrete floe interior
    // reaches full 1.0 presence and true Archimedes freeboard rather than ghost-averaging across independent scales.
    constexpr double voronoiCellInradiusScale = 0.60;
    const double openWaterFraction = std::clamp(1.0 - localIceFraction, 0.0, 1.0);
    const double pressureRidgeScale = (0.45 + 0.55 * localIceFraction) * (1.0 - 0.65 * localFlexuralBreakup);

    double openWaterSurvival = 1.0, albedoOpenWaterSurvival = 1.0;
    double combinedFloeCoverage = 0.0, combinedFloeDiameterNumerator = 0.0;
    double activePressureRidge = 0.0, combinedEdgeMask = 0.0, combinedSurfaceRoughness = 0.0;
    double albedoWeightSum = 0.0, totalCascadeAlbedoWeight = 0.0;

    for (std::size_t scaleIndex = 0U; scaleIndex < seaIceFloeScaleCascade.size(); ++scaleIndex) {
        const SeaIceFloeScaleDescriptor& descriptor = seaIceFloeScaleCascade[scaleIndex];
        const double reliefScaleWeight = flexuralReliefWeights[scaleIndex];
        const double effectiveAlbedoWeight = descriptor.albedoWeight * (reliefScaleWeight / descriptor.reliefWeight);
        totalCascadeAlbedoWeight += effectiveAlbedoWeight;
        const double scaleIceTarget =
            openWaterFraction > 0.0 ? (1.0 - std::pow(openWaterFraction, reliefScaleWeight)) : 1.0;
        const double normalizedLeadHalfWidth =
            voronoiCellInradiusScale * (1.0 - std::cbrt(std::clamp(scaleIceTarget, 0.0, 1.0)));
        const detail::MagmaCrustVoronoiPlateHit hit =
            detail::evaluateVoronoiPlate3d(worldMeters, descriptor.cellSizeMeters, seaIceSeed ^ descriptor.seedSalt);
        const double leadHalfWidth =
            std::max(descriptor.baseLeadHalfWidthMeters, normalizedLeadHalfWidth * descriptor.cellSizeMeters) *
            hit.widthModulation;
        const double elevationTransition = std::max(0.12 * leadHalfWidth, 0.65 * canonicalElevationFilterWidthMeters);
        const double floeInterior =
            magmaCrustSmoothRamp(hit.edgeDistanceMeters, std::max(0.0, leadHalfWidth - 0.5 * elevationTransition),
                                 leadHalfWidth + 0.5 * elevationTransition);
        const double ridgeDistance =
            std::abs(hit.edgeDistanceMeters - (leadHalfWidth + 0.055 * descriptor.cellSizeMeters)) /
            (0.050 * descriptor.cellSizeMeters);
        const double pressureRidge =
            ridgeDistance < 1.0 ? ((1.0 - ridgeDistance * ridgeDistance) * (1.0 - ridgeDistance * ridgeDistance)) : 0.0;
        const double edgeBand =
            floeInterior * (1.0 - magmaCrustSmoothRamp(hit.edgeDistanceMeters, leadHalfWidth,
                                                       leadHalfWidth + 0.05 * descriptor.cellSizeMeters));

        openWaterSurvival *= (1.0 - floeInterior);
        const double activeScaleWeight = reliefScaleWeight * floeInterior;
        combinedFloeCoverage += activeScaleWeight;
        combinedFloeDiameterNumerator += activeScaleWeight * descriptor.cellSizeMeters;
        activePressureRidge = std::max(activePressureRidge, floeInterior * pressureRidge * pressureRidgeScale);
        combinedSurfaceRoughness += activeScaleWeight * (0.10 * hit.plateThicknessBias + 0.06 * hit.surfaceRoughness);

        if (!elevationOnly) {
            const double albedoFadeOut =
                1.0 - magmaCrustSmoothRamp(effectiveAlbedoFilterWidthMeters, 0.14 * descriptor.cellSizeMeters,
                                           0.42 * descriptor.cellSizeMeters);
            const double scaleAlbedoCoverage = scaleIceTarget + albedoFadeOut * (floeInterior - scaleIceTarget);
            albedoOpenWaterSurvival *= (1.0 - std::clamp(scaleAlbedoCoverage, 0.0, 1.0));
            if (albedoFadeOut > 1.0e-4) {
                const double scaleWeight = albedoFadeOut * effectiveAlbedoWeight;
                combinedEdgeMask = std::max(combinedEdgeMask, scaleWeight * edgeBand);
                albedoWeightSum += scaleWeight;
            }
        }
    }

    const double floePresence = std::clamp(1.0 - openWaterSurvival, 0.0, 1.0);
    const double dominantFloeDiameterMeters =
        combinedFloeCoverage > 1.0e-5 ? (combinedFloeDiameterNumerator / combinedFloeCoverage) : 0.0;
    const double meanRoughness =
        combinedFloeCoverage > 1.0e-5 ? (combinedSurfaceRoughness / combinedFloeCoverage) : 0.0;
    const double freeboardDeltaMeters = archimedesFreeboardMeters * floePresence *
                                        std::clamp(1.0 + meanRoughness + 0.42 * activePressureRidge, 0.70, 1.45);
    const double floeDraftMeters =
        std::min(inFloeIceThicknessMeters * simulation::columnHydrosphere::archimedesSeaIceDraftRatio * floePresence *
                     shorelineIceTaper * iceMarginTaper,
                 effectiveWaterDepthMeters);
    elevationMetersInOut += freeboardDeltaMeters;
    if (decompositionOut != nullptr) {
        decompositionOut->seaIceFreeboardDeltaMeters = freeboardDeltaMeters;
        decompositionOut->seaIceDraftMeters = floeDraftMeters;
        decompositionOut->seaIceBlendWeight = static_cast<float>(floePresence * iceMarginTaper);
        decompositionOut->seaIceConcentrationFraction = static_cast<float>(localIceFraction);
        decompositionOut->seaIceThicknessMeters = static_cast<float>(inFloeIceThicknessMeters);
        decompositionOut->effectiveFloeDiameterMeters =
            static_cast<float>(floePresence * dominantFloeDiameterMeters * shorelineIceTaper * iceMarginTaper);
    }

    if (!elevationOnly) {
        const double resolvedAlbedoFloePresence = std::clamp(1.0 - albedoOpenWaterSurvival, 0.0, 1.0);
        resolveSeaIceFloeSurfaceAlbedoRgb(surfaceTemperatureKelvin, iceMarginTaper, albedoWeightSum,
                                          totalCascadeAlbedoWeight, resolvedAlbedoFloePresence, combinedEdgeMask,
                                          meanRoughness, waterAlbedo, *matteAlbedoRgbInOut, decompositionOut);
    }
}

} // namespace derivean::engine::surfaceExplorer
