#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/InternalMagmaCrustVoronoi.hpp"
#include "surface-relief/fn/InterpolateOceanWindWaveDecomposition.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"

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
                                       double filterWidthMeters, OceanAndSeaIceSurfaceDecomposition* decompositionOut,
                                       SurfaceOpticalProperties* opticalPropertiesInOut) noexcept {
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

    const bool hasIceData = hydrosphere.cellSurfaceIceFraction.size() == cellCount &&
                            hydrosphere.cellSeaIceThicknessMeters.size() == cellCount;
    const detail::ResolvedHydrosphereWetBasin wetBasin =
        detail::resolveHydrosphereWetBasin(hydrosphere, vertexCellIndices, barycentricWeights, hasIceData);
    if (!wetBasin.valid) {
        return;
    }

    const bool elevationOnly = (matteAlbedoRgbInOut == nullptr);
    const double localWaterSurfaceElevationMeters = wetBasin.localWaterSurfaceElevationMeters;
    const double rawWaterDepthMeters = localWaterSurfaceElevationMeters - elevationMetersInOut;
    if (elevationOnly && decompositionOut == nullptr && !(rawWaterDepthMeters > 0.0)) {
        return;
    }
    const double wetWeightSum = wetBasin.wetWeightSum;
    const double wetDomainWeight = wetBasin.wetDomainWeight;
    const std::array<double, 3U>& activeBasinWeights = wetBasin.activeBasinWeights;
    if (decompositionOut != nullptr) {
        decompositionOut->waterSurfaceReferenceElevationMeters = localWaterSurfaceElevationMeters;
        decompositionOut->hasNearbyWaterSurface = true;
    }
    const double wetCornerIceFraction = wetBasin.wetCornerIceFraction;
    const double localIceFraction = wetCornerIceFraction * wetDomainWeight;
    const double liquidShoreFactor = 1.0 - magmaCrustSmoothRamp(localIceFraction, 0.65, 0.90);
    if (!(rawWaterDepthMeters > 0.0)) {
        if (!elevationOnly && liquidShoreFactor > 1.0e-4) {
            const double localWaveHeightMeters = interpolateWetCornerSignificantWaveHeightMeters(
                hydrosphere, vertexCellIndices, activeBasinWeights, wetWeightSum);
            applyCoastalSwashWetRockAlbedo(*matteAlbedoRgbInOut, -rawWaterDepthMeters, localWaveHeightMeters,
                                           wetDomainWeight * liquidShoreFactor, opticalPropertiesInOut);
        }
        return;
    }
    const double effectiveWaterDepthMeters = rawWaterDepthMeters * wetDomainWeight;
    const double seabedWetnessFraction =
        wetDomainWeight * std::max(liquidShoreFactor, magmaCrustSmoothRamp(effectiveWaterDepthMeters, 0.0, 0.05));
    elevationMetersInOut += effectiveWaterDepthMeters;
    if (decompositionOut != nullptr) {
        decompositionOut->effectiveWaterDepthMeters = effectiveWaterDepthMeters;
        decompositionOut->planetaryWaterDepthMeters = effectiveWaterDepthMeters;
        decompositionOut->waterSurfaceReferenceElevationMeters =
            decompositionOut->solidBedElevationMeters + effectiveWaterDepthMeters;
        decompositionOut->seabedWetnessFraction = static_cast<float>(seabedWetnessFraction);
        decompositionOut->hasWater = true;
        populateOceanWindWaveDecomposition(hydrosphere, vertexCellIndices, activeBasinWeights, wetWeightSum,
                                           wetDomainWeight, *decompositionOut);
    }
    glm::vec3 waterAlbedo{};
    if (!elevationOnly) {
        waterAlbedo =
            evaluatePopeFryWaterAlbedoRgb(*matteAlbedoRgbInOut, effectiveWaterDepthMeters, seabedWetnessFraction);
        const double localWaveHeightMeters = interpolateWetCornerSignificantWaveHeightMeters(
            hydrosphere, vertexCellIndices, activeBasinWeights, wetWeightSum);
        const double breakingWaveEnergy = magmaCrustSmoothRamp(localWaveHeightMeters, 0.45, 1.35);
        if (breakingWaveEnergy > 1.0e-4 && liquidShoreFactor > 1.0e-4) {
            // McCowan (1894) depth-limited coastal surf breaking zone (H_b / d_b = 0.78) with C^0 shoreline continuity
            // at depth == 0.0 m and Koepke (1984) aerated sea-foam reflectance for distant Pass 1 rocky coasts.
            const double surfPlumeDepthMeters = std::clamp(localWaveHeightMeters * 1.60, 0.55, 4.50);
            const double shoreSurfCoverage =
                0.78 * breakingWaveEnergy * wetDomainWeight * liquidShoreFactor *
                magmaCrustSmoothRamp(effectiveWaterDepthMeters, 0.0, 0.18) *
                (1.0 - magmaCrustSmoothRamp(effectiveWaterDepthMeters, 0.25, surfPlumeDepthMeters));
            if (shoreSurfCoverage > 1.0e-4) {
                waterAlbedo = evaluateKoepkeWhitecapFoamAlbedoRgb(waterAlbedo, shoreSurfCoverage);
            }
        }
        *matteAlbedoRgbInOut = waterAlbedo;
    }
    if (!hasIceData || !(localIceFraction > 1.0e-4)) {
        return;
    }

    // Recover physical in-floe thickness, clamp grounded coastal ice by Archimedes draft, and taper margins smoothly.
    const double maximumFloatingThicknessMeters =
        effectiveWaterDepthMeters / simulation::columnHydrosphere::archimedesSeaIceDraftRatio;
    const double inFloeIceThicknessMeters = std::min(
        wetBasin.cellAverageIceThicknessMeters / std::max(wetCornerIceFraction, 0.05), maximumFloatingThicknessMeters);
    const double shorelineIceTaper = magmaCrustSmoothRamp(effectiveWaterDepthMeters, 0.05, 0.60);
    const double iceMarginTaper = magmaCrustSmoothRamp(localIceFraction, 1.0e-4, 0.08);
    const double combinedIceTaper = shorelineIceTaper * iceMarginTaper;
    const double archimedesFreeboardMeters =
        std::min(inFloeIceThicknessMeters * simulation::columnHydrosphere::archimedesSeaIceFreeboardRatio, 2.5) *
        combinedIceTaper;
    constexpr double canonicalElevationFilterWidthMeters = 0.25;
    const double effectiveAlbedoFilterWidthMeters = filterWidthMeters <= 0.55 ? 0.25 : filterWidthMeters;
    const glm::dvec3 worldMeters = surfaceDirectionUnit * std::max(planetRadiusMeters, 10'000.0);
    const std::uint64_t seaIceSeed = derivePlanetarySeaIceFloeSeed(planetSeed);
    const double localFlexuralBreakup =
        interpolateSeaIceFlexuralBreakupFraction(hydrosphere, vertexCellIndices, activeBasinWeights, wetWeightSum);
    const std::array<double, 3U> flexuralReliefWeights = computeSeaIceFlexuralScaleWeights(localFlexuralBreakup);
    // Area-conserving 3D Voronoi floe union (w_lead / L = 0.60 * (1 - cbrt(p_i))) preserves true Archimedes freeboard.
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
            albedoOpenWaterSurvival *=
                (1.0 - std::clamp(scaleIceTarget + albedoFadeOut * (floeInterior - scaleIceTarget), 0.0, 1.0));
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
                     combinedIceTaper,
                 effectiveWaterDepthMeters);
    elevationMetersInOut += freeboardDeltaMeters;
    if (decompositionOut != nullptr) {
        decompositionOut->seaIceFreeboardDeltaMeters = freeboardDeltaMeters;
        decompositionOut->seaIceDraftMeters = floeDraftMeters;
        decompositionOut->seaIceBlendWeight = static_cast<float>(floePresence * combinedIceTaper);
        decompositionOut->seaIceConcentrationFraction = static_cast<float>(localIceFraction);
        decompositionOut->seaIceThicknessMeters = static_cast<float>(inFloeIceThicknessMeters);
        decompositionOut->effectiveFloeDiameterMeters =
            static_cast<float>(floePresence * dominantFloeDiameterMeters * combinedIceTaper);
    }
    if (!elevationOnly) {
        resolveSeaIceFloeSurfaceAlbedoRgb(surfaceTemperatureKelvin, combinedIceTaper, albedoWeightSum,
                                          totalCascadeAlbedoWeight, std::clamp(1.0 - albedoOpenWaterSurvival, 0.0, 1.0),
                                          combinedEdgeMask, meanRoughness, waterAlbedo, *matteAlbedoRgbInOut,
                                          decompositionOut, opticalPropertiesInOut);
    }
}

} // namespace derivean::engine::surfaceExplorer
