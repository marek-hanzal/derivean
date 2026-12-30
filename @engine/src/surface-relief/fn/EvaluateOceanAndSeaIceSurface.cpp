// Cohesive authoritative surface water overlay owner: equipotential ocean shoreline, polygonal Voronoi sea-ice floes,
// M1/M2 estuary backwater curve relaxation, and Priority-Flood mesoscale ponded water/ice surfaces (295 lines).
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/InternalMagmaCrustVoronoi.hpp"
#include "surface-relief/fn/InterpolateOceanWindWaveDecomposition.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"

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
    const detail::PreparedHydrosphereWetBasinOverlay prepared =
        detail::prepareHydrosphereWetBasinOverlay(hydrosphere, vertexCellIndices, barycentricWeights,
                                                  elevationMetersInOut, matteAlbedoRgbInOut, decompositionOut);
    if (!prepared.wetBasin.valid) {
        return;
    }
    const bool hasIceData = prepared.hasIceData;
    const detail::ResolvedHydrosphereWetBasin& wetBasin = prepared.wetBasin;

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
        decompositionOut->nearbyWaterWeight = wetBasin.nearbyWaterWeight;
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

void applyRegionalPondedWaterSurfaceOverlay(double regionalWaterDepthMeters, double surfaceTemperatureKelvin,
                                            double& elevationMetersInOut, glm::vec3* matteAlbedoRgbInOut,
                                            OceanAndSeaIceSurfaceDecomposition* decompositionInOut,
                                            SurfaceOpticalProperties* opticalPropertiesInOut) noexcept {
    if (!std::isfinite(regionalWaterDepthMeters) || !(regionalWaterDepthMeters > 0.0) ||
        !std::isfinite(elevationMetersInOut) || !std::isfinite(surfaceTemperatureKelvin)) {
        return;
    }
    if (decompositionInOut != nullptr && decompositionInOut->hasWater) {
        return;
    }
    if (surfaceTemperatureKelvin >= simulation::columnAtmosphere::waterCriticalPointTemperatureKelvin) {
        return;
    }

    const double solidBedElevationMeters = elevationMetersInOut;
    const glm::vec3 dryBedAlbedoRgb = matteAlbedoRgbInOut != nullptr ? *matteAlbedoRgbInOut : glm::vec3{0.0f};
    double clampedWaterDepthMeters = std::min(regionalWaterDepthMeters, 1.0e4);
    if (decompositionInOut != nullptr && decompositionInOut->hasNearbyWaterSurface &&
        decompositionInOut->nearbyWaterWeight > 0.0 &&
        std::isfinite(decompositionInOut->waterSurfaceReferenceElevationMeters)) {
        const double relaxedElevationMeters = detail::evaluateGraduallyVariedBackwaterSurfaceElevationMeters(
            solidBedElevationMeters, solidBedElevationMeters + clampedWaterDepthMeters,
            decompositionInOut->waterSurfaceReferenceElevationMeters, decompositionInOut->nearbyWaterWeight);
        clampedWaterDepthMeters = std::max(0.0, relaxedElevationMeters - solidBedElevationMeters);
        if (!(clampedWaterDepthMeters > 1.0e-6)) {
            return;
        }
    }
    const double freshwaterFreezeFraction =
        1.0 - magmaCrustSmoothRamp(surfaceTemperatureKelvin,
                                   simulation::columnHydrosphere::seaIceFullCoverTemperatureKelvin,
                                   simulation::columnHydrosphere::seaIceFreezingOnsetTemperatureKelvin);
    const double shorelineIceTaper = magmaCrustSmoothRamp(clampedWaterDepthMeters, 0.05, 0.60);
    const double effectiveIceCover = std::clamp(freshwaterFreezeFraction * shorelineIceTaper, 0.0, 1.0);
    const double liquidExposureFactor = 1.0 - magmaCrustSmoothRamp(effectiveIceCover, 0.65, 0.90);
    const double seabedWetnessFraction =
        std::max(liquidExposureFactor, magmaCrustSmoothRamp(clampedWaterDepthMeters, 0.0, 0.05));
    const double iceThicknessMeters =
        effectiveIceCover > 1.0e-4
            ? std::min(clampedWaterDepthMeters / simulation::columnHydrosphere::archimedesSeaIceDraftRatio,
                       1.2 * effectiveIceCover)
            : 0.0;
    const double iceDraftMeters = std::min(
        iceThicknessMeters * simulation::columnHydrosphere::archimedesSeaIceDraftRatio, clampedWaterDepthMeters);
    const double waterSurfaceElevationMeters = solidBedElevationMeters + clampedWaterDepthMeters;
    elevationMetersInOut = waterSurfaceElevationMeters;

    if (decompositionInOut != nullptr) {
        decompositionInOut->solidBedElevationMeters = solidBedElevationMeters;
        decompositionInOut->dryBedAlbedoRgb = dryBedAlbedoRgb;
        decompositionInOut->effectiveWaterDepthMeters = clampedWaterDepthMeters;
        decompositionInOut->planetaryWaterDepthMeters = clampedWaterDepthMeters;
        decompositionInOut->waterSurfaceReferenceElevationMeters = waterSurfaceElevationMeters;
        decompositionInOut->seabedWetnessFraction = static_cast<float>(seabedWetnessFraction);
        decompositionInOut->hasWater = true;
        decompositionInOut->nearbyWaterWeight = std::max(decompositionInOut->nearbyWaterWeight, 1.0);
        decompositionInOut->hasNearbyWaterSurface = true;
        decompositionInOut->seaIceFreeboardDeltaMeters = 0.0;
        decompositionInOut->seaIceDraftMeters = iceDraftMeters;
        decompositionInOut->seaIceBlendWeight = static_cast<float>(effectiveIceCover);
        decompositionInOut->seaIceConcentrationFraction = static_cast<float>(effectiveIceCover);
        decompositionInOut->seaIceThicknessMeters = static_cast<float>(iceThicknessMeters);
    }

    if (matteAlbedoRgbInOut != nullptr) {
        const glm::vec3 waterAlbedoRgb =
            evaluatePopeFryWaterAlbedoRgb(*matteAlbedoRgbInOut, clampedWaterDepthMeters, seabedWetnessFraction);
        if (effectiveIceCover > 1.0e-4) {
            const glm::vec3 iceTopAlbedoRgb = evaluateSeaIceTopAlbedoRgb(surfaceTemperatureKelvin);
            *matteAlbedoRgbInOut = glm::mix(waterAlbedoRgb, iceTopAlbedoRgb, static_cast<float>(effectiveIceCover));
            if (decompositionInOut != nullptr) {
                decompositionInOut->seaIceSurfaceAlbedoRgb = iceTopAlbedoRgb;
            }
        } else {
            *matteAlbedoRgbInOut = waterAlbedoRgb;
        }
    }

    if (opticalPropertiesInOut != nullptr) {
        opticalPropertiesInOut->snowIceCover = 0.0f;
        if (effectiveIceCover > 1.0e-4) {
            applySeaIceSurfaceOpticalProperties(*opticalPropertiesInOut, static_cast<float>(effectiveIceCover),
                                                surfaceTemperatureKelvin);
        }
    }
}

} // namespace derivean::engine::surfaceExplorer
