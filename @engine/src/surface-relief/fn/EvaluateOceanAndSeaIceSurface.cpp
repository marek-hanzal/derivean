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

constexpr glm::vec3 fracturedIceEdgeAlbedoRgb{0.20f, 0.48f, 0.60f};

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

    const double localWaterSurfaceElevationMeters = weightedWaterSurfaceElevation / wetWeightSum;
    const double rawWaterDepthMeters = localWaterSurfaceElevationMeters - elevationMetersInOut;
    if (!(rawWaterDepthMeters > 0.0)) {
        return;
    }

    // Continuous barycentric domain weight across every shared Delaunay edge (zero per-triangle boolean jumps):
    // 1. Tapers smoothly to 0 as wetWeightSum -> 0 so coastal craters/basalt cracks crossing a dry boundary edge
    //    never form vertical water walls.
    // 2. Excludes Voronoi-adjacent dry sub-water pits (e.g., molten subBoilingMask exclusion) using strictly their
    //    own barycentric weight so zero-weight opposite vertices have zero effect on shared edges.
    double dryBelowWaterWeight = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = vertexCellIndices[corner];
        if (!(hydrosphere.cellWaterDepthMeters[cellIndex] > 0.0f)) {
            const double submergenceMeters =
                localWaterSurfaceElevationMeters - hydrosphere.cellWaterSurfaceElevationMeters[cellIndex];
            if (submergenceMeters > 0.0) {
                dryBelowWaterWeight +=
                    std::max(0.0, barycentricWeights[corner]) * magmaCrustSmoothRamp(submergenceMeters, 0.0, 1.0);
            }
        }
    }
    const double wetBoundaryWeight = magmaCrustSmoothRamp(wetWeightSum, 0.0, 0.02);
    const double dryPitExclusionWeight = 1.0 - magmaCrustSmoothRamp(dryBelowWaterWeight, 0.20, 0.50);
    const double wetDomainWeight = wetBoundaryWeight * dryPitExclusionWeight;
    const double effectiveWaterDepthMeters = rawWaterDepthMeters * wetDomainWeight;
    if (!(effectiveWaterDepthMeters > 0.0)) {
        return;
    }

    elevationMetersInOut += effectiveWaterDepthMeters;
    const double localIceFraction =
        hasIceData ? (std::clamp(weightedIceFraction / wetWeightSum, 0.0, 1.0) * wetDomainWeight) : 0.0;
    if (decompositionOut != nullptr) {
        decompositionOut->effectiveWaterDepthMeters = effectiveWaterDepthMeters;
        decompositionOut->hasWater = true;
        populateOceanWindWaveDecomposition(hydrosphere, vertexCellIndices, barycentricWeights, wetWeightSum,
                                           wetDomainWeight, *decompositionOut);
    }
    const bool elevationOnly = (matteAlbedoRgbInOut == nullptr);
    glm::vec3 waterAlbedo{};
    if (!elevationOnly) {
        waterAlbedo = evaluatePopeFryWaterAlbedoRgb(*matteAlbedoRgbInOut, effectiveWaterDepthMeters);
        *matteAlbedoRgbInOut = waterAlbedo;
    }
    if (!hasIceData || !(localIceFraction > 1.0e-4)) {
        return;
    }

    // Clamp grounded coastal ice thickness by available water depth and taper freeboard smoothly at shore.
    const double maximumFloatingThicknessMeters =
        effectiveWaterDepthMeters / (simulation::columnHydrosphere::seaIceDensityKilogramsPerCubicMeter /
                                     simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter);
    const double localIceThicknessMeters =
        std::min(std::max(0.0, weightedIceThickness / wetWeightSum), maximumFloatingThicknessMeters);
    const double shorelineIceTaper = magmaCrustSmoothRamp(effectiveWaterDepthMeters, 0.05, 0.60);
    const double iceMarginTaper = magmaCrustSmoothRamp(localIceFraction, 1.0e-4, 0.08);
    const double archimedesFreeboardMeters =
        std::min(localIceThicknessMeters * simulation::columnHydrosphere::archimedesSeaIceFreeboardRatio, 2.5) *
        shorelineIceTaper * iceMarginTaper;

    // Canonical 0.25 m elevation filter width ensures exact agreement across LOD seams and collision samplers.
    constexpr double canonicalElevationFilterWidthMeters = 0.25;
    const double effectiveAlbedoFilterWidthMeters = filterWidthMeters <= 0.55 ? 0.25 : filterWidthMeters;
    const glm::dvec3 worldMeters = surfaceDirectionUnit * std::max(planetRadiusMeters, 10'000.0);
    const std::uint64_t seaIceSeed = derivePlanetarySeaIceFloeSeed(planetSeed);
    const double localFlexuralBreakup =
        interpolateSeaIceFlexuralBreakupFraction(hydrosphere, vertexCellIndices, barycentricWeights, wetWeightSum);
    const std::array<double, 3U> flexuralReliefWeights = computeSeaIceFlexuralScaleWeights(localFlexuralBreakup);
    const double openLeadExpansion = std::clamp((1.0 - localIceFraction) + 0.08 * localFlexuralBreakup, 0.0, 1.0);

    double combinedFloeCoverage = 0.0, combinedFloeDiameterNumerator = 0.0, combinedPressureRidge = 0.0;
    double combinedAlbedoFloeCoverage = 0.0, combinedEdgeMask = 0.0, combinedSurfaceRoughness = 0.0;
    double reliefWeightSum = 0.0, albedoWeightSum = 0.0, totalCascadeAlbedoWeight = 0.0;

    for (std::size_t scaleIndex = 0U; scaleIndex < seaIceFloeScaleCascade.size(); ++scaleIndex) {
        const SeaIceFloeScaleDescriptor& descriptor = seaIceFloeScaleCascade[scaleIndex];
        const double reliefScaleWeight = flexuralReliefWeights[scaleIndex];
        const double effectiveAlbedoWeight = descriptor.albedoWeight * (reliefScaleWeight / descriptor.reliefWeight);
        totalCascadeAlbedoWeight += effectiveAlbedoWeight;
        const detail::MagmaCrustVoronoiPlateHit hit =
            detail::evaluateVoronoiPlate3d(worldMeters, descriptor.cellSizeMeters, seaIceSeed ^ descriptor.seedSalt);
        const double leadHalfWidth =
            (descriptor.baseLeadHalfWidthMeters + 0.52 * openLeadExpansion * descriptor.cellSizeMeters) *
            hit.widthModulation;
        const double elevationTransition = std::max(0.20 * leadHalfWidth, 0.65 * canonicalElevationFilterWidthMeters);
        const double floeInterior =
            magmaCrustSmoothRamp(hit.edgeDistanceMeters, std::max(0.0, leadHalfWidth - 0.20 * elevationTransition),
                                 leadHalfWidth + elevationTransition);
        const double ridgeDistance =
            std::abs(hit.edgeDistanceMeters - (leadHalfWidth + 0.065 * descriptor.cellSizeMeters)) /
            (0.055 * descriptor.cellSizeMeters);
        const double pressureRidge =
            ridgeDistance < 1.0 ? ((1.0 - ridgeDistance * ridgeDistance) * (1.0 - ridgeDistance * ridgeDistance)) : 0.0;
        const double edgeBand =
            floeInterior * (1.0 - magmaCrustSmoothRamp(hit.edgeDistanceMeters, leadHalfWidth,
                                                       leadHalfWidth + 0.05 * descriptor.cellSizeMeters));

        combinedFloeCoverage += reliefScaleWeight * floeInterior;
        combinedFloeDiameterNumerator += reliefScaleWeight * floeInterior * descriptor.cellSizeMeters;
        combinedPressureRidge +=
            reliefScaleWeight * pressureRidge * localIceFraction * (1.0 - 0.65 * localFlexuralBreakup);
        combinedSurfaceRoughness += reliefScaleWeight * (0.12 * hit.plateThicknessBias + 0.08 * hit.surfaceRoughness);
        reliefWeightSum += reliefScaleWeight;

        if (!elevationOnly) {
            const double albedoFadeOut =
                1.0 - magmaCrustSmoothRamp(effectiveAlbedoFilterWidthMeters, 0.14 * descriptor.cellSizeMeters,
                                           0.42 * descriptor.cellSizeMeters);
            if (albedoFadeOut > 1.0e-4) {
                const double scaleWeight = albedoFadeOut * effectiveAlbedoWeight;
                combinedAlbedoFloeCoverage += scaleWeight * floeInterior;
                combinedEdgeMask = std::max(combinedEdgeMask, scaleWeight * edgeBand);
                albedoWeightSum += scaleWeight;
            }
        }
    }

    const double floePresence =
        reliefWeightSum > 0.0 ? std::clamp(combinedFloeCoverage / reliefWeightSum, 0.0, 1.0) : localIceFraction;
    const double dominantFloeDiameterMeters =
        combinedFloeCoverage > 1.0e-5 ? (combinedFloeDiameterNumerator / combinedFloeCoverage) : 0.0;
    const double meanPressureRidge = reliefWeightSum > 0.0 ? (combinedPressureRidge / reliefWeightSum) : 0.0;
    const double meanRoughness = reliefWeightSum > 0.0 ? (combinedSurfaceRoughness / reliefWeightSum) : 0.0;
    const double freeboardDeltaMeters = archimedesFreeboardMeters * floePresence *
                                        std::clamp(0.84 + meanRoughness + 0.42 * meanPressureRidge, 0.25, 1.45);
    elevationMetersInOut += freeboardDeltaMeters;
    if (decompositionOut != nullptr) {
        const double inFloeIceThicknessMeters =
            std::min(localIceThicknessMeters / std::max(localIceFraction, 0.05), maximumFloatingThicknessMeters);
        decompositionOut->seaIceFreeboardDeltaMeters = freeboardDeltaMeters;
        decompositionOut->seaIceConcentrationFraction = static_cast<float>(localIceFraction);
        decompositionOut->seaIceThicknessMeters = static_cast<float>(inFloeIceThicknessMeters);
        decompositionOut->effectiveFloeDiameterMeters =
            static_cast<float>(floePresence * dominantFloeDiameterMeters * shorelineIceTaper * iceMarginTaper);
    }

    if (!elevationOnly) {
        const glm::vec3 seaIceTopAlbedo = evaluateSeaIceTopAlbedoRgb(surfaceTemperatureKelvin);
        // Smoothly band-limit Voronoi floe albedo toward localIceFraction across far LODs (zero pop or aliasing).
        const double albedoVisibility =
            totalCascadeAlbedoWeight > 0.0 ? std::clamp(albedoWeightSum / totalCascadeAlbedoWeight, 0.0, 1.0) : 0.0;
        const double bandLimitedFloePresence = albedoWeightSum > 1.0e-5
                                                   ? std::clamp(combinedAlbedoFloeCoverage / albedoWeightSum, 0.0, 1.0)
                                                   : localIceFraction;
        const double resolvedFloeBlend =
            std::clamp(localIceFraction + albedoVisibility * (bandLimitedFloePresence - localIceFraction), 0.0, 1.0) *
            iceMarginTaper;
        const float edgeHighlightWeight =
            static_cast<float>(std::clamp(combinedEdgeMask * 0.75 * iceMarginTaper, 0.0, 0.65));
        const float roughnessTone =
            static_cast<float>(std::clamp(1.0 + 0.08 * albedoVisibility * meanRoughness, 0.90, 1.08));
        const glm::vec3 floeSurfaceAlbedo =
            glm::mix(glm::clamp(seaIceTopAlbedo * roughnessTone, glm::vec3{0.05f}, glm::vec3{0.92f}),
                     fracturedIceEdgeAlbedoRgb, edgeHighlightWeight);
        if (decompositionOut != nullptr) {
            decompositionOut->seaIceBlendWeight = static_cast<float>(resolvedFloeBlend);
            decompositionOut->seaIceSurfaceAlbedoRgb = floeSurfaceAlbedo;
        }
        *matteAlbedoRgbInOut = glm::mix(waterAlbedo, floeSurfaceAlbedo, static_cast<float>(resolvedFloeBlend));
    }
}

} // namespace derivean::engine::surfaceExplorer
