#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"

#include "surface-relief/fn/InternalMagmaCrustVoronoi.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

struct SolidifiedBasaltScaleDescriptor {
    double cellSizeMeters;
    double riftHalfWidthMeters;
    double reliefAmplitudeMeters;
    double albedoWeight;
    std::uint64_t seedSalt;
};

// Reuses the exact 3D warped Voronoi plate seed salts from magmaCrustScaleCascade so molten magma-ocean rafts freeze
// in place as cold fractured basalt plates, buckled pressure ridges, and sweeping mare wrinkle ridges (Hon et al.
// 1994; Keszthelyi & Denlinger 1996, with DeRivean multi-scale morphological amplitudes documented in docs/credits.md).
constexpr std::array<SolidifiedBasaltScaleDescriptor, 4U> solidifiedBasaltScaleCascade{{
    {10.5, 0.28, 0.42, 0.55, 0x33F1A2B4C5D6E701ULL},
    {25.0, 0.68, 1.00, 0.70, 0x1A2B3C4D5E6F7081ULL},
    {150.0, 3.60, 2.60, 0.45, 0x9E8D7C6B5A493827ULL},
    {1'150.0, 24.0, 5.80, 0.25, 0x55AA33CC11EE7799ULL},
}};

} // namespace

SolidifiedBasaltCrustSample evaluateSolidifiedBasaltCrust(glm::dvec3 surfaceDirectionUnit, double planetRadiusMeters,
                                                          std::uint64_t worldCrustSeed, double solidifiedWeight,
                                                          glm::vec3 baseMatteAlbedoRgb, double filterWidthMeters,
                                                          bool elevationOnly) noexcept {
    SolidifiedBasaltCrustSample result{0.0, baseMatteAlbedoRgb};
    const double clampedWeight = std::clamp(solidifiedWeight, 0.0, 1.0);
    if (!(clampedWeight > 1.0e-4)) {
        return result;
    }

    // Evaluate elevationDeltaMeters with a strictly resolution-independent canonical 0.25 m filter width so shared
    // even border vertices across every quadtree heightfield LOD seam (8 m..8192 m) and all authoritative datum /
    // collision samplers agree bit-for-bit (zero geometric cracks), while band-limiting optical albedo modulation by
    // effectiveAlbedoFilterWidthMeters to prevent high-frequency texture aliasing on coarse far terrain.
    constexpr double canonicalElevationFilterWidthMeters = 0.25;
    const double effectiveAlbedoFilterWidthMeters = filterWidthMeters <= 0.55 ? 0.25 : filterWidthMeters;
    const glm::dvec3 worldMeters = surfaceDirectionUnit * std::max(planetRadiusMeters, 10'000.0);
    const std::uint64_t seed = worldCrustSeed != 0U ? worldCrustSeed : 0x4D41474D413031ULL;

    double totalElevationDeltaMeters = 0.0;
    double seamDarkeningAccumulation = 0.0;
    double rimExposureAccumulation = 0.0;
    double slabToneAccumulation = 0.0;
    double albedoWeightSum = 0.0;

    for (const SolidifiedBasaltScaleDescriptor& descriptor : solidifiedBasaltScaleCascade) {
        const detail::MagmaCrustVoronoiPlateHit hit =
            detail::evaluateVoronoiPlate3d(worldMeters, descriptor.cellSizeMeters, seed ^ descriptor.seedSalt);
        const double riftHalfWidth = descriptor.riftHalfWidthMeters * hit.widthModulation;
        const double elevationTransitionMeters =
            std::max(0.24 * riftHalfWidth, 0.65 * canonicalElevationFilterWidthMeters);
        const double rawRift =
            1.0 - magmaCrustSmoothRamp(hit.edgeDistanceMeters,
                                       std::max(0.0, riftHalfWidth - 0.25 * elevationTransitionMeters),
                                       riftHalfWidth + elevationTransitionMeters);
        const double resolvedRift = std::clamp(rawRift, 0.0, 1.0);
        const double rimDistance =
            std::abs(hit.edgeDistanceMeters - (riftHalfWidth + 0.085 * descriptor.cellSizeMeters)) /
            (0.075 * descriptor.cellSizeMeters);
        const double buckledRim =
            rimDistance < 1.0 ? ((1.0 - rimDistance * rimDistance) * (1.0 - rimDistance * rimDistance)) : 0.0;
        const double interiorWeight = magmaCrustSmoothRamp(hit.edgeDistanceMeters, riftHalfWidth,
                                                           riftHalfWidth + 0.12 * descriptor.cellSizeMeters);

        // Near-zero-mean slab morphology ([-7.37 m, +7.88 m] worst-case envelope across 4 scales): raised buckled
        // pressure rims + terraced plate interiors - recessed quenched seams.
        const double normalizedRelief =
            (0.34 * interiorWeight + 0.58 * buckledRim +
             interiorWeight * (0.14 * hit.plateThicknessBias + 0.12 * hit.surfaceRoughness)) -
            0.46 * resolvedRift - 0.29;
        totalElevationDeltaMeters += descriptor.reliefAmplitudeMeters * normalizedRelief;

        if (!elevationOnly) {
            const double albedoFadeOut =
                1.0 - magmaCrustSmoothRamp(effectiveAlbedoFilterWidthMeters, 0.14 * descriptor.cellSizeMeters,
                                           0.42 * descriptor.cellSizeMeters);
            if (albedoFadeOut > 1.0e-4) {
                const double scaleAlbedoWeight = albedoFadeOut * descriptor.albedoWeight;
                seamDarkeningAccumulation = std::max(seamDarkeningAccumulation, scaleAlbedoWeight * resolvedRift);
                rimExposureAccumulation = std::max(rimExposureAccumulation, scaleAlbedoWeight * buckledRim);
                slabToneAccumulation +=
                    scaleAlbedoWeight * (0.09 * hit.plateThicknessBias + 0.06 * hit.surfaceRoughness) * interiorWeight;
                albedoWeightSum += scaleAlbedoWeight;
            }
        }
    }

    result.elevationDeltaMeters = clampedWeight * totalElevationDeltaMeters;
    if (!elevationOnly && albedoWeightSum > 1.0e-5) {
        const double slabToneDelta = std::clamp(slabToneAccumulation / albedoWeightSum, -0.14, 0.14);
        const double seamFactor = 1.0 - 0.40 * std::clamp(seamDarkeningAccumulation, 0.0, 1.0);
        const double rimFactor = 1.0 - 0.16 * std::clamp(rimExposureAccumulation, 0.0, 1.0);
        const float modulatedScale =
            static_cast<float>(std::clamp((1.0 + slabToneDelta) * seamFactor * rimFactor, 0.50, 1.18));
        const glm::vec3 frozenBasaltAlbedo =
            glm::clamp(baseMatteAlbedoRgb * modulatedScale, glm::vec3{0.015f}, glm::vec3{0.95f});
        result.matteAlbedoRgb = glm::mix(baseMatteAlbedoRgb, frozenBasaltAlbedo, static_cast<float>(clampedWeight));
    }
    return result;
}

void applySolidifiedBasaltCrustOverlay(
    std::span<const float> cellSolidifiedBasaltCrustWeight, const std::array<std::uint32_t, 3U>& vertexCellIndices,
    const std::array<double, 3U>& barycentricWeights, glm::dvec3 surfaceDirectionUnit, double planetRadiusMeters,
    std::uint64_t planetSeed, double& elevationMetersInOut, glm::vec3* matteAlbedoRgbInOut, double filterWidthMeters,
    std::span<const float> cellLiquidMassFractions, std::span<const float> cellMeltPercolationThresholds) noexcept {
    if (cellSolidifiedBasaltCrustWeight.empty()) {
        return;
    }
    const std::size_t cellCount = cellSolidifiedBasaltCrustWeight.size();
    if (vertexCellIndices[0U] >= cellCount || vertexCellIndices[1U] >= cellCount ||
        vertexCellIndices[2U] >= cellCount) {
        return;
    }
    const double retentionWeight =
        barycentricWeights[0U] * static_cast<double>(cellSolidifiedBasaltCrustWeight[vertexCellIndices[0U]]) +
        barycentricWeights[1U] * static_cast<double>(cellSolidifiedBasaltCrustWeight[vertexCellIndices[1U]]) +
        barycentricWeights[2U] * static_cast<double>(cellSolidifiedBasaltCrustWeight[vertexCellIndices[2U]]);
    if (!(retentionWeight > 1.0e-4)) {
        return;
    }
    double solidPhaseWeight = 1.0;
    if (cellLiquidMassFractions.size() == cellCount) {
        const double interpolatedLiquidFraction = std::clamp(
            barycentricWeights[0U] * static_cast<double>(cellLiquidMassFractions[vertexCellIndices[0U]]) +
                barycentricWeights[1U] * static_cast<double>(cellLiquidMassFractions[vertexCellIndices[1U]]) +
                barycentricWeights[2U] * static_cast<double>(cellLiquidMassFractions[vertexCellIndices[2U]]),
            0.0, 1.0);
        double percolationThreshold = 0.40;
        if (cellMeltPercolationThresholds.size() == cellCount) {
            percolationThreshold = std::clamp(
                barycentricWeights[0U] * static_cast<double>(cellMeltPercolationThresholds[vertexCellIndices[0U]]) +
                    barycentricWeights[1U] * static_cast<double>(cellMeltPercolationThresholds[vertexCellIndices[1U]]) +
                    barycentricWeights[2U] * static_cast<double>(cellMeltPercolationThresholds[vertexCellIndices[2U]]),
                0.05, 0.95);
        }
        const double moltenPercolationOnset = std::max(0.0, percolationThreshold - 0.02);
        const double rampStart = std::max(0.0, moltenPercolationOnset - 0.14);
        solidPhaseWeight = 1.0 - magmaCrustSmoothRamp(interpolatedLiquidFraction, rampStart, moltenPercolationOnset);
    }
    const double solidifiedWeight = retentionWeight * solidPhaseWeight;
    if (!(solidifiedWeight > 1.0e-4)) {
        return;
    }
    const bool elevationOnly = (matteAlbedoRgbInOut == nullptr);
    const glm::vec3 baseAlbedo =
        matteAlbedoRgbInOut != nullptr ? *matteAlbedoRgbInOut : glm::vec3{0.052f, 0.048f, 0.045f};
    const SolidifiedBasaltCrustSample frozenSample = evaluateSolidifiedBasaltCrust(
        surfaceDirectionUnit, planetRadiusMeters, derivePlanetaryBasaltCrustSeed(planetSeed), solidifiedWeight,
        baseAlbedo, filterWidthMeters, elevationOnly);
    elevationMetersInOut += frozenSample.elevationDeltaMeters;
    if (matteAlbedoRgbInOut != nullptr) {
        *matteAlbedoRgbInOut = frozenSample.matteAlbedoRgb;
    }
}

} // namespace derivean::engine::surfaceExplorer
