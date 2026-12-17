// Cohesive local surface-flow snapshot schema and ambient molten-skin evaluator (~255 lines): defines the
// lock-free published patch grid, world-to-grid sampling, and C0 monotone ambient quiescent skin temperature mapping.
#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::surfaceExplorer {

// Immutable snapshot of the active local 3D surface-flow patch anchored in world-space sphere coordinates.
// Sampled identically by voxel chunk geometry, Jolt player collision, and surface support queries.
struct LocalSurfaceFlowSnapshot {
    glm::dvec3 centerDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 eastAxisUnit{1.0, 0.0, 0.0};
    glm::dvec3 southAxisUnit{0.0, 0.0, 1.0};
    double planetRadiusMeters = 6.371e6;
    double minimumNormalDot = 0.999999;
    std::uint32_t gridSideCells = 0U;
    double cellSpacingMeters = 2.0;
    double halfExtentMeters = 0.0;
    double edgeBlendMarginMeters = 24.0;
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
    double peakWaveHeightMeters = 0.0;
    double peakSolidifiedThicknessMeters = 0.0;
    double totalSolidifiedVolumeCubicMeters = 0.0;
    double ambientSkinReferenceBulkKelvin = 0.0;
    double ambientSkinReferenceInitialKelvin = 0.0;
    double ambientSkinTemperatureKelvin = 0.0;
    double ambientSkinSolidusKelvin = 0.0;
    double ambientSkinLiquidusKelvin = 0.0;
    double ambientSkinPercolationThreshold = 0.40;
    double sessionElapsedSeconds = 0.0;
    std::uint64_t worldCrustSeed = 0U;
    std::uint64_t patchRevision = 0U;
    bool hasActiveMobileFlow = false;
    bool ambientOnly = false;
    bool useUniformAmbientShaderCooling = false;

    // Flat row-major (gridSideCells * gridSideCells) authoritative fluid/crust fields.
    std::vector<double> surfaceElevationMeters;
    std::vector<float> temperatureKelvin;
    std::vector<float> bulkTemperatureKelvin;
    std::vector<float> liquidMassFraction;
    std::vector<float> mobileDepthMeters;
    std::vector<float> accretedBedThicknessMeters;
    std::vector<glm::vec3> matteAlbedoRgb;
};

struct ShorelineBlendCornerSample {
    float temperatureKelvin = 0.0f;
    float bulkTemperatureKelvin = 0.0f;
    float liquidMassFraction = 0.0f;
    float mobileDepthMeters = 0.0f;
    glm::vec3 matteAlbedoRgb{0.0f, 0.0f, 0.0f};
    double bilinearWeight = 0.0;
};

struct BlendedShorelineOverlayAttributes {
    float temperatureKelvin = 0.0f;
    float bulkTemperatureKelvin = 0.0f;
    float liquidMassFraction = 0.0f;
    float mobileDepthMeters = 0.0f;
    glm::vec3 matteAlbedoRgb{0.0f, 0.0f, 0.0f};
};

// Single-owner crisp 0.25 m sub-voxel wet/dry shoreline blender shared by SampleLocalSurfaceFlow and
// SampleDynamicFlowCell so Jolt collision, HUD temperature, and voxel geometry agree identically at shores.
[[nodiscard]] inline BlendedShorelineOverlayAttributes blendFourCornerShorelineOverlayAttributes(
    const std::array<ShorelineBlendCornerSample, 4U>& corners) noexcept {
    constexpr float wettingThresholdMeters = 1.0e-3f;
    double interpolatedDepthMeters = 0.0;
    bool allWet = true;
    bool allDry = true;
    for (const auto& corner : corners) {
        interpolatedDepthMeters += corner.bilinearWeight * static_cast<double>(corner.mobileDepthMeters);
        const bool isWet = corner.mobileDepthMeters > wettingThresholdMeters;
        allWet = allWet && isWet;
        allDry = allDry && !isWet;
    }

    if (allWet || allDry) {
        double temperatureSum = 0.0;
        double bulkTemperatureSum = 0.0;
        double liquidFractionSum = 0.0;
        glm::vec3 albedoSum{0.0f, 0.0f, 0.0f};
        for (const auto& corner : corners) {
            temperatureSum += corner.bilinearWeight * static_cast<double>(corner.temperatureKelvin);
            bulkTemperatureSum += corner.bilinearWeight * static_cast<double>(corner.bulkTemperatureKelvin);
            liquidFractionSum += corner.bilinearWeight * static_cast<double>(corner.liquidMassFraction);
            albedoSum += static_cast<float>(corner.bilinearWeight) * corner.matteAlbedoRgb;
        }
        return BlendedShorelineOverlayAttributes{
            .temperatureKelvin = static_cast<float>(temperatureSum),
            .bulkTemperatureKelvin = static_cast<float>(bulkTemperatureSum),
            .liquidMassFraction = static_cast<float>(liquidFractionSum),
            .mobileDepthMeters = static_cast<float>(interpolatedDepthMeters),
            .matteAlbedoRgb = albedoSum,
        };
    }

    double wetWeightSum = 0.0;
    double wetTemperatureSum = 0.0;
    double wetBulkTemperatureSum = 0.0;
    double wetLiquidFractionSum = 0.0;
    glm::vec3 wetAlbedoSum{0.0f, 0.0f, 0.0f};
    double dryWeightSum = 0.0;
    double dryTemperatureSum = 0.0;
    double dryBulkTemperatureSum = 0.0;
    double dryLiquidFractionSum = 0.0;
    glm::vec3 dryAlbedoSum{0.0f, 0.0f, 0.0f};
    for (const auto& corner : corners) {
        if (corner.mobileDepthMeters > wettingThresholdMeters) {
            wetWeightSum += corner.bilinearWeight;
            wetTemperatureSum += corner.bilinearWeight * static_cast<double>(corner.temperatureKelvin);
            wetBulkTemperatureSum += corner.bilinearWeight * static_cast<double>(corner.bulkTemperatureKelvin);
            wetLiquidFractionSum += corner.bilinearWeight * static_cast<double>(corner.liquidMassFraction);
            wetAlbedoSum += static_cast<float>(corner.bilinearWeight) * corner.matteAlbedoRgb;
        } else {
            dryWeightSum += corner.bilinearWeight;
            dryTemperatureSum += corner.bilinearWeight * static_cast<double>(corner.temperatureKelvin);
            dryBulkTemperatureSum += corner.bilinearWeight * static_cast<double>(corner.bulkTemperatureKelvin);
            dryLiquidFractionSum += corner.bilinearWeight * static_cast<double>(corner.liquidMassFraction);
            dryAlbedoSum += static_cast<float>(corner.bilinearWeight) * corner.matteAlbedoRgb;
        }
    }

    const auto smoothstepUnit = [](float value, float edgeStart, float edgeEnd) noexcept -> float {
        const float fraction = std::clamp((value - edgeStart) / (edgeEnd - edgeStart), 0.0f, 1.0f);
        return fraction * fraction * (3.0f - 2.0f * fraction);
    };
    const float wetFractionFloat = static_cast<float>(wetWeightSum);
    const float occupancyBlend = smoothstepUnit(wetFractionFloat, 0.42f, 0.62f);
    const float depthGate = smoothstepUnit(static_cast<float>(interpolatedDepthMeters), 0.005f, 0.06f);
    const float wetEdgeContinuity = smoothstepUnit(wetFractionFloat, 0.85f, 1.0f);
    const float shorelineBlend = occupancyBlend * std::max(depthGate, wetEdgeContinuity);

    const float dryTemperature = dryWeightSum > 1.0e-9
                                     ? static_cast<float>(dryTemperatureSum / dryWeightSum)
                                     : static_cast<float>(wetTemperatureSum / std::max(wetWeightSum, 1.0e-9));
    const float wetTemperature =
        wetWeightSum > 1.0e-9 ? static_cast<float>(wetTemperatureSum / wetWeightSum) : dryTemperature;
    const float dryBulkTemperature = dryWeightSum > 1.0e-9
                                         ? static_cast<float>(dryBulkTemperatureSum / dryWeightSum)
                                         : static_cast<float>(wetBulkTemperatureSum / std::max(wetWeightSum, 1.0e-9));
    const float wetBulkTemperature =
        wetWeightSum > 1.0e-9 ? static_cast<float>(wetBulkTemperatureSum / wetWeightSum) : dryBulkTemperature;
    const float dryLiquidFraction = dryWeightSum > 1.0e-9
                                        ? static_cast<float>(dryLiquidFractionSum / dryWeightSum)
                                        : static_cast<float>(wetLiquidFractionSum / std::max(wetWeightSum, 1.0e-9));
    const float wetLiquidFraction =
        wetWeightSum > 1.0e-9 ? static_cast<float>(wetLiquidFractionSum / wetWeightSum) : dryLiquidFraction;
    const glm::vec3 dryAlbedo = dryWeightSum > 1.0e-9
                                    ? (dryAlbedoSum / static_cast<float>(dryWeightSum))
                                    : (wetAlbedoSum / static_cast<float>(std::max(wetWeightSum, 1.0e-9)));
    const glm::vec3 wetAlbedo = wetWeightSum > 1.0e-9 ? (wetAlbedoSum / static_cast<float>(wetWeightSum)) : dryAlbedo;
    return BlendedShorelineOverlayAttributes{
        .temperatureKelvin = dryTemperature + shorelineBlend * (wetTemperature - dryTemperature),
        .bulkTemperatureKelvin = dryBulkTemperature + shorelineBlend * (wetBulkTemperature - dryBulkTemperature),
        .liquidMassFraction = dryLiquidFraction + shorelineBlend * (wetLiquidFraction - dryLiquidFraction),
        .mobileDepthMeters = shorelineBlend * static_cast<float>(interpolatedDepthMeters),
        .matteAlbedoRgb = dryAlbedo + shorelineBlend * (wetAlbedo - dryAlbedo),
    };
}

[[nodiscard]] inline bool hasValidAmbientMoltenSkinParameters(const LocalSurfaceFlowSnapshot& snapshot) noexcept {
    return snapshot.ambientSkinReferenceBulkKelvin > 0.0 && snapshot.ambientSkinTemperatureKelvin > 0.0 &&
           snapshot.ambientSkinLiquidusKelvin > snapshot.ambientSkinSolidusKelvin;
}

[[nodiscard]] inline bool hasValidLocalSurfaceFlowSnapshot(const LocalSurfaceFlowSnapshot& snapshot) noexcept {
    const std::size_t expectedCells =
        static_cast<std::size_t>(snapshot.gridSideCells) * static_cast<std::size_t>(snapshot.gridSideCells);
    return snapshot.hasActiveMobileFlow && snapshot.gridSideCells >= 2U && snapshot.cellSpacingMeters > 0.0 &&
           snapshot.halfExtentMeters > 0.0 && snapshot.surfaceElevationMeters.size() == expectedCells &&
           snapshot.temperatureKelvin.size() == expectedCells && snapshot.matteAlbedoRgb.size() == expectedCells;
}

// Resolves the reference initial radiating temperature [K] used to scale distant hotter molten surfaces.
// Uses the active ocean's initial deep-time lid skin temperature when available, falling back to bulk temperature.
[[nodiscard]] inline double resolveAmbientMoltenSkinReferenceTemperatureKelvin(
    const LocalSurfaceFlowSnapshot& snapshot) noexcept {
    if (snapshot.ambientSkinReferenceInitialKelvin > 0.0) {
        return std::min(snapshot.ambientSkinReferenceInitialKelvin, snapshot.ambientSkinReferenceBulkKelvin);
    }
    return snapshot.ambientSkinReferenceBulkKelvin;
}

// Computes the smooth skin-temperature cooling gate [gateStartKelvin, gateEndKelvin] for distant static chunks
// outside the active localFlow disc. Static chunks store deep-time Stefan-lid radiating skin temperatures
// (SummarizeSurfaceLid.cpp), where solid rock and locked non-percolating mush (<40% melt) sit well below solidus
// while percolating molten oceans (40-100% melt, including 44%-melt oceans at ~1516-1523 K) sit above solidus.
inline void computeAmbientMoltenSkinGateKelvin(const LocalSurfaceFlowSnapshot& snapshot, double& meltGateStartKelvinOut,
                                               double& meltGateEndKelvinOut) noexcept {
    const double solidusKelvin = snapshot.ambientSkinSolidusKelvin;
    const double meltBandWidthKelvin = snapshot.ambientSkinLiquidusKelvin - solidusKelvin;
    double gateStartKelvin = solidusKelvin;
    double gateEndKelvin = solidusKelvin + std::max(1.0, 0.05 * meltBandWidthKelvin);
    const double referenceInitialSkinKelvin = snapshot.ambientSkinReferenceInitialKelvin;
    if (referenceInitialSkinKelvin > 0.0 && referenceInitialSkinKelvin < gateEndKelvin) {
        // Marginal ~40-42%-melt mobile ocean whose deep-time lid skin started right near or slightly below solidus:
        // ensure the active ocean's static skin reaches weight 1.0 while keeping cold solid crust untouched.
        gateEndKelvin = std::max(1.0, referenceInitialSkinKelvin - 10.0);
        gateStartKelvin =
            std::max(1.0, std::min(solidusKelvin, gateEndKelvin - std::max(40.0, 0.06 * meltBandWidthKelvin)));
    }
    meltGateStartKelvinOut = gateStartKelvin;
    meltGateEndKelvinOut = std::max(gateEndKelvin, gateStartKelvin + 1.0);
}

// Evaluates the CPU-authoritative quiescent radiative skin temperature for distant molten surfaces outside
// the active local patch while leaving cold solid rock and t = 0 states strictly untouched.
// Mirrors resolveSurfaceEmissionRadiance in PlanetSurface.vert.slang verbatim.
[[nodiscard]] inline float evaluateAmbientQuiescentSkinTemperatureKelvin(
    const LocalSurfaceFlowSnapshot& snapshot, float staticSurfaceTemperatureKelvin) noexcept {
    if (!hasValidAmbientMoltenSkinParameters(snapshot)) {
        return staticSurfaceTemperatureKelvin;
    }
    double meltGateStartKelvin = 0.0;
    double meltGateEndKelvin = 0.0;
    computeAmbientMoltenSkinGateKelvin(snapshot, meltGateStartKelvin, meltGateEndKelvin);
    const double surfaceTemperature = static_cast<double>(staticSurfaceTemperatureKelvin);
    if (!(surfaceTemperature > meltGateStartKelvin)) {
        return staticSurfaceTemperatureKelvin;
    }
    const double normalized = std::clamp(
        (surfaceTemperature - meltGateStartKelvin) / std::max(1.0, meltGateEndKelvin - meltGateStartKelvin), 0.0, 1.0);
    const double meltWeight = normalized * normalized * (3.0 - 2.0 * normalized);
    const double referenceTemperatureKelvin = resolveAmbientMoltenSkinReferenceTemperatureKelvin(snapshot);
    double targetSkinKelvin = surfaceTemperature;
    if (snapshot.ambientSkinTemperatureKelvin <= referenceTemperatureKelvin) {
        const double skinScale =
            std::clamp(snapshot.ambientSkinTemperatureKelvin / referenceTemperatureKelvin, 0.05, 1.0);
        targetSkinKelvin = (surfaceTemperature > referenceTemperatureKelvin)
                               ? (surfaceTemperature * skinScale)
                               : std::min(surfaceTemperature, snapshot.ambientSkinTemperatureKelvin);
    } else {
        const double warmingScale =
            std::clamp(snapshot.ambientSkinTemperatureKelvin / referenceTemperatureKelvin, 1.0, 4.0);
        const double warmedReferenceKelvin = referenceTemperatureKelvin * warmingScale;
        if (surfaceTemperature <= referenceTemperatureKelvin) {
            targetSkinKelvin = surfaceTemperature * warmingScale;
        } else {
            const double bulkCoolingScale =
                std::clamp(snapshot.ambientSkinTemperatureKelvin / snapshot.ambientSkinReferenceBulkKelvin, 0.05, 1.0);
            targetSkinKelvin = std::max(warmedReferenceKelvin, surfaceTemperature * bulkCoolingScale);
        }
    }
    return static_cast<float>(surfaceTemperature + meltWeight * (targetSkinKelvin - surfaceTemperature));
}

} // namespace derivean::engine::surfaceExplorer
