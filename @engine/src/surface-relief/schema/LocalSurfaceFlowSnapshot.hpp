#pragma once

#include <algorithm>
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
    std::uint64_t patchRevision = 0U;
    bool hasActiveMobileFlow = false;
    bool ambientOnly = false;

    // Flat row-major (gridSideCells * gridSideCells) authoritative fluid/crust fields.
    std::vector<double> surfaceElevationMeters;
    std::vector<float> temperatureKelvin;
    std::vector<float> liquidMassFraction;
    std::vector<float> mobileDepthMeters;
    std::vector<float> accretedBedThicknessMeters;
    std::vector<glm::vec3> matteAlbedoRgb;
};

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
    const double skinScale = std::min(1.0, snapshot.ambientSkinTemperatureKelvin / referenceTemperatureKelvin);
    const double cooledTargetKelvin = (surfaceTemperature > referenceTemperatureKelvin)
                                          ? (surfaceTemperature * skinScale)
                                          : std::min(surfaceTemperature, snapshot.ambientSkinTemperatureKelvin);
    return static_cast<float>(surfaceTemperature + meltWeight * (cooledTargetKelvin - surfaceTemperature));
}

} // namespace derivean::engine::surfaceExplorer
