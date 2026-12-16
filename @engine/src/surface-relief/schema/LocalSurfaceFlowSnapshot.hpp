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

// Evaluates the CPU-authoritative quiescent radiative skin temperature for distant molten surfaces outside
// the active local patch while leaving cold solid rock and t = 0 states strictly untouched.
[[nodiscard]] inline float evaluateAmbientQuiescentSkinTemperatureKelvin(const LocalSurfaceFlowSnapshot& snapshot,
                                                                         float bulkTemperatureKelvin) noexcept {
    if (!(snapshot.ambientSkinReferenceBulkKelvin > 0.0) || !(snapshot.ambientSkinTemperatureKelvin > 0.0) ||
        !(snapshot.ambientSkinLiquidusKelvin > snapshot.ambientSkinSolidusKelvin) ||
        !(static_cast<double>(bulkTemperatureKelvin) > snapshot.ambientSkinSolidusKelvin)) {
        return bulkTemperatureKelvin;
    }
    // Match the fluid percolation threshold (melt fraction >= 40%) across [0.30, 0.40] so every mobile molten
    // ocean (including partially molten 48%-melt oceans) cools 100% seamlessly to the horizon while solid rock
    // remains untouched. Mirrors resolveSurfaceEmissionRadiance in PlanetSurface.vert.slang verbatim.
    const double meltBandWidthKelvin = snapshot.ambientSkinLiquidusKelvin - snapshot.ambientSkinSolidusKelvin;
    const double meltGateStartKelvin = snapshot.ambientSkinSolidusKelvin + 0.30 * meltBandWidthKelvin;
    const double meltGateEndKelvin = snapshot.ambientSkinSolidusKelvin + 0.40 * meltBandWidthKelvin;
    const double surfaceTemperature = static_cast<double>(bulkTemperatureKelvin);
    if (!(surfaceTemperature > meltGateStartKelvin)) {
        return bulkTemperatureKelvin;
    }
    const double normalized = std::clamp(
        (surfaceTemperature - meltGateStartKelvin) / std::max(1.0, meltGateEndKelvin - meltGateStartKelvin), 0.0, 1.0);
    const double meltWeight = normalized * normalized * (3.0 - 2.0 * normalized);
    const double skinScale =
        std::min(1.0, snapshot.ambientSkinTemperatureKelvin / snapshot.ambientSkinReferenceBulkKelvin);
    const double cooledTargetKelvin = (surfaceTemperature > snapshot.ambientSkinReferenceBulkKelvin)
                                          ? (surfaceTemperature * skinScale)
                                          : std::min(surfaceTemperature, snapshot.ambientSkinTemperatureKelvin);
    return static_cast<float>(surfaceTemperature + meltWeight * (cooledTargetKelvin - surfaceTemperature));
}

} // namespace derivean::engine::surfaceExplorer
