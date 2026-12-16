#pragma once

#include "astronomy/schema/PlanetEarthshineState.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::render::world {

// Extracts authoritative planetary mean temperature, Bond albedo, diffuse reflectance chromaticity,
// and mean incandescent thermal emission from the live PlanetSurfaceMap to drive physical Lunar Earthshine.
[[nodiscard]] inline ::derivean::simulation::astronomy::PlanetEarthshineState extractPlanetEarthshineState(
    const PlanetSurfaceMap* surfaceMap, double fallbackMeanTemperatureKelvin = 288.0) noexcept {
    ::derivean::simulation::astronomy::PlanetEarthshineState state{};
    if (surfaceMap == nullptr) {
        state.globalMeanSurfaceTemperatureKelvin = fallbackMeanTemperatureKelvin;
        state.meanSurfaceBondAlbedo = 0.12;
        state.meanSurfaceReflectanceRgb = {0.12, 0.11, 0.10};
        return state;
    }

    state.globalMeanSurfaceTemperatureKelvin = surfaceMap->meanSurfaceTemperatureKelvin;
    double meanAlbedoLuminance = 0.0;
    double meanEmissionLuminance = 0.0;
    if (!surfaceMap->coarseExposureLuminanceGrid.empty()) {
        for (const auto& entry : surfaceMap->coarseExposureLuminanceGrid) {
            meanAlbedoLuminance += static_cast<double>(entry.x);
            meanEmissionLuminance += static_cast<double>(entry.y);
        }
        const double inverseBins = 1.0 / static_cast<double>(surfaceMap->coarseExposureLuminanceGrid.size());
        meanAlbedoLuminance *= inverseBins;
        meanEmissionLuminance *= inverseBins;
        state.meanSurfaceBondAlbedo = std::clamp(meanAlbedoLuminance, 0.04, 0.92);
    }

    if (!surfaceMap->naturalAlbedoAndTemperature.empty()) {
        const std::size_t cellCount = surfaceMap->naturalAlbedoAndTemperature.size();
        const std::size_t sampleStride = std::max<std::size_t>(1U, cellCount / 256U);
        double redSum = 0.0;
        double greenSum = 0.0;
        double blueSum = 0.0;
        double hotTemperatureSum = 0.0;
        std::size_t sampleCount = 0U;
        std::size_t hotSampleCount = 0U;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; cellIndex += sampleStride) {
            const glm::vec4 record = surfaceMap->naturalAlbedoAndTemperature[cellIndex];
            redSum += std::max(static_cast<double>(record.x), 0.0);
            greenSum += std::max(static_cast<double>(record.y), 0.0);
            blueSum += std::max(static_cast<double>(record.z), 0.0);
            if (record.w > 750.0f) {
                hotTemperatureSum += static_cast<double>(record.w);
                ++hotSampleCount;
            }
            ++sampleCount;
        }
        if (sampleCount > 0U) {
            const double inverseSamples = 1.0 / static_cast<double>(sampleCount);
            state.meanSurfaceReflectanceRgb = {redSum * inverseSamples, greenSum * inverseSamples,
                                               blueSum * inverseSamples};
            state.hotIncandescentSurfaceFraction = static_cast<double>(hotSampleCount) * inverseSamples;
            if (meanEmissionLuminance > 1.0e-5 && hotSampleCount > 0U) {
                const double hotMeanTemperature = hotTemperatureSum / static_cast<double>(hotSampleCount);
                const auto tint = ::derivean::simulation::material::computeBlackbodyLinearRgb(hotMeanTemperature);
                const double tintLuminance =
                    0.2126 * tint.redChannel + 0.7152 * tint.greenChannel + 0.0722 * tint.blueChannel;
                if (tintLuminance > 0.0) {
                    const double scale = meanEmissionLuminance / tintLuminance;
                    state.meanThermalEmissionLinearRgb = {tint.redChannel * scale, tint.greenChannel * scale,
                                                          tint.blueChannel * scale};
                }
            }
        }
    }
    return state;
}

} // namespace derivean::render::world
