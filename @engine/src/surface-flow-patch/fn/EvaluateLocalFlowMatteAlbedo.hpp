#pragma once

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Modulates a cell's authoritative planetary equation-of-state matte diffuse albedo for active local fluid/crust
// evolution. Guarantees:
// 1. Exact 0.0000 delta (returns baseMatteAlbedoRgb verbatim) whenever mobileDepthMeters <= 0 and
//    accretedBedThicknessMeters <= 0 (all cold, dry, or immobile rock across all six equation-of-state species).
// 2. Exact 0.0000 delta at undisturbed initial state (currentSkinTemperatureKelvin <= initialSkinTemperatureKelvin).
// 3. Smoothly matches surfaceExplorer::modulateStratumMatteAlbedoRgb high-temperature molten scoria darkening
//    (> 900 K) whenever hotter active fluid or fresh crust advances over cooler base rock.
[[nodiscard]] inline glm::vec3 evaluateLocalFlowCellMatteAlbedoRgb(glm::vec3 baseMatteAlbedoRgb,
                                                                   double initialSkinTemperatureKelvin,
                                                                   double currentSkinTemperatureKelvin,
                                                                   double mobileDepthMeters,
                                                                   double accretedBedThicknessMeters) noexcept {
    const double totalFluidLayerMeters = std::max(0.0, mobileDepthMeters) + std::max(0.0, accretedBedThicknessMeters);
    if (!(totalFluidLayerMeters > 0.0) || !std::isfinite(currentSkinTemperatureKelvin)) {
        return baseMatteAlbedoRgb;
    }

    constexpr double moltenDarkeningStartKelvin = 900.0;
    constexpr double moltenDarkeningSpanKelvin = 600.0;
    constexpr double fullOpticalLayerThicknessMeters = 0.05;
    constexpr glm::vec3 moltenScoriaAlbedoRgb{0.052f, 0.042f, 0.038f};

    const double safeInitialKelvin = (std::isfinite(initialSkinTemperatureKelvin) && initialSkinTemperatureKelvin > 0.0)
                                         ? initialSkinTemperatureKelvin
                                         : currentSkinTemperatureKelvin;
    const double initialDarkening =
        std::clamp((safeInitialKelvin - moltenDarkeningStartKelvin) / moltenDarkeningSpanKelvin, 0.0, 1.0);
    const double currentDarkening =
        std::clamp((currentSkinTemperatureKelvin - moltenDarkeningStartKelvin) / moltenDarkeningSpanKelvin, 0.0, 1.0);
    if (!(currentDarkening > initialDarkening) || !(initialDarkening < 1.0)) {
        return baseMatteAlbedoRgb;
    }

    const double layerCoverage = std::clamp(totalFluidLayerMeters / fullOpticalLayerThicknessMeters, 0.0, 1.0);
    const double incrementalDarkening =
        layerCoverage * std::clamp((currentDarkening - initialDarkening) / (1.0 - initialDarkening), 0.0, 1.0);
    return glm::clamp(glm::mix(baseMatteAlbedoRgb, moltenScoriaAlbedoRgb, static_cast<float>(incrementalDarkening)),
                      glm::vec3{0.01f}, glm::vec3{0.95f});
}

} // namespace derivean::engine::surfaceFlowPatch
