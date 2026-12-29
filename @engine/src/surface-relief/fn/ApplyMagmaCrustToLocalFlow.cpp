#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {

// Legacy magma-crust elevation and temperature overwrite is retired in favor of terrain-archetypes
// (MoltenSilicateOcean). Preserve elevationMetersInOut, temperatureKelvinInOut, and matteAlbedoRgbInOut untouched while
// still reporting moltenPlateWeightOut from the physical solidus/depth/percolation gate for active local flow patches.
bool applyMagmaOceanCrustToFlowOverlay(const LocalSurfaceFlowSnapshot& patch, glm::dvec3 surfaceDirectionUnit,
                                       double /*filterWidthMeters*/, double bulkTemperatureKelvin,
                                       double mobileDepthMeters, double liquidMassFraction,
                                       double& /*elevationMetersInOut*/, float& /*temperatureKelvinInOut*/,
                                       glm::vec3& /*matteAlbedoRgbInOut*/, bool hasNearbyMoltenFluid,
                                       bool /*photometricAreaAverageOnly*/, double solidusTemperatureOverrideKelvin,
                                       double liquidusTemperatureOverrideKelvin, double meltPercolationOverride,
                                       float* crustActivityWeightOut, glm::vec3* /*unblendedCrustAlbedoRgbOut*/,
                                       float* moltenPlateWeightOut) noexcept {
    if (crustActivityWeightOut != nullptr) {
        *crustActivityWeightOut = 0.0f;
    }
    if (moltenPlateWeightOut != nullptr) {
        *moltenPlateWeightOut = 0.0f;
    }
    if (patch.fluidKind == SurfaceFlowFluidKind::Water || patch.useUniformAmbientShaderCooling ||
        !(patch.planetRadiusMeters > 0.0)) {
        return false;
    }
    const double resolvedSolidusKelvin =
        (solidusTemperatureOverrideKelvin > 0.0 && liquidusTemperatureOverrideKelvin > solidusTemperatureOverrideKelvin)
            ? solidusTemperatureOverrideKelvin
            : patch.ambientSkinSolidusKelvin;
    const double resolvedLiquidusKelvin =
        (solidusTemperatureOverrideKelvin > 0.0 && liquidusTemperatureOverrideKelvin > solidusTemperatureOverrideKelvin)
            ? liquidusTemperatureOverrideKelvin
            : patch.ambientSkinLiquidusKelvin;
    const double resolvedPercolation = (meltPercolationOverride > 0.0 && meltPercolationOverride < 1.0)
                                           ? meltPercolationOverride
                                           : patch.ambientSkinPercolationThreshold;
    if (!(resolvedSolidusKelvin > 0.0) || !(resolvedLiquidusKelvin > resolvedSolidusKelvin)) {
        return false;
    }
    if (!hasNearbyMoltenFluid && !(mobileDepthMeters > magmaCrustMinimumDepthMeters)) {
        return false;
    }
    const double directionLength = glm::length(surfaceDirectionUnit);
    if (!std::isfinite(directionLength) || !(directionLength > 0.5)) {
        return false;
    }
    if (moltenPlateWeightOut != nullptr &&
        canEvaluateMagmaOceanCrust(bulkTemperatureKelvin, resolvedSolidusKelvin, resolvedLiquidusKelvin,
                                   mobileDepthMeters, hasNearbyMoltenFluid)) {
        const double temperatureWeight = magmaCrustSmoothRamp(
            bulkTemperatureKelvin, resolvedSolidusKelvin, resolvedSolidusKelvin + magmaCrustTemperatureGateSpanKelvin);
        const double depthWeight =
            magmaCrustSmoothRamp(mobileDepthMeters, magmaCrustMinimumDepthMeters, magmaCrustFullDepthMeters);
        const double percolationWeight =
            magmaCrustSmoothRamp(liquidMassFraction, std::max(0.0, resolvedPercolation - 0.02),
                                 std::min(1.0, resolvedPercolation + 0.08));
        *moltenPlateWeightOut = static_cast<float>(std::clamp(temperatureWeight * depthWeight * percolationWeight, 0.0, 1.0));
    }
    return false;
}

} // namespace derivean::engine::surfaceExplorer
