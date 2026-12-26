#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"

#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {

bool applyMagmaOceanCrustToFlowOverlay(const LocalSurfaceFlowSnapshot& patch, glm::dvec3 surfaceDirectionUnit,
                                       double filterWidthMeters, double bulkTemperatureKelvin, double mobileDepthMeters,
                                       double liquidMassFraction, double& elevationMetersInOut,
                                       float& temperatureKelvinInOut, glm::vec3& matteAlbedoRgbInOut,
                                       bool hasNearbyMoltenFluid, bool photometricAreaAverageOnly,
                                       double solidusTemperatureOverrideKelvin,
                                       double liquidusTemperatureOverrideKelvin, double meltPercolationOverride,
                                       float* crustActivityWeightOut, glm::vec3* unblendedCrustAlbedoRgbOut,
                                       float* moltenPlateWeightOut) noexcept {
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
    const MagmaOceanCrustQuery crustQuery{
        .surfaceDirectionUnit = surfaceDirectionUnit / directionLength,
        .planetRadiusMeters = patch.planetRadiusMeters,
        .bulkTemperatureKelvin = bulkTemperatureKelvin,
        .solidusTemperatureKelvin = resolvedSolidusKelvin,
        .liquidusTemperatureKelvin = resolvedLiquidusKelvin,
        .mobileDepthMeters = mobileDepthMeters,
        .liquidMassFraction = liquidMassFraction,
        .meltPercolationThreshold = resolvedPercolation,
        .elapsedSeconds = patch.sessionElapsedSeconds,
        .filterWidthMeters = filterWidthMeters,
        .worldCrustSeed = patch.worldCrustSeed,
        .hasNearbyMoltenFluid = hasNearbyMoltenFluid,
        .photometricAreaAverageOnly = photometricAreaAverageOnly,
    };
    if (crustActivityWeightOut != nullptr) {
        *crustActivityWeightOut = 0.0f;
    }
    const MagmaOceanCrustSample crust = evaluateMagmaOceanCrust(crustQuery, matteAlbedoRgbInOut);
    if (!(crust.crustActivityWeight > 1.0e-5f)) {
        return false;
    }
    elevationMetersInOut += crust.elevationDeltaMeters;
    temperatureKelvinInOut = crust.surfaceTemperatureKelvin;
    matteAlbedoRgbInOut = crust.matteAlbedoRgb;
    if (crustActivityWeightOut != nullptr) {
        *crustActivityWeightOut = crust.crustActivityWeight;
    }
    if (unblendedCrustAlbedoRgbOut != nullptr) {
        *unblendedCrustAlbedoRgbOut = crust.unblendedCrustAlbedoRgb;
    }
    if (moltenPlateWeightOut != nullptr) {
        *moltenPlateWeightOut = crust.moltenPlateWeight;
    }
    return true;
}

} // namespace derivean::engine::surfaceExplorer
