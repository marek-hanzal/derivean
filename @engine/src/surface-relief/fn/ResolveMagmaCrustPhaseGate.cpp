#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"

#include <algorithm>

namespace derivean::engine::surfaceExplorer {

double resolveAuthoritativeMoltenBulkTemperatureKelvin(double surfaceTemperatureKelvin, double solidusTemperatureKelvin,
                                                       double liquidusTemperatureKelvin, double mobileDepthMeters,
                                                       double liquidMassFraction,
                                                       double meltPercolationThreshold) noexcept {
    if (!(surfaceTemperatureKelvin > exposedMagmaSkinRampStartKelvin) ||
        !(solidusTemperatureKelvin >= minimumSilicateMagmaSolidusKelvin) ||
        !(liquidusTemperatureKelvin > solidusTemperatureKelvin) ||
        !(mobileDepthMeters > magmaCrustMinimumDepthMeters) || !(liquidMassFraction > meltPercolationThreshold)) {
        return surfaceTemperatureKelvin;
    }
    const double clampedLiquidFraction = std::clamp(liquidMassFraction, 0.0, 1.0);
    const double inferredBulkTemperatureKelvin =
        solidusTemperatureKelvin + clampedLiquidFraction * (liquidusTemperatureKelvin - solidusTemperatureKelvin);
    const double moltenBulkTemperatureKelvin = std::max(surfaceTemperatureKelvin, inferredBulkTemperatureKelvin);
    const double exposedSkinRampWeight =
        magmaCrustSmoothRamp(surfaceTemperatureKelvin, exposedMagmaSkinRampStartKelvin, exposedMagmaSkinRampFullKelvin);
    const double depthRampWeight =
        magmaCrustSmoothRamp(mobileDepthMeters, magmaCrustMinimumDepthMeters, magmaCrustFullDepthMeters);
    const double percolationRampEnd = std::min(1.0, meltPercolationThreshold + exposedMagmaPercolationRampWidth);
    const double percolationRampWeight =
        percolationRampEnd > meltPercolationThreshold
            ? magmaCrustSmoothRamp(clampedLiquidFraction, meltPercolationThreshold, percolationRampEnd)
            : 1.0;
    const double recoveryBlendWeight = exposedSkinRampWeight * depthRampWeight * percolationRampWeight;
    if (!(recoveryBlendWeight > 0.0)) {
        return surfaceTemperatureKelvin;
    }
    if (recoveryBlendWeight >= 1.0) {
        return moltenBulkTemperatureKelvin;
    }
    return surfaceTemperatureKelvin + recoveryBlendWeight * (moltenBulkTemperatureKelvin - surfaceTemperatureKelvin);
}

bool canEvaluateMagmaOceanCrust(double bulkTemperatureKelvin, double solidusTemperatureKelvin,
                                double liquidusTemperatureKelvin, double mobileDepthMeters,
                                bool hasNearbyMoltenFluid) noexcept {
    if (!(solidusTemperatureKelvin >= minimumSilicateMagmaSolidusKelvin) ||
        !(liquidusTemperatureKelvin > solidusTemperatureKelvin)) {
        return false;
    }
    if (bulkTemperatureKelvin > solidusTemperatureKelvin && mobileDepthMeters > magmaCrustMinimumDepthMeters) {
        return true;
    }
    const double minimumQuenchedCollarKelvin =
        std::max(minimumSilicateMagmaSolidusKelvin - magmaCrustQuenchedCollarSpanKelvin,
                 solidusTemperatureKelvin - magmaCrustQuenchedCollarSpanKelvin);
    return hasNearbyMoltenFluid && bulkTemperatureKelvin > minimumQuenchedCollarKelvin;
}

} // namespace derivean::engine::surfaceExplorer
