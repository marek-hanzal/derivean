#include "water/fn/WavesInternal.hpp"

#include "astronomy/fn/Tide.hpp"
#include "core/fn/Exact.hpp"
#include "weather/constant/Weather.hpp"

#include <algorithm>

namespace derivean::water {

double waterSurfacePressureAnomaly(double reducedPressurePa, double referencePressurePa, double heightAboveDatumM) {
    return (reducedPressurePa - referencePressurePa) * core::exact::exp(-heightAboveDatumM / weather::WeatherScaleHeight);
}

TideEstimate computeTideEstimate(
    const astronomy::Sky& sky,
    geometry::Vec3 ecefObserver,
    double seaScale,
    double pressureAnomalyPa,
    double eqTideMean) {
    TideEstimate est{};
    const double eqTide = astronomy::equilibriumTide(sky, ecefObserver) - eqTideMean;
    const double astroTide = std::clamp(eqTide * LoveFactor * ShelfAmplification * seaScale, -2.2, 2.2);
    // Bounded static inverse-barometer response. The weather reference substitutes for
    // the instantaneous wet-area mean pressure in Gaspar & Ponte (1997, docs/credits/coasts.md).
    est.barometricSurge = std::clamp(-pressureAnomalyPa * seaScale / (SeaDensity * Gravity), -0.6, 1.4);
    est.tideHeight = astroTide + est.barometricSurge;
    const double sunLen = length(sky.sun);
    const double moonLen = length(sky.moon);
    if (sunLen > 1.0 && moonLen > 1.0) {
        const double align = dot(sky.sun, sky.moon) / (sunLen * moonLen);
        est.springNeap = std::clamp(align * align, 0.0, 1.0);
    }
    return est;
}

WaterOptics computeWaterOptics(const WaterChemistry& chemistry, double windSpeed) {
    // Effective optical coefficients based on the Pope & Fry (1997) pure-water baseline.
    // Local temperature modulates the chlorophyll proxy only when marine productivity exists.
    const double coldFrac = std::clamp((22.0 - chemistry.temperatureC) / 22.0, 0.0, 1.0);
    const double chlorophyll = std::clamp(chemistry.marineBio, 0.0, 1.0) * (0.06 + 0.78 * coldFrac * coldFrac);
    const double brackish = std::clamp((20.0 - chemistry.salinity) / 20.0, 0.0, 1.0);
    const double shelfStir = std::clamp((12.0 - chemistry.waterDepth) / 12.0, 0.0, 1.0)
                           * std::clamp(windSpeed / 16.0, 0.0, 1.0);
    const double turbidity = std::clamp(chemistry.sedimentTurbidity * (0.45 + 0.55 * shelfStir) + brackish * 0.25, 0.0, 1.0);
    const double mineral = std::clamp(chemistry.mineralIron, 0.0, 1.0);
    const double carb = std::clamp(chemistry.carbonate, 0.0, 1.0);

    // Beer-Lambert spectral absorption (1/m): clear warm seas see 25..45 m; cold/turbid/anoxic seas shift naturally.
    WaterOptics optics;
    optics.absorption = {
        0.35 + 0.04 * chlorophyll + 0.14 * turbidity + 0.08 * mineral,
        0.048 + 0.022 * chlorophyll + 0.11 * turbidity + 0.015 * mineral,
        0.016 + 0.036 * chlorophyll + 0.16 * turbidity + 0.065 * mineral + 0.025 * brackish,
    };
    // Dark volume back-scatter albedo (never milky cream!): jewel sapphire in tropics, emerald in cold/Fe seas.
    optics.scatter = {
        0.0014 + 0.0010 * chlorophyll + 0.016 * turbidity + 0.004 * mineral + 0.002 * carb,
        0.0125 + 0.0095 * chlorophyll + 0.015 * turbidity + 0.018 * mineral + 0.014 * carb,
        0.0320 - 0.0100 * chlorophyll - 0.012 * turbidity + 0.006 * mineral + 0.010 * carb,
    };

    return optics;
}

} // namespace derivean::water
