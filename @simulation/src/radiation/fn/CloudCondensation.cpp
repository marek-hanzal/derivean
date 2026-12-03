#include "radiation/fn/CloudColumn.hpp"

#include "core/fn/Exact.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <numeric>
#include <utility>

namespace derivean::radiation {
namespace {

constexpr int PressureSteps = 160;

double massShare(double ratio) { return std::isinf(ratio) ? 1.0 : ratio / (1.0 + ratio); }

double viscosityPaS(double kelvin, double vaporRatio) {
    // U.S. Standard Atmosphere (1976), Eq. 51, and IAPWS R12-08 (Huber et al. 2009)
    // dilute-steam viscosity. Mass interpolation is a reduced gas-mixture closure.
    const double dry = 1.458e-6 * kelvin * std::sqrt(kelvin) / (kelvin + 110.4);
    // Hold the vapor fit at its cold fluid boundary for ice-cloud conditions.
    const double reduced = std::max(detail::CloudTripleKelvin, kelvin) / WaterCriticalKelvin;
    const double t = 1.0 / reduced;
    const double steam = 1.0e-4 * std::sqrt(reduced) /
        (1.67752 + t * (2.20462 + t * (0.6366564 - t * 0.241605)));
    return std::fma(massShare(vaporRatio), steam - dry, dry);
}

double fallSpeed(const AirPointThermodynamics& air, double mu, double meanFreePathM,
                 double effectiveRadiusM, double particleDensity) {
    // Ackerman & Marley (2001), Eq. 9 and Table 1, use a lognormal size with
    // sigma = 2. Stokes speed is proportional to squared radius. Its mass
    // moment has r_fall² / r_eff² = exp(3 ln²(sigma)). See credits/atmosphere.md.
    static const double radiusRatio = [] {
        const double logSigma = core::exact::log(2.0);
        return core::exact::exp(1.5 * logSigma * logSigma);
    }();
    const double radius = effectiveRadiusM * radiusRatio;
    const double buoyancy = physics::Gravity * std::max(0.0, particleDensity - air.densityKgM3);
    if (buoyancy == 0.0) return 0.0;
    // Their B1 and B3 viscous and inertial limits act as additive drag.
    const double slip = 1.0 + 1.26 * meanFreePathM / radius;
    const double stokes = (2.0 / 9.0) * buoyancy * radius * radius * slip / mu;
    const double inertial = std::sqrt((8.0 / (3.0 * 0.45)) * buoyancy * radius / air.densityKgM3);
    return 2.0 * stokes / (1.0 + core::exact::hypot(1.0, 2.0 * stokes / inertial));
}

double iceShare(detail::CloudLevel low, detail::CloudLevel high) {
    if (low.kelvin <= detail::CloudTripleKelvin) return 1.0;
    if (high.kelvin >= detail::CloudTripleKelvin) return 0.0;
    return (detail::CloudTripleKelvin - high.kelvin) / (low.kelvin - high.kelvin);
}

// Analytic sedimentation over a layer whose saturation changes linearly.
// The first moment is the mean survival of an entering excess. The second
// is the mean survival of the distributed condensate source.
std::pair<double, double> settlingMoments(double decay) {
    if (decay < 1.0e-3) {
        return {1.0 - decay * (0.5 - decay / 6.0), 0.5 - decay * (1.0 / 6.0 - decay / 24.0)};
    }
    const double average = -core::exact::expm1(-decay) / decay;
    return {average, (1.0 - average) / decay};
}

} // namespace

CloudColumn cloudColumn(DryGasColumn dry, double availableWaterKgM2, double groundKelvin,
                        double skinKelvin, double convectiveWm2, double wetSurfaceShare, double wetSaturationPa) {
    if (!(availableWaterKgM2 > 0.0 && groundKelvin > skinKelvin && skinKelvin > 0.0 && convectiveWm2 > 0.0 &&
          dry.carbonWeightPa >= 0.0 && dry.oxygenWeightPa >= 0.0) ||
        !std::isfinite(availableWaterKgM2 + groundKelvin + skinKelvin + convectiveWm2 + dry.carbonWeightPa + dry.oxygenWeightPa))
        return {};

    const auto gas = airColumnGas(dry);
    double totalWater = availableWaterKgM2 / gas.dryKgM2;
    detail::CloudLevel level{physics::Gravity * (gas.dryKgM2 + availableWaterKgM2), groundKelvin, 0.0};
    if (!std::isfinite(level.pressure)) return {};
    if (wetSurfaceShare > 0.0) {
        const double satPa = wetSaturationPa > 0.0
            ? wetSaturationPa
            : (groundKelvin < WaterCriticalKelvin ? saturatedWaterPressurePa(groundKelvin) : 0.0);
        const double vaporPa = detail::cloudWetBoundaryVaporPa(dry, availableWaterKgM2, satPa, wetSurfaceShare);
        totalWater = airVaporAtPartialPressureKgM2(gas, level.pressure, vaporPa) / gas.dryKgM2;
    }

    // Two entries per pressure interval allow an unsaturated prefix before
    // the lifting condensation level. Dropout is local and no state persists.
    std::array<detail::CloudLayer, 2 * PressureSteps> layers;
    int count = 0;
    CloudColumn cloud;
    double liquidTemperature = 0.0, iceTemperature = 0.0;
    double rainingDepth = 0.0, rainingUpdraft = 0.0;
    for (int step = 0; step < PressureSteps && level.kelvin > skinKelvin; ++step) {
        auto low = detail::cloudAirAt(gas, level, totalWater);
        double width = detail::CloudLogPressureStep;
        if (totalWater < low.saturation &&
            detail::advanceDryCloudStep(gas, totalWater, skinKelvin, level, low, width, layers.data(), count))
            continue;

        if (cloud.dewPressurePa == 0.0) {
            cloud.dewPressurePa = level.pressure;
            cloud.dewKelvin = level.kelvin;
        }
        // The liquid and ice adiabats have different latent derivatives.
        // End a warm interval at freezing and take the cold-side lapse next.
        const double phaseFloor = level.kelvin > detail::CloudTripleKelvin
            ? std::max(skinKelvin, detail::CloudTripleKelvin) : skinKelvin;
        if (level.kelvin == detail::CloudTripleKelvin && skinKelvin < detail::CloudTripleKelvin) {
            auto icy = level;
            icy.kelvin = std::nextafter(detail::CloudTripleKelvin, 0.0);
            low = detail::cloudAirAt(gas, icy, totalWater);
        }
        double half = 0.5 * width;
        const auto middle = detail::cloudHigher(level, low.air, half, detail::cloudAscent(low.air, true), phaseFloor);
        const auto mid = detail::cloudAirAt(gas, middle, totalWater);
        const auto upper = detail::cloudHigher(level, mid.air, width, detail::cloudAscent(mid.air, true), phaseFloor);
        const double startSaturation = std::min(totalWater, low.saturation);
        const double endSaturation = std::min(totalWater, airSaturationVaporKgM2(gas, upper.pressure, upper.kelvin) / gas.dryKgM2);
        const double vapor = std::midpoint(startSaturation, endSaturation);
        const double excess = totalWater - startSaturation;
        const double condensed = startSaturation - endSaturation;
        const double ice = iceShare(level, upper);
        double retained = 0.0;
        if (vapor < totalWater) {
            const auto& air = mid.air;
            const double transportVapor = std::min(totalWater, mid.saturation);
            const double mu = viscosityPaS(middle.kelvin, transportVapor);
            // Kinetic mean free path from dilute viscosity and mean thermal speed.
            const double meanFreePath = (mu / middle.pressure) *
                std::sqrt(std::numbers::pi * 0.5 * air.gasConstantJkgK * middle.kelvin);
            const double liquidFall = ice < 1.0 ? fallSpeed(air, mu, meanFreePath, detail::CloudLiquidRadiusM, physics::LiquidEquivalentDensity) : 0.0;
            const double iceFall = ice > 0.0 ? fallSpeed(air, mu, meanFreePath, detail::CloudIceRadiusM, detail::CloudIceDensityKgM3) : 0.0;
            const double settling = std::fma(ice, iceFall - liquidFall, liquidFall);
            // Ackerman & Marley (2001) Eq. 5 with L = H for the convecting column.
            const double w = core::exact::cbrt(air.gasConstantJkgK * (convectiveWm2 / air.densityKgM3) / air.heatCapacityJkgK) / 3.0;
            if (w > 0.0) {
                const double decay = width * settling / w;
                const auto [survival, source] = settlingMoments(decay);
                retained = std::clamp(excess * survival + condensed * source, 0.0, totalWater - vapor);
                const double endCloud = std::max(0.0, excess * core::exact::exp(-decay) + condensed * survival);
                totalWater = std::min(totalWater, endSaturation + endCloud);
            } else totalWater = endSaturation;
            const double dryDensity = air.densityKgM3 / (1.0 + transportVapor);
            const double settlingFlux = dryDensity * retained * settling;
            cloud.peakSettlingKgM2s = std::max(cloud.peakSettlingKgM2s, settlingFlux);
            const double settlingDepth = settlingFlux * (level.pressure - upper.pressure);
            rainingDepth += settlingDepth;
            rainingUpdraft += settlingDepth * dryDensity * w;
        }
        const auto layer = detail::cloudLayerAt(level, upper, vapor, retained, ice);
        layers[count++] = layer;
        const double layerKelvin = std::midpoint(level.kelvin, upper.kelvin);
        liquidTemperature += layer.liquid * layerKelvin;
        iceTemperature += layer.ice * layerKelvin;
        cloud.liquidKgM2 += layer.liquid;
        cloud.iceKgM2 += layer.ice;
        level = upper;
    }
    if (cloud.liquidKgM2 + cloud.iceKgM2 == 0.0) return {};
    if (rainingDepth > 0.0) cloud.precipitatingUpdraftKgM2s = rainingUpdraft / rainingDepth;
    if (cloud.liquidKgM2 > 0.0) cloud.liquidMeanKelvin = liquidTemperature / cloud.liquidKgM2;
    if (cloud.iceKgM2 > 0.0) cloud.iceMeanKelvin = iceTemperature / cloud.iceKgM2;
    const double totalCondensate = cloud.liquidKgM2 + cloud.iceKgM2;
    if (totalCondensate > availableWaterKgM2) {
        const double scale = availableWaterKgM2 / totalCondensate;
        cloud.liquidKgM2 *= scale;
        cloud.iceKgM2 *= scale;
    }
    cloud.liquidRadiusM = detail::CloudLiquidRadiusM;
    cloud.iceRadiusM = detail::CloudIceRadiusM;
    if (!detail::finalizeCloudTopOptics(gas, dry, availableWaterKgM2, totalWater, level,
                                        std::span(layers.data(), size_t(count)), cloud))
        return {};
    return cloud;
}

} // namespace derivean::radiation
