// Cloud condensation, sedimentation and optical moments share one bounded
// pressure profile and its condensable inventory (321 lines).
#include "sphere/fn/CloudColumn.hpp"

#include "core/fn/Exact.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "sphere/fn/AirThermodynamics.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <numeric>
#include <utility>

namespace derivean::sim {
namespace {

constexpr double TripleKelvin = 273.16; // IAPWS, credits/planet.md
// Representative particle sizes used in atmosphere/fn/Cloud.cpp as well.
constexpr double LiquidRadiusM = 10.0e-6, IceRadiusM = 30.0e-6;
constexpr double IceDensityKgM3 = 917.0;
constexpr double LogPressureStep = 0.125;
constexpr double PressureStepFactor = 0.8824969025845954; // exp(-LogPressureStep)
constexpr int PressureSteps = 160;

struct Level { double pressure, kelvin, height; };
struct Layer {
    Level low, high;
    double dry, vapor, liquid, ice; // kg/m²
};

struct AirSample {
    AirPointThermodynamics air;
    double saturation;
};

AirSample airAt(const AirColumnGas& gas, Level level, double waterRatio) {
    const double water = waterRatio * gas.dryKgM2;
    auto point = airPointThermodynamics(gas, level.pressure, level.kelvin, water);
    if (point.saturationVaporKgM2 < water)
        point = airPointThermodynamics(gas, level.pressure, level.kelvin, point.saturationVaporKgM2);
    return {point, point.saturationVaporKgM2 / gas.dryKgM2};
}

double massShare(double ratio) { return std::isinf(ratio) ? 1.0 : ratio / (1.0 + ratio); }

double ascent(const AirPointThermodynamics& air, bool saturated) {
    // d ln(T) / d ln(p) from hydrostatic balance and the actual gas lapse.
    const double lapse = saturated ? air.pseudoadiabatKelvinPerM : air.dryLapseKelvinPerM;
    return lapse * air.gasConstantJkgK / physics::Gravity;
}

Level higher(Level from, const AirPointThermodynamics& air, double& width, double slope, double skinK) {
    double kelvin = from.kelvin * core::exact::exp(-width * slope);
    if (kelvin < skinK) {
        width = core::exact::log(from.kelvin / skinK) / slope;
        kelvin = skinK;
    }
    const double height = from.height + width * (air.gasConstantJkgK / physics::Gravity) * std::midpoint(from.kelvin, kelvin);
    const double pressureFactor = width == LogPressureStep ? PressureStepFactor : core::exact::exp(-width);
    return {from.pressure * pressureFactor, kelvin, height};
}

double viscosityPaS(double kelvin, double vaporRatio) {
    // U.S. Standard Atmosphere (1976), Eq. 51, and IAPWS R12-08 (Huber et al. 2009)
    // dilute-steam viscosity. Mass interpolation is a reduced gas-mixture closure.
    const double dry = 1.458e-6 * kelvin * std::sqrt(kelvin) / (kelvin + 110.4);
    // Hold the vapor fit at its cold fluid boundary for ice-cloud conditions.
    const double reduced = std::max(TripleKelvin, kelvin) / WaterCriticalKelvin;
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

double iceShare(Level low, Level high) {
    if (low.kelvin <= TripleKelvin) return 1.0;
    if (high.kelvin >= TripleKelvin) return 0.0;
    return (TripleKelvin - high.kelvin) / (low.kelvin - high.kelvin);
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

Layer layerAt(Level low, Level high, double vapor, double cloud = 0.0, double iceFraction = 0.0) {
    const double dry = ((low.pressure - high.pressure) / physics::Gravity) / (1.0 + vapor + cloud);
    return {low, high, dry, dry * vapor, dry * cloud * (1.0 - iceFraction), dry * cloud * iceFraction};
}

double extinction(const Layer& layer) {
    // Ackerman & Marley (2001) Eq. 16, extinction efficiency 2 for geometric scatterers.
    return 1.5 * (layer.liquid / (physics::LiquidEquivalentDensity * LiquidRadiusM) + layer.ice / (IceDensityKgM3 * IceRadiusM));
}

double wetBoundaryVaporPa(DryGasColumn dry, double availableWaterKgM2, double saturationPa, double wetShare) {
    const auto bulk = gasPressures(dry, availableWaterKgM2);
    if (!(wetShare > 0.0 && saturationPa > 0.0 && saturationPa < bulk.totalPa)) return bulk.vaporPa;
    const double share = std::min(wetShare, 1.0);
    return std::fma(share, saturationPa - bulk.vaporPa, bulk.vaporPa);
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
    Level level{physics::Gravity * (gas.dryKgM2 + availableWaterKgM2), groundKelvin, 0.0};
    if (!std::isfinite(level.pressure)) return {};
    if (wetSurfaceShare > 0.0) {
        const double satPa = wetSaturationPa > 0.0
            ? wetSaturationPa
            : (groundKelvin < WaterCriticalKelvin ? saturatedWaterPressurePa(groundKelvin) : 0.0);
        const double vaporPa = wetBoundaryVaporPa(dry, availableWaterKgM2, satPa, wetSurfaceShare);
        totalWater = airVaporAtPartialPressureKgM2(gas, level.pressure, vaporPa) / gas.dryKgM2;
    }

    // Two entries per pressure interval allow an unsaturated prefix before
    // the lifting condensation level. Dropout is local and no state persists.
    std::array<Layer, 2 * PressureSteps> layers;
    int count = 0;
    CloudColumn cloud;
    double liquidTemperature = 0.0, iceTemperature = 0.0;
    double rainingDepth = 0.0, rainingUpdraft = 0.0;
    for (int step = 0; step < PressureSteps && level.kelvin > skinKelvin; ++step) {
        auto low = airAt(gas, level, totalWater);
        double width = LogPressureStep;
        if (totalWater < low.saturation) {
            double half = 0.5 * width;
            const auto middle = higher(level, low.air, half, ascent(low.air, false), skinKelvin);
            const auto dryAir = airPointThermodynamics(gas, middle.pressure, middle.kelvin, totalWater * gas.dryKgM2);
            const double slope = ascent(dryAir, false);
            double drySpan = width;
            const auto upper = higher(level, dryAir, drySpan, slope, skinKelvin);
            const double saturation = airSaturationVaporKgM2(gas, upper.pressure, upper.kelvin) / gas.dryKgM2;
            if (totalWater <= saturation) {
                layers[count++] = layerAt(level, upper, totalWater);
                level = upper;
                continue;
            }
            // Locate the onset against an actual dry ascent. Interpolating
            // the signed margins makes neighboring brackets agree at their
            // shared endpoint, so crossing it cannot move the whole cloud.
            const auto margin = [totalWater](double capacity) {
                if (std::isinf(capacity)) return 1.0;
                return (capacity - totalWater) / std::max(capacity, totalWater);
            };
            double lowerSpan = 0.0, upperSpan = drySpan;
            double lowerMargin = margin(low.saturation), upperMargin = margin(saturation);
            for (int i = 0; i < 10; ++i) {
                double trialSpan = std::midpoint(lowerSpan, upperSpan);
                const auto trial = higher(level, dryAir, trialSpan, slope, skinKelvin);
                const double capacity = airSaturationVaporKgM2(gas, trial.pressure, trial.kelvin) / gas.dryKgM2;
                const double trialMargin = margin(capacity);
                if (trialMargin >= 0.0) {
                    lowerSpan = trialSpan;
                    lowerMargin = trialMargin;
                } else {
                    upperSpan = trialSpan;
                    upperMargin = trialMargin;
                }
            }
            const double frac = lowerMargin / (lowerMargin - upperMargin);
            double dryPart = std::fma(frac, upperSpan - lowerSpan, lowerSpan);
            const auto base = higher(level, dryAir, dryPart, slope, skinKelvin);
            layers[count++] = layerAt(level, base, totalWater);
            level = base;
            width -= dryPart;
            low = airAt(gas, level, totalWater);
        }

        if (cloud.dewPressurePa == 0.0) {
            cloud.dewPressurePa = level.pressure;
            cloud.dewKelvin = level.kelvin;
        }
        // The liquid and ice adiabats have different latent derivatives.
        // End a warm interval at freezing and take the cold-side lapse next.
        const double phaseFloor = level.kelvin > TripleKelvin ? std::max(skinKelvin, TripleKelvin) : skinKelvin;
        if (level.kelvin == TripleKelvin && skinKelvin < TripleKelvin) {
            auto icy = level;
            icy.kelvin = std::nextafter(TripleKelvin, 0.0);
            low = airAt(gas, icy, totalWater);
        }
        double half = 0.5 * width;
        const auto middle = higher(level, low.air, half, ascent(low.air, true), phaseFloor);
        const auto mid = airAt(gas, middle, totalWater);
        const auto upper = higher(level, mid.air, width, ascent(mid.air, true), phaseFloor);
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
            const double liquidFall = ice < 1.0 ? fallSpeed(air, mu, meanFreePath, LiquidRadiusM, physics::LiquidEquivalentDensity) : 0.0;
            const double iceFall = ice > 0.0 ? fallSpeed(air, mu, meanFreePath, IceRadiusM, IceDensityKgM3) : 0.0;
            const double settling = std::fma(ice, iceFall - liquidFall, liquidFall);
            // Ackerman & Marley (2001) Eq. 5 with L = H for the convecting column.
            const double w = core::exact::cbrt(air.gasConstantJkgK * (convectiveWm2 / air.densityKgM3) / air.heatCapacityJkgK) / 3.0;
            // Solve Eq. 4 over this layer at its midpoint fall speed.
            // In log-pressure coordinates dz/H = -d ln(p).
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
            // Weight by precipitation and hydrostatic depth so changing
            // the peak layer cannot jump the diagnosed precipitation feed.
            const double settlingDepth = settlingFlux * (level.pressure - upper.pressure);
            rainingDepth += settlingDepth;
            rainingUpdraft += settlingDepth * dryDensity * w;
        }
        const auto layer = layerAt(level, upper, vapor, retained, ice);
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
    cloud.liquidRadiusM = LiquidRadiusM;
    cloud.iceRadiusM = IceRadiusM;

    // Above the convective cold trap the residual atmosphere retains its gas
    // mix. Weight the optical height by the same extinction as the local mass.
    const double trappedRatio = std::min(totalWater, airSaturationVaporKgM2(gas, level.pressure, level.kelvin) / gas.dryKgM2);
    double dryAbove = (level.pressure / physics::Gravity) / (1.0 + trappedRatio), vaporAbove = dryAbove * trappedRatio;
    double transmission = 1.0, weightSum = 0.0, dryMoment = 0.0, vaporMoment = 0.0;
    for (int i = count - 1; i >= 0; --i) {
        const auto& layer = layers[i];
        const double depth = extinction(layer);
        if (depth > 0.0 && transmission > 0.0) {
            const double loss = -core::exact::expm1(-depth);
            const double weight = transmission * loss;
            const double within = depth < 1.0e-3 ? 0.5 - depth / 12.0 : 1.0 / depth - (1.0 - loss) / loss;
            cloud.topKelvin += weight * std::fma(within, layer.low.kelvin - layer.high.kelvin, layer.high.kelvin);
            cloud.topPressurePa += weight * std::fma(within, layer.low.pressure - layer.high.pressure, layer.high.pressure);
            cloud.topHeightM += weight * std::fma(within, layer.low.height - layer.high.height, layer.high.height);
            dryMoment += weight * (dryAbove + within * layer.dry);
            vaporMoment += weight * (vaporAbove + within * layer.vapor);
            weightSum += weight;
            transmission *= 1.0 - loss;
        }
        dryAbove += layer.dry;
        vaporAbove += layer.vapor;
    }
    if (weightSum == 0.0) return {};
    cloud.topKelvin /= weightSum;
    cloud.topPressurePa /= weightSum;
    cloud.topHeightM /= weightSum;
    // The descending water ratio leaves the provisional profile drier aloft
    // than a wholly mixed column. Use relative dry mass placement and keep
    // the actual vapor above from this cold trap. The remaining vapor stays
    // in the lower optical column. Neither phase adds atmospheric inventory.
    const double dryFraction = std::clamp(dryMoment / weightSum / dryAbove, 0.0, 1.0);
    const double vaporBudget = std::max(0.0, (availableWaterKgM2 - cloud.liquidKgM2) - cloud.iceKgM2);
    static const double nitrogenKgM2 = gasPressures({}, 0.0).totalPa / physics::Gravity;
    cloud.above = {std::min(vaporBudget, vaporMoment / weightSum),
                   (dry.carbonWeightPa / physics::Gravity) * dryFraction,
                   nitrogenKgM2 * dryFraction, (dry.oxygenWeightPa / physics::Gravity) * dryFraction};
    return cloud;
}

} // namespace derivean::sim
