#include "radiation/fn/MarineCloud.hpp"

#include "core/fn/Exact.hpp"
#include "physics/constant/Earth.hpp"
#include "radiation/fn/AirThermodynamics.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::radiation {
namespace {

constexpr double TripleKelvin = 273.16;
constexpr double BoundaryLayerTopM = 700.0; // Wyant et al. (1997), credits/atmosphere.md
constexpr double NearAdiabaticPathKgM2 = 0.15; // Zuidema et al. (2005), credits/atmosphere.md
constexpr double DropletRadiusM = 10.0e-6;
constexpr double InversionRangeKelvin = 10.0; // Wood & Bretherton (2006), section 2
// Shallow marine stratocumulus breaks up as atmospheric H₂O transitions from
// dilute to steam-dominated (p_v / p_dry in [0.25, 0.50], ~338-354 K at 1 bar;
// Pierrehumbert & Ding 2016; Wolf & Toon 2015).
constexpr double NearNondiluteRatio = 0.50;

struct Parcel { double pressure, kelvin; };

double tropicalTemperature(const AirColumnGas& gas, double pressure, double kelvin, double available, double skin) {
    // The common source prescribes the free-tropospheric thermal reference.
    // Humidity-weighted dry-to-moist lapse integrates over the 1.0 -> 0.7 p_s band.
    constexpr int Steps = 4;
    static const double width = -core::exact::log(0.7) / Steps;
    static const double nextPressure = core::exact::exp(-width);
    static const double midPressure = core::exact::exp(-0.5 * width);
    const auto exponent = [&](double p, double t) {
        const auto air = airPointThermodynamics(gas, p, t, available);
        const double humidity = std::clamp(air.relativeHumidity, 0.0, 1.0);
        const double lapse = std::fma(humidity, air.pseudoadiabatKelvinPerM - air.dryLapseKelvinPerM,
                                      air.dryLapseKelvinPerM);
        return lapse * air.gasConstantJkgK / physics::Gravity;
    };
    for (int step = 0; step < Steps && kelvin > skin; ++step) {
        const double first = exponent(pressure, kelvin);
        const double middle = std::max(skin, kelvin * core::exact::exp(-0.5 * width * first));
        kelvin = std::max(skin, kelvin * core::exact::exp(-width * exponent(pressure * midPressure, middle)));
        pressure *= nextPressure;
    }
    return kelvin;
}

double massShare(double vapor, double dry) { return vapor / (dry + vapor); }

double wetSurfaceVaporPa(DryGasColumn dry, double vaporKgM2, double kelvin, double boundaryRh) {
    const auto bulk = gasPressures(dry, vaporKgM2);
    const double sat = kelvin < WaterCriticalKelvin ? saturatedWaterPressurePa(kelvin) : 0.0;
    if (!(boundaryRh > 0.0 && sat > 0.0 && sat < bulk.totalPa)) return bulk.vaporPa;
    // Open-ocean turbulent boundary layer moistens dry air toward near-surface relative humidity
    // boundaryRh (~0.80 on Earth, Peixoto & Oort 1992 Table 12.1) without drying air that is already
    // moister than boundaryRh * sat (continuous at boundaryRh -> 0+ and bounded by saturation).
    const double rh = std::min(boundaryRh, 1.0);
    return std::min(sat, std::max(bulk.vaporPa, rh * sat));
}

} // namespace

MarineCloud marineCloud(DryGasColumn dry, double availableWaterKgM2, double seaKelvin,
                        double sourceSstKelvin, double skinKelvin, double marineBoundaryRh) {
    const double warmFloor = std::max(skinKelvin, TripleKelvin);
    if (!(availableWaterKgM2 > 0.0 && seaKelvin > warmFloor && seaKelvin < WaterCriticalKelvin &&
          sourceSstKelvin > 0.0 && skinKelvin > 0.0 && dry.carbonWeightPa >= 0.0 && dry.oxygenWeightPa >= 0.0) ||
        !std::isfinite(availableWaterKgM2 + seaKelvin + sourceSstKelvin + skinKelvin + dry.carbonWeightPa + dry.oxygenWeightPa))
        return {};

    const auto gas = airColumnGas(dry);
    const double pressure = physics::Gravity * (gas.dryKgM2 + availableWaterKgM2);
    if (!std::isfinite(pressure)) return {};
    const auto surfaceVaporAt = [&](double kelvin) {
        if (marineBoundaryRh <= 0.0) return availableWaterKgM2;
        const double vaporPa = wetSurfaceVaporPa(dry, availableWaterKgM2, kelvin, marineBoundaryRh);
        return airVaporAtPartialPressureKgM2(gas, pressure, vaporPa);
    };
    const double surfaceVapor = surfaceVaporAt(seaKelvin);
    const auto column = airPointThermodynamics(gas, pressure, seaKelvin, surfaceVapor);
    const double ratio = column.vaporPartialPa / (pressure - column.vaporPartialPa);
    const double dilute = std::clamp(2.0 * (1.0 - ratio / NearNondiluteRatio), 0.0, 1.0);
    if (dilute == 0.0) return {};
    const double vapor = std::min(surfaceVapor, column.saturationVaporKgM2);
    const auto surface = vapor == surfaceVapor ? column : airPointThermodynamics(gas, pressure, seaKelvin, vapor);

    const auto dryParcel = [&](double height) {
        return Parcel{airPressureAtHeight(pressure, seaKelvin, surface.gasConstantJkgK, surface.dryLapseKelvinPerM, height),
                      seaKelvin - height * surface.dryLapseKelvinPerM};
    };
    const auto canCondense = [&](double height) {
        const auto [p, kelvin] = dryParcel(height);
        return vapor >= airSaturationVaporKgM2(gas, p, kelvin);
    };
    double lcl = 0.0;
    if (vapor < surface.saturationVaporKgM2) {
        double low = 0.0, high = std::min(BoundaryLayerTopM, (seaKelvin - warmFloor) / surface.dryLapseKelvinPerM);
        if (!canCondense(high)) return {};
        for (int step = 0; step < 12; ++step) {
            const double mid = std::midpoint(low, high);
            if (canCondense(mid)) high = mid;
            else low = mid;
        }
        lcl = high;
    }
    const auto base = dryParcel(lcl);
    const auto saturated = airPointThermodynamics(gas, base.pressure, base.kelvin, vapor);
    const double lapse = saturated.pseudoadiabatKelvinPerM;
    const double depth = std::min(BoundaryLayerTopM - lcl, (base.kelvin - warmFloor) / lapse);
    if (!(depth > 0.0)) return {};

    // Wood & Bretherton (2006), Eqs. 4-6, credits/atmosphere.md. Use the
    // near-terrestrial relative pressure levels for the lower-pressure
    // abiotic background. The same potential temperature datum is used at sea level.
    static const double logPressureRatio = -core::exact::log(0.7);
    const double warmerAloft = tropicalTemperature(gas, pressure, sourceSstKelvin, surfaceVaporAt(sourceSstKelvin), skinKelvin);
    const auto drySurface = airPointThermodynamics(gas, pressure, seaKelvin, 0.0);
    const double theta700 = warmerAloft * core::exact::exp(logPressureRatio * gas.dryGasConstantJkgK / drySurface.heatCapacityJkgK);
    const double height700 = (gas.dryGasConstantJkgK * seaKelvin / physics::Gravity) * logPressureRatio;
    const auto layer850 = airPointThermodynamics(gas, 0.85 * pressure, std::midpoint(seaKelvin, warmerAloft), vapor);
    const double moistPotentialLapse = layer850.dryLapseKelvinPerM - layer850.pseudoadiabatKelvinPerM;
    const double inversion = theta700 - seaKelvin - moistPotentialLapse * (height700 - lcl);
    // Keep the observed increase with inversion strength. The fitted
    // modern low-cloud intercept is omitted in this reduced model.
    const double cover = (0.060 * std::clamp(inversion, 0.0, InversionRangeKelvin)) *
        dilute * dilute * (3.0 - 2.0 * dilute);
    if (!(cover > 0.0)) return {};

    const double topKelvin = std::max(warmFloor, base.kelvin - depth * lapse);
    const double topPressure = airPressureAtHeight(base.pressure, base.kelvin, saturated.gasConstantJkgK, lapse, depth);
    const double qBase = massShare(vapor, gas.dryKgM2);
    const double qTop = massShare(std::min(vapor, airSaturationVaporKgM2(gas, topPressure, topKelvin)), gas.dryKgM2);
    const double moistMass = (base.pressure - topPressure) / physics::Gravity;
    // A linear saturation deficit integrated over pressure thickness gives
    // the adiabatic liquid-water path. Stop at the observed near-adiabatic
    // envelope or at the available inventory, shortening the layer likewise.
    const double theoretical = 0.5 * (qBase - qTop) * moistMass;
    if (!(theoretical > 0.0)) return {};
    const double dryLiftMass = (pressure - base.pressure) / physics::Gravity;
    const double subCloudVapor = qBase * dryLiftMass;
    // Conserve the column water inventory: never fabricate sub-cloud or in-cloud vapor
    // beyond availableWaterKgM2 (even when marineBoundaryRh moistens the parcel LCL estimate).
    if (subCloudVapor >= availableWaterKgM2) return {};
    const auto layerVaporAt = [&](double p) {
        const double liq = p * p * theoretical;
        const double cloudyGas = std::max(0.0, p * moistMass - liq);
        return subCloudVapor + std::fma(0.5 * p, qTop - qBase, qBase) * cloudyGas;
    };
    const auto totalWaterAt = [&](double p) {
        return layerVaporAt(p) + p * p * theoretical;
    };

    double liquid = std::min({theoretical, NearAdiabaticPathKgM2, availableWaterKgM2});
    double portion = std::sqrt(liquid / theoretical);
    if (totalWaterAt(portion) > availableWaterKgM2) {
        double lo = 0.0, hi = portion;
        for (int step = 0; step < 52; ++step) {
            const double mid = std::midpoint(lo, hi);
            if (totalWaterAt(mid) <= availableWaterKgM2) lo = mid;
            else hi = mid;
        }
        portion = lo;
        liquid = portion * portion * theoretical;
        if (!(liquid > 0.0)) return {};
    }

    CloudColumn cloud;
    cloud.liquidKgM2 = liquid;
    cloud.liquidRadiusM = DropletRadiusM;
    cloud.topKelvin = std::fma(portion, topKelvin - base.kelvin, base.kelvin);
    cloud.topPressurePa = std::fma(portion, topPressure - base.pressure, base.pressure);
    cloud.topHeightM = lcl + portion * depth;
    cloud.dewPressurePa = base.pressure;
    cloud.dewKelvin = base.kelvin;
    cloud.liquidMeanKelvin = std::fma(2.0 / 3.0, cloud.topKelvin - base.kelvin, base.kelvin);

    // Integrate gas below the deck, then use the exact column complement
    // above. The liquid path is already part of the same airborne water.
    const double cloudyGas = std::max(0.0, portion * moistMass - liquid);
    const double vaporBelow = layerVaporAt(portion);
    const double dryBelow = dryLiftMass + cloudyGas - vaporBelow;
    const double dryAbove = std::clamp(1.0 - dryBelow / gas.dryKgM2, 0.0, 1.0);
    const double remainingVapor = availableWaterKgM2 - liquid;
    static const double nitrogen = gasPressures({}, 0.0).totalPa / physics::Gravity;
    cloud.above = {std::max(0.0, remainingVapor - vaporBelow), dryAbove * dry.carbonWeightPa / physics::Gravity,
                   dryAbove * nitrogen, dryAbove * dry.oxygenWeightPa / physics::Gravity};
    return {cloud, cover};
}

} // namespace derivean::radiation
