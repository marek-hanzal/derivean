#include "radiation/fn/CloudColumn.hpp"

#include "core/fn/Exact.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::radiation::detail {
namespace {

constexpr double PressureStepFactor = 0.8824969025845954; // exp(-CloudLogPressureStep)

double extinction(const CloudLayer& layer) {
    // Ackerman & Marley (2001) Eq. 16, extinction efficiency 2 for geometric scatterers.
    return 1.5 * (layer.liquid / (physics::LiquidEquivalentDensity * CloudLiquidRadiusM)
                + layer.ice / (CloudIceDensityKgM3 * CloudIceRadiusM));
}

} // namespace

CloudAirSample cloudAirAt(const AirColumnGas& gas, CloudLevel level, double waterRatio) {
    const double water = waterRatio * gas.dryKgM2;
    auto point = airPointThermodynamics(gas, level.pressure, level.kelvin, water);
    if (point.saturationVaporKgM2 < water)
        point = airPointThermodynamics(gas, level.pressure, level.kelvin, point.saturationVaporKgM2);
    return {point, point.saturationVaporKgM2 / gas.dryKgM2};
}

double cloudAscent(const AirPointThermodynamics& air, bool saturated) {
    // d ln(T) / d ln(p) from hydrostatic balance and the actual gas lapse.
    const double lapse = saturated ? air.pseudoadiabatKelvinPerM : air.dryLapseKelvinPerM;
    return lapse * air.gasConstantJkgK / physics::Gravity;
}

CloudLevel cloudHigher(CloudLevel from, const AirPointThermodynamics& air, double& width, double slope, double skinK) {
    double kelvin = from.kelvin * core::exact::exp(-width * slope);
    if (kelvin < skinK) {
        width = core::exact::log(from.kelvin / skinK) / slope;
        kelvin = skinK;
    }
    const double height = from.height + width * (air.gasConstantJkgK / physics::Gravity) * std::midpoint(from.kelvin, kelvin);
    const double pressureFactor = width == CloudLogPressureStep ? PressureStepFactor : core::exact::exp(-width);
    return {from.pressure * pressureFactor, kelvin, height};
}

CloudLayer cloudLayerAt(CloudLevel low, CloudLevel high, double vapor, double cloud, double iceFraction) {
    const double dry = ((low.pressure - high.pressure) / physics::Gravity) / (1.0 + vapor + cloud);
    return {low, high, dry, dry * vapor, dry * cloud * (1.0 - iceFraction), dry * cloud * iceFraction};
}

double cloudWetBoundaryVaporPa(DryGasColumn dry, double availableWaterKgM2, double saturationPa, double wetShare) {
    const auto bulk = gasPressures(dry, availableWaterKgM2);
    if (!(wetShare > 0.0 && saturationPa > 0.0 && saturationPa < bulk.totalPa)) return bulk.vaporPa;
    const double share = std::min(wetShare, 1.0);
    return std::fma(share, saturationPa - bulk.vaporPa, bulk.vaporPa);
}

bool advanceDryCloudStep(const AirColumnGas& gas, double totalWater, double skinKelvin,
                         CloudLevel& level, CloudAirSample& low, double& width,
                         CloudLayer* layers, int& count) {
    double half = 0.5 * width;
    const auto middle = cloudHigher(level, low.air, half, cloudAscent(low.air, false), skinKelvin);
    const auto dryAir = airPointThermodynamics(gas, middle.pressure, middle.kelvin, totalWater * gas.dryKgM2);
    const double slope = cloudAscent(dryAir, false);
    double drySpan = width;
    const auto upper = cloudHigher(level, dryAir, drySpan, slope, skinKelvin);
    const double saturation = airSaturationVaporKgM2(gas, upper.pressure, upper.kelvin) / gas.dryKgM2;
    if (totalWater <= saturation) {
        layers[count++] = cloudLayerAt(level, upper, totalWater);
        level = upper;
        return true;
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
        const auto trial = cloudHigher(level, dryAir, trialSpan, slope, skinKelvin);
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
    const auto base = cloudHigher(level, dryAir, dryPart, slope, skinKelvin);
    layers[count++] = cloudLayerAt(level, base, totalWater);
    level = base;
    width -= dryPart;
    low = cloudAirAt(gas, level, totalWater);
    return false;
}

bool finalizeCloudTopOptics(const AirColumnGas& gas, DryGasColumn dry, double availableWaterKgM2,
                            double totalWater, CloudLevel topLevel, std::span<const CloudLayer> layers,
                            CloudColumn& cloud) {
    // Above the convective cold trap the residual atmosphere retains its gas
    // mix. Weight the optical height by the same extinction as the local mass.
    const double trappedRatio = std::min(totalWater, airSaturationVaporKgM2(gas, topLevel.pressure, topLevel.kelvin) / gas.dryKgM2);
    double dryAbove = (topLevel.pressure / physics::Gravity) / (1.0 + trappedRatio);
    double vaporAbove = dryAbove * trappedRatio;
    double transmission = 1.0, weightSum = 0.0, dryMoment = 0.0, vaporMoment = 0.0;
    for (int i = int(layers.size()) - 1; i >= 0; --i) {
        const auto& layer = layers[size_t(i)];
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
    if (weightSum == 0.0) return false;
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
    return true;
}

} // namespace derivean::radiation::detail
