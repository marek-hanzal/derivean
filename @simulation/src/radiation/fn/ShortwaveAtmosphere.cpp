#include "radiation/fn/ShortwaveAtmosphere.hpp"

#include "core/fn/Exact.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>

namespace derivean::radiation {
namespace {

// Clear-sky spectral transport from Dayspring/48 (Nicholls & Soucasse 2025;
// Heng et al. 2014; Amundsen et al. 2017; Sneep & Ubachs 2005; Graham et al. 2022)
// reduced to one passive layer matching black and white ground limits. See credits/atmosphere.md.
#include "../../../assets/climate/shortwave-dayspring.inc"

constexpr std::array AxisCount{Temperatures.size(), WaterWeightPa.size(), CarbonWeightPa.size(),
                               DryWeightPa.size(), OxygenShare.size()};
static_assert(std::size(ColumnOptics) == AxisCount[0] * AxisCount[1] * AxisCount[2] * AxisCount[3] * AxisCount[4]);

struct Interval {
    std::size_t lower;
    std::array<double, 2> weight;
};

template<std::size_t Count>
Interval intervalAt(const std::array<double, Count>& axis, double value, bool logPressure = false) {
    const double query = std::clamp(value, axis.front(), axis.back());
    const auto upper = std::upper_bound(axis.begin() + 1, axis.end() - 1, query);
    const std::size_t lower = std::size_t(upper - axis.begin() - 1);
    const double lo = axis[lower];
    const double hi = axis[lower + 1];
    const double fraction = logPressure && lo > 0.0
        ? core::exact::log(query / lo) / core::exact::log(hi / lo)
        : (query - lo) / (hi - lo);
    return {lower, {1.0 - fraction, fraction}};
}

} // namespace

double ShortwaveOptics::reflected(double groundAlbedo) const {
    const double albedo = std::clamp(groundAlbedo, 0.0, 1.0);
    const double reflectedLoss = albedo * bottomLoss;
    // 1 - R_bottom * albedo written without subtracting nearly equal terms.
    const double denominator = (1.0 - albedo) + reflectedLoss;
    return blackReflectance + (denominator > 0.0 ? whiteSurfaceReturn * (reflectedLoss / denominator) : 0.0);
}

double ShortwaveOptics::groundAbsorbed(double groundAlbedo) const {
    const double albedo = std::clamp(groundAlbedo, 0.0, 1.0);
    const double absorbed = 1.0 - albedo;
    const double denominator = absorbed + albedo * bottomLoss;
    return denominator > 0.0 ? blackGroundTransmission * (absorbed / denominator) : 0.0;
}

ShortwaveOptics shortwaveAtmosphere(ShortwaveGasColumn gas, double surfaceKelvin) {
    const double waterWeight = physics::Gravity * std::max(0.0, gas.waterKgM2);
    const double carbonWeight = physics::Gravity * std::max(0.0, gas.carbonDioxideKgM2);
    const double nitrogen = std::max(0.0, gas.nitrogenKgM2);
    const double oxygen = std::max(0.0, gas.oxygenKgM2);
    const double dryMass = nitrogen + oxygen;
    if (!std::isfinite(waterWeight + carbonWeight + dryMass + surfaceKelvin)) return {};
    if (waterWeight == 0.0 && carbonWeight == 0.0 && dryMass == 0.0) return {};

    // Pressure axes use the weight of each component column. Including the
    // zero nodes gives a continuous vacuum limit without a logarithm at zero.
    const std::array intervals{
        intervalAt(Temperatures, std::max(0.0, surfaceKelvin)),
        intervalAt(WaterWeightPa, waterWeight, true),
        intervalAt(CarbonWeightPa, carbonWeight, true),
        intervalAt(DryWeightPa, physics::Gravity * dryMass, true),
        intervalAt(OxygenShare, dryMass > 0.0 ? oxygen / dryMass : 0.0),
    };
    std::array<double, 4> optics{};
    for (std::size_t corner = 0; corner < (1u << intervals.size()); ++corner) {
        double weight = 1.0;
        std::size_t index = 0;
        for (std::size_t axis = 0; axis < intervals.size(); ++axis) {
            const std::size_t upper = (corner >> axis) & 1u;
            const auto& interval = intervals[axis];
            weight *= interval.weight[upper];
            index = index * AxisCount[axis] + interval.lower + upper;
        }
        if (weight == 0.0) continue;
        for (std::size_t field = 0; field < optics.size(); ++field)
            optics[field] += weight * ColumnOptics[index][field];
    }

    // The passive-layer inequalities survive interpolation. Guard endpoint
    // roundoff from separately stored binary32 coefficients.
    const double blackReflectance = std::clamp(optics[0], 0.0, 1.0);
    const double blackTransmission = std::clamp(optics[1], 0.0, 1.0 - blackReflectance);
    return {blackReflectance, blackTransmission, std::clamp(optics[2], 0.0, blackTransmission),
            std::clamp(optics[3], blackTransmission, 1.0)};
}

} // namespace derivean::radiation
