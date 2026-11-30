#include "sphere/fn/ArcPetrology.hpp"

#include "core/fn/Exact.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::sim {

double equilibriumPeridotiteMeltFraction(const PeridotiteMeltingCurve& curve, double kelvin) {
    if (kelvin <= curve.cpxOut) {
        const double relativeTemperature = std::max(0.0, (kelvin - curve.solidus) / curve.lherzoliteSpan);
        return relativeTemperature * std::sqrt(relativeTemperature);
    }
    const double relativeTemperature = std::min(1.0, (kelvin - curve.cpxOut) / (curve.liquidus - curve.cpxOut));
    return curve.cpxOutFraction + (1.0 - curve.cpxOutFraction) * relativeTemperature * std::sqrt(relativeTemperature);
}

PeridotiteMeltingCurve dryPeridotiteCurve(double pressurePa) {
    // Katz et al. (2003), Eqs. 1–10 and Table 2, credits/planet.md.
    // Fig. 2 uses 15 mass percent clinopyroxene. The pressure fit omits
    // the change in its melting reaction above about 3.5 GPa.
    constexpr double ModalCpx = 0.15;
    constexpr double CelsiusZero = 273.15;
    const double p = pressurePa * 1e-9;
    const double solidus = CelsiusZero + 1085.7 + p * (132.9 - 5.1 * p);
    const double lherzolite = CelsiusZero + 1475.0 + p * (80.0 - 3.2 * p);
    const double liquidus = CelsiusZero + 1780.0 + p * (45.0 - 2.0 * p);
    const double cpxOutFraction = ModalCpx / (0.50 + 0.08 * p);
    const double cpxOut = solidus + (lherzolite - solidus) * exact::cbrt(cpxOutFraction * cpxOutFraction);
    return {solidus, lherzolite - solidus, cpxOut, liquidus, cpxOutFraction};
}

double hydrousMantleMeltEnhancement(double pressurePa, double kelvin, double bulkWaterMassFraction) {
    if (!(pressurePa > 0.0 && kelvin > 0.0 && bulkWaterMassFraction > 0.0)
        || !std::isfinite(pressurePa) || !std::isfinite(kelvin) || !std::isfinite(bulkWaterMassFraction))
        return 0.0;

    const double pressureGPa = pressurePa * 1e-9;
    const auto curve = dryPeridotiteCurve(pressurePa);
    if (!(curve.solidus > 0.0 && curve.cpxOut > curve.solidus && curve.liquidus > curve.cpxOut)) return 0.0;
    const double dry = equilibriumPeridotiteMeltFraction(curve, kelvin);
    if (dry >= 1.0) return 0.0;

    // Eqs. 11–19 shift the entire temperature curve by the same amount.
    // Water partitions into melt and the shift saturates at the dissolved
    // concentration limit. The fit above 2 GPa is indirectly constrained.
    constexpr double WaterPartition = 0.01;
    const double bulkWtPercent = 100.0 * std::min(1.0, bulkWaterMassFraction);
    const double saturation = 12.0 * exact::pow(pressureGPa, 0.60) + pressureGPa;
    const auto predictedMelt = [&](double melt) {
        const double water = std::min(saturation, bulkWtPercent / (WaterPartition + (1.0 - WaterPartition) * melt));
        const double shift = 43.0 * std::sqrt(water * std::sqrt(water));
        return equilibriumPeridotiteMeltFraction(curve, kelvin + shift);
    };

    // As the melt fraction rises, the same water is diluted and predicted
    // melting falls. Its intersection with the actual fraction is unique.
    double hi = predictedMelt(dry);
    if (hi <= dry) return 0.0;
    double lo = predictedMelt(hi);
    if (lo == hi) return hi - dry;

    for (int i = 0; i < 24; ++i) {
        const double middle = std::midpoint(lo, hi);
        if (predictedMelt(middle) > middle) lo = middle;
        else hi = middle;
    }
    return std::midpoint(lo, hi) - dry;
}

} // namespace derivean::sim
