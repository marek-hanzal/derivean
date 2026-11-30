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

    // Cache the common constant wedge pressure curve and water saturation to
    // avoid recomputing cbrt and pow on every arc cell.
    constexpr double DefaultWedgePressurePa = 3300.0 * 9.81 * 55'000.0;
    static const PeridotiteMeltingCurve defaultCurve = dryPeridotiteCurve(DefaultWedgePressurePa);
    static const double defaultSaturation = 12.0 * exact::pow(DefaultWedgePressurePa * 1e-9, 0.60)
                                          + DefaultWedgePressurePa * 1e-9;

    const bool useDefault = (pressurePa == DefaultWedgePressurePa);
    const double pressureGPa = pressurePa * 1e-9;
    const PeridotiteMeltingCurve curve = useDefault ? defaultCurve : dryPeridotiteCurve(pressurePa);
    if (!(curve.solidus > 0.0 && curve.cpxOut > curve.solidus && curve.liquidus > curve.cpxOut)) return 0.0;
    const double dry = equilibriumPeridotiteMeltFraction(curve, kelvin);
    if (dry >= 1.0) return 0.0;

    constexpr double WaterPartition = 0.01;
    const double bulkWtPercent = 100.0 * std::min(1.0, bulkWaterMassFraction);
    const double saturation = useDefault ? defaultSaturation : (12.0 * exact::pow(pressureGPa, 0.60) + pressureGPa);
    const auto predictedMelt = [&](double melt) {
        const double water = std::min(saturation, bulkWtPercent / (WaterPartition + (1.0 - WaterPartition) * melt));
        const double shift = 43.0 * std::sqrt(water * std::sqrt(water));
        return equilibriumPeridotiteMeltFraction(curve, kelvin + shift);
    };

    double hi = predictedMelt(dry);
    if (hi <= dry) return 0.0;
    double lo = predictedMelt(hi);
    if (lo == hi) return hi - dry;
    // Safeguarded Illinois-bisection on f(m) = predictedMelt(m) - m (strictly decreasing).
    double fLo = predictedMelt(lo) - lo;
    double fHi = predictedMelt(hi) - hi;
    if (fLo <= 0.0) return lo - dry;
    if (fHi >= 0.0) return hi - dry;
    int stagnant = 0, lastSide = 0;
    for (int i = 0; i < 24 && hi - lo > 1.0e-8; ++i) {
        double mid;
        const double denom = fLo - fHi;
        if (stagnant < 2 && denom > 0.0) {
            const double sec = lo + (hi - lo) * (fLo / denom);
            const double margin = 1.0e-3 * (hi - lo);
            mid = (sec > lo + margin && sec < hi - margin) ? sec : std::midpoint(lo, hi);
        } else {
            mid = std::midpoint(lo, hi);
            stagnant = 0;
        }
        const double fMid = predictedMelt(mid) - mid;
        if (fMid == 0.0) return mid - dry;
        const double prev = hi - lo;
        if (fMid > 0.0) {
            lo = mid; fLo = fMid;
            if (lastSide == 1) fHi *= 0.5;
            lastSide = 1;
        } else {
            hi = mid; fHi = fMid;
            if (lastSide == -1) fLo *= 0.5;
            lastSide = -1;
        }
        if ((hi - lo) > 0.5 * prev) ++stagnant;
        else stagnant = 0;
    }
    return std::midpoint(lo, hi) - dry;
}

} // namespace derivean::sim
