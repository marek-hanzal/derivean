#include "sphere/fn/ArcPetrology.hpp"

#include "core/fn/Exact.hpp"
#include "core/fn/RootFind.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Earth.hpp"
#include "sphere/fn/PlanetHeat.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::sim {

double hydrousPeridotiteWaterSatWtPercent(double pressurePa) {
    const double pSatGPa = std::min(3.0, std::max(0.0, pressurePa) * 1e-9);
    return 12.0 * core::exact::pow(pSatGPa, 0.60) + pSatGPa;
}

double hydrousPeridotiteSolidusShiftK(double meltWaterWtPercent) {
    if (!(meltWaterWtPercent > 0.0)) return 0.0;
    return 43.0 * std::sqrt(meltWaterWtPercent * std::sqrt(meltWaterWtPercent));
}

double equilibriumPeridotiteMeltFraction(const PeridotiteMeltingCurve& curve, double kelvin) {
    if (kelvin <= curve.cpxOut) {
        const double relativeTemperature = std::max(0.0, (kelvin - curve.solidus) / curve.lherzoliteSpan);
        return relativeTemperature * std::sqrt(relativeTemperature);
    }
    const double relativeTemperature = std::min(1.0, (kelvin - curve.cpxOut) / (curve.liquidus - curve.cpxOut));
    return curve.cpxOutFraction + (1.0 - curve.cpxOutFraction) * relativeTemperature * std::sqrt(relativeTemperature);
}

PeridotiteMeltingCurve dryPeridotiteCurve(double pressurePa) {
    // Katz et al. (2003), Eqs. 1–10 and Table 2, credits/planet.md up to 3.5 GPa;
    // C1-smooth rational continuation above 3.5 GPa calibrated to KLB-1 high-pressure
    // peridotite experiments to >= 10 GPa (Herzberg et al. 2000; Hirschmann 2000).
    constexpr double ModalCpx = 0.15;
    constexpr double CelsiusZero = 273.15;
    constexpr double JoinGPa = 3.5;
    const double p = pressurePa * 1e-9;
    double solidus, lherzolite, liquidus;
    if (p <= JoinGPa) {
        solidus = CelsiusZero + 1085.7 + p * (132.9 - 5.1 * p);
        lherzolite = CelsiusZero + 1475.0 + p * (80.0 - 3.2 * p);
        liquidus = CelsiusZero + 1780.0 + p * (45.0 - 2.0 * p);
    } else {
        const double dp = p - JoinGPa;
        constexpr double solJoin = CelsiusZero + 1085.7 + JoinGPa * (132.9 - 5.1 * JoinGPa);
        constexpr double solSlope = 132.9 - 10.2 * JoinGPa;
        solidus = solJoin + solSlope * dp / (1.0 + 0.11 * dp);

        constexpr double lhzJoin = CelsiusZero + 1475.0 + JoinGPa * (80.0 - 3.2 * JoinGPa);
        constexpr double lhzSlope = 80.0 - 6.4 * JoinGPa;
        lherzolite = std::max(solidus + 80.0, lhzJoin + lhzSlope * dp / (1.0 + 0.08 * dp));

        constexpr double liqJoin = CelsiusZero + 1780.0 + JoinGPa * (45.0 - 2.0 * JoinGPa);
        constexpr double liqSlope = 45.0 - 4.0 * JoinGPa;
        liquidus = std::max(lherzolite + 80.0, liqJoin + liqSlope * dp / (1.0 + 0.04 * dp));
    }
    const double cpxOutFraction = ModalCpx / (0.50 + 0.08 * p);
    const double cpxOut = solidus + (lherzolite - solidus) * core::exact::cbrt(cpxOutFraction * cpxOutFraction);
    return {solidus, lherzolite - solidus, cpxOut, liquidus, cpxOutFraction};
}

double peridotiteDepletionShiftK(double basaltFraction) {
    // Nielsen & Hopper (2004), §2.3 and Table 1, credits/planet.md.
    // On the fixed mantle carrier, missing basalt estimates the extracted
    // mass share D. A perfectly compatible element is enriched by X=1/(1-D).
    constexpr double SolidusDerivativeK = 440.0;
    const double extracted = std::clamp(PrimordialBasaltFraction - basaltFraction, 0.0, PrimordialBasaltFraction);
    return SolidusDerivativeK * extracted / (1.0 - extracted);
}

HydrousMantleMelt hydrousMantleMelting(double pressurePa, double kelvin, double bulkWaterMassFraction,
                                       double basaltFraction) {
    if (!(pressurePa > 0.0 && kelvin > 0.0 && basaltFraction > 0.0)
        || !std::isfinite(pressurePa) || !std::isfinite(kelvin) || !std::isfinite(bulkWaterMassFraction)
        || !std::isfinite(basaltFraction))
        return {};

    // Cache the common constant wedge pressure curve and water saturation to
    // avoid recomputing cbrt and pow on every arc cell.
    constexpr double DefaultWedgePressurePa = mantle::MantleDensity * physics::Gravity * ArcSourceDepthM;
    static const PeridotiteMeltingCurve defaultCurve = dryPeridotiteCurve(DefaultWedgePressurePa);
    static const double defaultSaturation = hydrousPeridotiteWaterSatWtPercent(DefaultWedgePressurePa);

    const bool useDefault = (pressurePa == DefaultWedgePressurePa);
    const PeridotiteMeltingCurve curve = useDefault ? defaultCurve : dryPeridotiteCurve(pressurePa);
    if (!(curve.solidus > 0.0 && curve.cpxOut > curve.solidus && curve.liquidus > curve.cpxOut)) return {};
    // Xie & Tackley (2004), §2.3.1, credits/planet.md: scale remaining fertility cap
    // smoothly to zero as extractable basalt is depleted, and shift the solidus by
    // peridotiteDepletionShiftK (Nielsen & Hopper 2004).
    const double capacity = std::min(1.0, basaltFraction / PrimordialBasaltFraction);
    const double phaseKelvin = kelvin - peridotiteDepletionShiftK(basaltFraction);
    const double dry = std::min(capacity, equilibriumPeridotiteMeltFraction(curve, phaseKelvin));
    if (dry >= capacity || !(bulkWaterMassFraction > 0.0)) return {dry, dry};

    const double bulkWtPercent = 100.0 * std::min(1.0, bulkWaterMassFraction);
    const double saturation = useDefault ? defaultSaturation : hydrousPeridotiteWaterSatWtPercent(pressurePa);
    const auto predictedMelt = [&](double melt) {
        const double water = std::min(saturation, bulkWtPercent / (PeridotiteWaterPartition + (1.0 - PeridotiteWaterPartition) * melt));
        const double shift = hydrousPeridotiteSolidusShiftK(water);
        return std::min(capacity, equilibriumPeridotiteMeltFraction(curve, phaseKelvin + shift));
    };

    double hi = predictedMelt(dry);
    if (hi <= dry) return {dry, dry};
    double lo = predictedMelt(hi);
    if (lo == hi) return {dry, hi};
    // Safeguarded Illinois-bisection on f(m) = predictedMelt(m) - m (strictly decreasing).
    const auto residual = [&](double melt) { return predictedMelt(melt) - melt; };
    return {dry, core::illinoisRoot(lo, hi, residual(lo), residual(hi), residual, 24, 1.0e-8)};
}

double hydrousMantleMeltEnhancement(double pressurePa, double kelvin, double bulkWaterMassFraction,
                                    double basaltFraction) {
    if (!(bulkWaterMassFraction > 0.0)) return 0.0;
    const auto melt = hydrousMantleMelting(pressurePa, kelvin, bulkWaterMassFraction, basaltFraction);
    return std::max(0.0, melt.wet - melt.dry);
}

} // namespace derivean::sim
