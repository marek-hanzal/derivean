#include "carbon/fn/CarbonChemistry.hpp"

#include "chemistry/constant/MolarMass.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/RootFind.hpp"
#include "geometry/constant/Sphere.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::carbon {
namespace {

constexpr double SurfaceAreaM2 = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
constexpr double CarbonWeightPaPerMol = chemistry::CarbonDioxideMolarKg * physics::Gravity / SurfaceAreaM2;
constexpr double WaterMolarKg = chemistry::WaterMolarKg;
constexpr double WaterTripleK = 273.16;
constexpr double WaterCriticalK = 647.096;

double co2SolubilityPerPa(double kelvin, double salinity) {
    // IAPWS G7-04 Eq. 3 and Table 2 give fugacity / infinite-dilution mole fraction,
    // in Pa. The background gas model treats partial pressure as fugacity.
    const double reduced = kelvin / WaterCriticalK;
    const double tau = 1.0 - reduced;
    const double logHenryRatio = (-8.55445 + 4.01195 * core::approx::pow(tau, 0.355)) / reduced
        + 9.52345 * core::approx::pow(reduced, -0.41) * core::approx::exp(tau);
    const double saturationPa = radiation::waterPhaseAt(kelvin, std::numeric_limits<double>::infinity()).vaporPa;
    // Weiss (1974), Eq. 12 and Table I. Apply the saline/fresh ratio, held at
    // the warm end of the 0–40 °C seawater fit for hotter water.
    const double scaled = std::min(kelvin, 313.15) / 100.0;
    const double salting = std::min(salinity, 40.0)
        * (0.023517 + scaled * (-0.023656 + scaled * 0.0047036));
    return core::approx::exp(salting - logHenryRatio) / (saturationPa * WaterMolarKg);
}

double waterIonization(double kelvin, double salinity) {
    // IAPWS R11-24, Eqs. 2–4 and Table 1 pure-water ionization product along saturation,
    // plus Millero (1995) Eq. 63 seawater-scale salinity shift (consistent with Millero et al. 2006 pK1/pK2).
    const double rho = radiation::saturatedLiquidWaterDensity(kelvin) / 1000.0;
    const double invT = 1.0 / kelvin;
    const double rho23 = core::approx::cbrt(rho * rho);
    const double z = rho * core::approx::exp(-0.702132 + invT * (8681.05 - 24145.1 * invT * rho23));
    const double hydration = core::approx::log1p(z) / std::numbers::ln10
        - z / (z + 1.0) * rho * (0.813876 - 51.4471 * invT - 0.469920 * rho);
    const double gasPK = 0.61415 + invT * (48251.33 + invT * (-67707.93 + 10102100.0 * invT));
    const double pKwPure = gasPK - 12.0 * hydration + 2.0 * core::approx::log10(WaterMolarKg);
    const double seaT = std::clamp(kelvin, 273.15, 323.15);
    const double s = std::clamp(salinity, 0.0, 50.0);
    const double lnKwShift = std::sqrt(s) * (118.67 / seaT - 5.977 + 1.0495 * core::approx::log(seaT)) - 0.01615 * s;
    const double pKw = pKwPure - lnKwShift / std::numbers::ln10;
    return core::approx::exp10(-pKw);
}

double calciteSolubility(double kelvin, double salinity) {
    // Plummer & Busenberg (1982) freshwater product up to 90 °C (363.15 K), continued smoothly
    // above 90 °C with its exact retrograde slope d(log10 Ksp)/dT (Ellis 1959) up to 300 °C
    // instead of freezing Ksp artificially at 90 °C.
    constexpr double TMaxFit = 363.15;
    const double t = std::min(kelvin, TMaxFit);
    double logFresh = -171.9065 - 0.077993 * t + 2839.319 / t + 71.595 * core::approx::log10(t);
    if (kelvin > TMaxFit) {
        const double dLogDt = -0.077993 - 2839.319 / (TMaxFit * TMaxFit) + 71.595 / (TMaxFit * std::numbers::ln10);
        logFresh += dLogDt * std::min(kelvin - TMaxFit, 210.0); // retrograde down through 300 °C
    }
    // Mucci (1983), Eq. 19 and Table 7. The correction tends to zero in fresh water.
    const double seaT = std::clamp(kelvin, 278.15, 313.15);
    const double s = std::min(salinity, 44.0);
    const double rootS = std::sqrt(s);
    const double salting = rootS * (-0.77712 + 0.0028426 * seaT + 178.34 / seaT)
        + s * (-0.07711 + 0.0041249 * rootS);
    return core::approx::exp10(logFresh + salting);
}

double hydrogenFromWaterCharge(double alkalinity, double kw) {
    // Positive root of Kw/H - H = alkalinity, using either side of the quadratic
    // according to the sign so strongly buffered and strongly acid water both resolve.
    const double half = 0.5 * alkalinity;
    const double root = core::exact::hypot(half, std::sqrt(kw));
    return half >= 0.0 ? kw / (root + half) : root - half;
}

struct AqueousCarbon {
    double gasMol;
    double dissolvedMol;
    double co2Share;
    double bicarbonateShare;
    double carbonateShare;
};

AqueousCarbon speciate(const OceanCarbonEquilibrium& ocean, double totalMol, double h) {
    // Fractions of DIC from the ratios 1 : K1/H : K1*K2/H². Scaling prevents
    // very acidic or buffered limits from forming huge reciprocal powers.
    const double scale = std::max(h, ocean.firstDissociation);
    const double co2 = h * (h / scale);
    const double bicarbonate = ocean.firstDissociation * (h / scale);
    const double carbonate = ocean.firstDissociation * (ocean.secondDissociation / scale);
    const double all = co2 + bicarbonate + carbonate;
    const double co2Share = co2 / all;

    // q is atmospheric CO2 column weight, and pCO2=q(A+q)/(B+q) for
    // the same well-mixed gas column as gasPressures. Q closes both reservoirs.
    // Multiplying Q=q+henryColumn*pCO2/co2Share by co2Share*(B+q) gives a quadratic.
    const double totalWeight = totalMol * CarbonWeightPaPerMol;
    const double a = co2Share + ocean.henryColumn;
    const double b = co2Share * (ocean.gasBackgroundMolarWeightPa - totalWeight)
        + ocean.henryColumn * ocean.gasBackgroundWeightPa;
    const double c = co2Share * ocean.gasBackgroundMolarWeightPa * totalWeight;
    const double discriminant = std::sqrt(b * b + 4.0 * a * c);
    const double gasWeight = b >= 0.0 ? 2.0 * c / (discriminant + b) : (discriminant - b) / (2.0 * a);
    const double gasMol = gasWeight / CarbonWeightPaPerMol;
    if (gasMol <= totalMol * 0.5)
        return {gasMol, totalMol - gasMol, co2Share, bicarbonate / all, carbonate / all};

    // Resolve the smaller reservoir directly even when it is a trace.
    const double partialPa = gasWeight * (ocean.gasBackgroundWeightPa + gasWeight)
        / (ocean.gasBackgroundMolarWeightPa + gasWeight);
    const double dissolvedMol = partialPa * (ocean.henryColumn / co2Share) / CarbonWeightPaPerMol;
    return {totalMol - dissolvedMol, dissolvedMol, co2Share, bicarbonate / all, carbonate / all};
}

} // namespace

OceanCarbonEquilibrium oceanCarbonEquilibrium(double waterKg, double kelvin, double salinityKgM3,
                                             double oxygenWeightPa, double vaporKgM2) {
    if (waterKg <= 0.0 || kelvin >= WaterCriticalK) return {};
    const double t = std::max(kelvin, WaterTripleK);
    const double massRatio = std::max(0.0, salinityKgM3) / physics::LiquidEquivalentDensity;
    const double solutionKg = waterKg * (1.0 + massRatio);
    const double s = 1000.0 * (massRatio / (1.0 + massRatio)); // g salt / kg solution
    const double bgWeight = radiation::gasPressures({0.0, oxygenWeightPa}, vaporKgM2).totalPa;
    const double equalWeightPartial = radiation::gasPressures({bgWeight, oxygenWeightPa}, vaporKgM2).carbonPa;
    // At q=A (the background column weight), pCO2=2*A²/(B+A).
    const double bgMolarWeight = bgWeight * (2.0 * bgWeight / equalWeightPartial - 1.0);

    // Plummer & Busenberg (1982), the pure-water K1 and K2 fit through 250 °C.
    const double freshT = std::min(t, 523.15);
    const double logT = core::approx::log10(freshT);
    const double invT = 1.0 / freshT;
    const double logFresh1 = -356.3094 - 0.06091964 * freshT + 126.8339 * logT
        + invT * (21834.37 - 1684915.0 * invT);
    const double logFresh2 = -107.8871 - 0.03252849 * freshT + 38.92561 * logT
        + invT * (5151.79 - 563713.9 * invT);
    // Millero et al. (2006), abstract and Eqs. 14–17 give the seawater shift in pK
    // over 0–50 °C and salinity 1–50 (joining the pure-water limit continuously; pK2
    // uses the abstract/PyCO2SYS coefficients giving pK2 = 8.9628 at 25 °C, S = 35,
    // matching the published check value 8.9636 rather than the misprinted Table 5 row).
    const double seaT = std::min(t, 323.15);
    const double seaS = std::min(s, 50.0);
    const double rootS = std::sqrt(seaS);
    const double seaLogT = core::approx::log(seaT);
    const double pKShift1 = rootS * (13.4191 - 530.1228 / seaT - 2.06950 * seaLogT)
        + seaS * (0.0331 - 6.103 / seaT - 5.33e-5 * seaS);
    const double pKShift2 = rootS * (21.0894 - 772.483 / seaT - 3.3336 * seaLogT)
        + seaS * (0.1248 - 20.051 / seaT - 0.0003687 * seaS);
    return {solutionKg, bgWeight, bgMolarWeight, co2SolubilityPerPa(t, s) * solutionKg * CarbonWeightPaPerMol,
            core::approx::exp10(logFresh1 - pKShift1), core::approx::exp10(logFresh2 - pKShift2),
            waterIonization(t, s), calciteSolubility(t, s)};
}

CarbonSolution equilibrateOceanCarbon(const OceanCarbonEquilibrium& ocean, double carbonMol,
                                      double alkalinityEq, double calciumMol) {
    const double totalMol = std::max(0.0, carbonMol);
    if (ocean.solutionKg <= 0.0) return {totalMol};
    const double alk = alkalinityEq / ocean.solutionKg;
    const double kw = ocean.waterIonization;
    const double waterH = hydrogenFromWaterCharge(alk, kw);
    if (totalMol == 0.0 || ocean.henryColumn == 0.0)
        return {totalMol, 0.0, -core::approx::log10(waterH), 0.0};

    // For every H the fixed carbon balance gives the DIC. Its contribution to
    // alkalinity grows monotonically with pH and lies between zero and 2*C.
    const double highH = hydrogenFromWaterCharge(alk - 2.0 * (totalMol / ocean.solutionKg), kw);
    const double lowH = waterH;
    double h = lowH;
    if (lowH < highH) {
        const auto residual = [&](double logH) {
            const double hv = core::approx::exp(logH);
            const auto c = speciate(ocean, totalMol, hv);
            const double charge = (c.dissolvedMol / ocean.solutionKg)
                * (c.bicarbonateShare + 2.0 * c.carbonateShare);
            return charge + kw / hv - hv - alk;
        };
        const double lo = core::approx::log(lowH);
        const double hi = core::approx::log(highH);
        h = core::approx::exp(core::illinoisRoot(lo, hi, residual(lo), residual(hi), residual, 48, 1.0e-12));
    }
    const auto carbon = speciate(ocean, totalMol, h);
    const double carbonate = (carbon.dissolvedMol / ocean.solutionKg) * carbon.carbonateShare;
    const double calcium = std::max(0.0, calciumMol) / ocean.solutionKg;
    return {carbon.gasMol, carbon.dissolvedMol, -core::approx::log10(h),
            calcium * carbonate / ocean.calciteSolubility, carbon.dissolvedMol * carbon.co2Share};
}

CarbonSolution equilibrateOceanCarbon(double carbonMol, double alkalinityEq, double calciumMol,
                                      double waterKg, double kelvin, double salinityKgM3,
                                      double oxygenWeightPa, double vaporKgM2) {
    const auto ocean = oceanCarbonEquilibrium(waterKg, kelvin, salinityKgM3, oxygenWeightPa, vaporKgM2);
    return equilibrateOceanCarbon(ocean, carbonMol, alkalinityEq, calciumMol);
}

CarbonSolution speciateOceanCarbon(const OceanCarbonEquilibrium& ocean, double dissolvedMol,
                                   double alkalinityEq, double calciumMol, double atmosphereMol) {
    const double atmMol = std::max(0.0, atmosphereMol);
    const double dicMol = std::max(0.0, dissolvedMol);
    if (ocean.solutionKg <= 0.0) return {atmMol, 0.0, 0.0, 0.0, 0.0};
    const double alk = alkalinityEq / ocean.solutionKg;
    const double dic = dicMol / ocean.solutionKg;
    const double kw = ocean.waterIonization;
    const double lowH = hydrogenFromWaterCharge(alk, kw);
    if (!(dic > 0.0)) return {atmMol, 0.0, -core::approx::log10(lowH), 0.0, 0.0};
    const double highH = hydrogenFromWaterCharge(alk - 2.0 * dic, kw);
    const auto sharesAt = [&](double hv) {
        const double scale = std::max(hv, ocean.firstDissociation);
        const double co2 = hv * (hv / scale);
        const double bicarb = ocean.firstDissociation * (hv / scale);
        const double carb = ocean.firstDissociation * (ocean.secondDissociation / scale);
        const double all = co2 + bicarb + carb;
        return std::array{co2 / all, bicarb / all, carb / all};
    };
    double h = lowH;
    if (lowH < highH) {
        const auto residual = [&](double logH) {
            const double hv = core::approx::exp(logH);
            const auto [s0, s1, s2] = sharesAt(hv);
            return dic * (s1 + 2.0 * s2) + kw / hv - hv - alk;
        };
        const double lo = core::approx::log(lowH);
        const double hi = core::approx::log(highH);
        h = core::approx::exp(core::illinoisRoot(lo, hi, residual(lo), residual(hi), residual, 48, 1.0e-12));
    }
    const auto [co2Share, bicarbShare, carbShare] = sharesAt(h);
    (void)bicarbShare;
    const double calcium = std::max(0.0, calciumMol) / ocean.solutionKg;
    return {atmMol, dicMol, -core::approx::log10(h),
            calcium * (dic * carbShare) / ocean.calciteSolubility, dicMol * co2Share};
}

} // namespace derivean::carbon
