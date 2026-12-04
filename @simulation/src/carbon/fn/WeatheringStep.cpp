#include "carbon/fn/CarbonWeathering.hpp"
#include "carbon/fn/WeatheringInternal.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "physics/constant/Codata.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::carbon {
namespace {

// Krissansen-Totton et al. (2018), Tables S1–S2, credits/view.md.
constexpr double ReferenceCarbonPa = 28.0;
constexpr double ContinentalCarbonExponent = 0.30;
constexpr double SeaPorePHExponent = 0.25;
constexpr double ReferenceOceanPH = 8.2;
constexpr double MarineDissolution = 0.45e12; // mol/yr, modern basalt dissolution
constexpr double LandDissolution = 8.0e12 - MarineDissolution; // modern steady balance with outgassing

// Rate-based Foley (2015) Eq. 11 supply/kinetic limit (mol/(m² yr)):
// completely invariant to step size dtYears (eliminating the 7-40x static-column substep bug).
double weatheredRateMolM2Yr(double supplyRate, double kineticRate) {
    if (supplyRate <= 0.0 || kineticRate <= 0.0) return 0.0;
    return supplyRate * -core::approx::expm1(-kineticRate / supplyRate);
}

} // namespace

CarbonWeatheringStep stepCarbonWeathering(const CarbonWeatheringCache& cache, double reactiveSeafloorCaMol,
                                          double carbonPa, double oceanPH,
                                          double dtYears, double tempDriftK) {
    CarbonWeatheringStep out;
    const double cap = std::max(0.0, cache.marineReactiveCapacityMol);
    const double r0 = std::clamp(reactiveSeafloorCaMol, 0.0, cap);
    out.nextReactiveSeafloorCaMol = r0;
    if (!cache.valid || !(dtYears > 0.0) || !std::isfinite(dtYears)) return out;

    const double tempScale = (tempDriftK != 0.0 && std::isfinite(tempDriftK))
        ? core::approx::exp(std::clamp(tempDriftK / ContinentalTemperatureScale, -4.0, 4.0)) : 1.0;
    const double landRate = std::isfinite(carbonPa) ? cache.landShare * LandDissolution / WeatheringReferenceLandArea
        * core::approx::pow(std::max(0.0, carbonPa) / ReferenceCarbonPa, ContinentalCarbonExponent) * tempScale : 0.0;
    if (landRate > 0.0 && !cache.landCells.empty()) {
        for (const auto& c : cache.landCells)
            out.landMol += c.areaSolid * weatheredRateMolM2Yr(c.supplyRate, landRate * c.kineticBase) * dtYears;
    }

    if (!(cap > 0.0)) return out;
    // Propagate Arrhenius temperature drift to seafloor basalt dissolution across multi-substep solves
    // (Coogan & Dosso 2015; Krissansen-Totton et al. 2018: Ea = 80 kJ/mol, T_pore,ref = 284.5 K).
    constexpr double SeafloorEaOverR = 80'000.0 / physics::MolarGasConstant;
    constexpr double RefPoreK = 284.5;
    const double poreT = std::clamp(RefPoreK + 0.85 * tempDriftK, 250.0, 500.0);
    const double marineTempScale = (tempDriftK != 0.0 && std::isfinite(tempDriftK))
        ? core::approx::exp(std::clamp(SeafloorEaOverR * (1.0 / RefPoreK - 1.0 / poreT), -6.0, 6.0)) : 1.0;
    const double marineRate = std::isfinite(oceanPH) ? MarineDissolution / WeatheringReferenceOceanArea
        * core::approx::exp10(SeaPorePHExponent * (ReferenceOceanPH - oceanPH)) * marineTempScale : 0.0;
    const double kKin = std::max(0.0, marineRate * cache.marineBaseTotal);
    const double supply = std::max(0.0, cache.marineRidgeSupplyMolYr);

    // Analytical integration of dR/dt = supply - (kKin / cap) * R on [0, dtYears]
    // bounded by 0 <= R <= cap (Coogan & Gillis 2013; Krissansen-Totton et al. 2018):
    // fresh seafloor basalt continues drawing down CO₂ at physical Arrhenius/pH rate kKin
    // when ridge spreading pauses (supply == 0), saturating smoothly as R -> 0.
    if (!(kKin > 0.0)) {
        const double nextR = std::min(cap, r0 + supply * dtYears);
        out.marineReplenishedMol = std::max(0.0, nextR - r0);
        out.nextReactiveSeafloorCaMol = nextR;
        return out;
    }

    const double alpha = kKin / cap; // 1/yr
    const auto integrateUnbounded = [&](double dur) -> std::pair<double, double> {
        const double x = alpha * dur;
        const double oneMinusExp = -core::exact::expm1(-x);
        const double expNegX = core::exact::exp(-x);
        // phi(x) = 1 - (1 - e^-x)/x >= 0, psi(x) = (1 - e^-x)/x in (0, 1], cancellation-free for small x.
        const double phi = (x < 1.0e-4)
            ? x * (0.5 - x * ((1.0 / 6.0) - x * ((1.0 / 24.0) - x * (1.0 / 120.0))))
            : std::max(0.0, 1.0 - oneMinusExp / x);
        const double psi = std::clamp(1.0 - phi, 0.0, 1.0);
        const double nextR = std::clamp(r0 * expNegX + supply * dur * psi, 0.0, cap);
        const double weathered = std::max(0.0, r0 * oneMinusExp + supply * dur * phi);
        return {weathered, nextR};
    };

    if (supply <= kKin) {
        const auto [weathered, nextR] = integrateUnbounded(dtYears);
        out.marineMol = weathered;
        out.nextReactiveSeafloorCaMol = nextR;
        out.marineReplenishedMol = std::max(0.0, nextR - r0 + weathered);
    } else {
        const double ratio = (kKin * (1.0 - r0 / cap)) / (supply - kKin);
        const double tHit = (r0 < cap && ratio > 0.0) ? core::exact::log1p(ratio) / alpha : 0.0;
        if (dtYears <= tHit) {
            const auto [weathered, nextR] = integrateUnbounded(dtYears);
            out.marineMol = weathered;
            out.nextReactiveSeafloorCaMol = nextR;
            out.marineReplenishedMol = std::max(0.0, nextR - r0 + weathered);
        } else {
            const auto [w1, unusedR1] = (tHit > 0.0) ? integrateUnbounded(tHit) : std::pair{0.0, cap};
            (void)unusedR1;
            const double w2 = kKin * (dtYears - tHit);
            out.marineMol = w1 + w2;
            out.nextReactiveSeafloorCaMol = cap;
            out.marineReplenishedMol = std::max(0.0, cap - r0 + out.marineMol);
        }
    }
    return out;
}

double weatherableCationsMol(const CarbonWeatheringCache& cache, double carbonPa, double oceanPH,
                             double dtYears, double tempDriftK) {
    const auto step = stepCarbonWeathering(cache, cache.initialReactiveSeafloorCaMol,
                                           carbonPa, oceanPH, dtYears, tempDriftK);
    return step.landMol + step.marineMol;
}

double weatherableCationsMol(const CarbonView& view, double carbonPa, double oceanPH,
                             double dtYears, core::Workers* workers) {
    if (view.ocean.surfaceWater <= 0.0 || !(dtYears > 0.0) || !std::isfinite(dtYears)) return 0.0;
    return weatherableCationsMol(prepareCarbonWeathering(view, workers), carbonPa, oceanPH, dtYears);
}

} // namespace derivean::carbon
