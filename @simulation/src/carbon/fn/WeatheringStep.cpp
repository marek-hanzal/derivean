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

// Krissansen-Totton et al. (2018), Tables S1-S2, credits/planet.md.
constexpr double ReferenceCarbonPa = 28.0;
constexpr double ContinentalCarbonExponent = 0.30;
constexpr double SeaPorePHExponent = 0.25;
constexpr double ReferenceOceanPH = 8.2;
constexpr double MarineDissolution = 0.45e12; // mol/yr, modern basalt dissolution
constexpr double LandDissolution = 8.0e12 - MarineDissolution;
constexpr double SeafloorEaOverR = 80'000.0 / physics::MolarGasConstant;
constexpr double RefPoreK = 284.5;

double weatheredRateMolM2Yr(double supplyRate, double kineticRate) {
    if (supplyRate <= 0.0 || kineticRate <= 0.0) return 0.0;
    return supplyRate * -core::approx::expm1(-kineticRate / supplyRate);
}

struct CellOdeOut {
    double weathered{};
    double replenished{};
    double nextStock{};
};

// Analytical integration of dR/dt = supply - (kKin / cap) * R on [0, dtYears] with 0 <= R <= cap
// (Coogan & Gillis 2013; Krissansen-Totton et al. 2018): unconditionally stable and step-invariant.
CellOdeOut integrateReactiveBasaltOde(double r0, double cap, double kKin, double supply, double dtYears) {
    r0 = std::clamp(r0, 0.0, cap);
    if (!(cap > 0.0)) return {0.0, 0.0, 0.0};
    if (!(kKin > 0.0)) {
        const double nextR = std::min(cap, r0 + supply * dtYears);
        return {0.0, std::max(0.0, nextR - r0), nextR};
    }
    const double alpha = kKin / cap;
    const auto integrateUnbounded = [&](double dur) -> std::pair<double, double> {
        const double x = alpha * dur;
        const double oneMinusExp = -core::exact::expm1(-x);
        const double expNegX = core::exact::exp(-x);
        const double phi = (x < 1.0e-4)
            ? x * (0.5 - x * ((1.0 / 6.0) - x * ((1.0 / 24.0) - x * (1.0 / 120.0))))
            : std::max(0.0, 1.0 - oneMinusExp / x);
        const double psi = std::clamp(1.0 - phi, 0.0, 1.0);
        const double nextR = std::clamp(r0 * expNegX + supply * dur * psi, 0.0, cap);
        const double weathered = std::max(0.0, r0 * oneMinusExp + supply * dur * phi);
        return {weathered, nextR};
    };
    if (supply <= kKin) {
        const auto [w, nextR] = integrateUnbounded(dtYears);
        return {w, std::max(0.0, nextR - r0 + w), nextR};
    }
    const double ratio = (kKin * (1.0 - r0 / cap)) / (supply - kKin);
    const double tHit = (r0 < cap && ratio > 0.0) ? core::exact::log1p(ratio) / alpha : 0.0;
    if (dtYears <= tHit) {
        const auto [w, nextR] = integrateUnbounded(dtYears);
        return {w, std::max(0.0, nextR - r0 + w), nextR};
    }
    const auto [w1, unusedR1] = (tHit > 0.0) ? integrateUnbounded(tHit) : std::pair{0.0, cap};
    (void)unusedR1;
    const double w = w1 + kKin * (dtYears - tHit);
    return {w, std::max(0.0, cap - r0 + w), cap};
}

double computeLandWeatheringMol(const CarbonWeatheringCache& cache, double carbonPa,
                                double dtYears, double tempDriftK) {
    if (cache.landCells.empty() || !std::isfinite(carbonPa)) return 0.0;
    const double tempScale = (tempDriftK != 0.0 && std::isfinite(tempDriftK))
        ? core::approx::exp(std::clamp(tempDriftK / ContinentalTemperatureScale, -4.0, 4.0)) : 1.0;
    const double landRate = cache.landShare * LandDissolution / WeatheringReferenceLandArea
        * core::approx::pow(std::max(0.0, carbonPa) / ReferenceCarbonPa, ContinentalCarbonExponent) * tempScale;
    if (!(landRate > 0.0)) return 0.0;
    double total = 0.0;
    for (const auto& c : cache.landCells)
        total += c.areaSolid * weatheredRateMolM2Yr(c.supplyRate, landRate * c.kineticBase) * dtYears;
    return total;
}

} // namespace

CarbonWeatheringStep stepCarbonWeatheringSpatial(const CarbonWeatheringCache& cache,
                                                 std::span<const double> marineStocks,
                                                 double carbonPa, double oceanPH,
                                                 double dtYears, double tempDriftK,
                                                 std::vector<double>* nextMarineStocks) {
    CarbonWeatheringStep out{};
    const size_t nM = cache.marineCells.size();
    if (nextMarineStocks) nextMarineStocks->resize(nM);
    double stockSum = 0.0;
    for (size_t i = 0; i < nM; ++i) {
        const double r0 = i < marineStocks.size()
            ? std::clamp(marineStocks[i], 0.0, cache.marineCells[i].capacityMol)
            : cache.marineCells[i].initialStockMol;
        stockSum += r0;
        if (nextMarineStocks) (*nextMarineStocks)[i] = r0;
    }
    out.nextReactiveSeafloorCaMol = stockSum;
    if (!cache.valid || !(dtYears > 0.0) || !std::isfinite(dtYears)) return out;

    out.landMol = computeLandWeatheringMol(cache, carbonPa, dtYears, tempDriftK);
    if (nM == 0) return out;

    const double basePhRate = std::isfinite(oceanPH)
        ? (MarineDissolution / WeatheringReferenceOceanArea)
            * core::approx::exp10(SeaPorePHExponent * (ReferenceOceanPH - oceanPH))
        : 0.0;
    const bool hasDrift = tempDriftK != 0.0 && std::isfinite(tempDriftK);

    double totalWeathered = 0.0, totalReplenished = 0.0, totalNext = 0.0;
    for (size_t i = 0; i < nM; ++i) {
        const auto& m = cache.marineCells[i];
        const double r0 = i < marineStocks.size() ? std::clamp(marineStocks[i], 0.0, m.capacityMol) : m.initialStockMol;
        double driftScale = 1.0;
        if (hasDrift) {
            const double t0 = std::clamp(m.poreKelvin > 0.0 ? m.poreKelvin : RefPoreK, 250.0, 500.0);
            const double t1 = std::clamp(t0 + 0.85 * tempDriftK, 250.0, 500.0);
            driftScale = core::approx::exp(std::clamp(SeafloorEaOverR * (1.0 / t0 - 1.0 / t1), -6.0, 6.0));
        }
        const double kKin = std::max(0.0, basePhRate * m.kineticBase * driftScale);
        const CellOdeOut res = integrateReactiveBasaltOde(r0, m.capacityMol, kKin, std::max(0.0, m.supplyMolYr), dtYears);
        totalWeathered += res.weathered;
        totalReplenished += res.replenished;
        totalNext += res.nextStock;
        if (nextMarineStocks) (*nextMarineStocks)[i] = res.nextStock;
    }
    out.marineMol = totalWeathered;
    out.marineReplenishedMol = totalReplenished;
    out.nextReactiveSeafloorCaMol = totalNext;
    return out;
}

double commitMarineWeatheringStep(const CarbonWeatheringCache& cache, std::vector<double>& marineStocks,
                                  double carbonPa, double oceanPH, double dtYears, double tempDriftK,
                                  double weatheredMol, double cationsMol, double silicateCalciumMol) {
    std::vector<double> nextStocks;
    const auto commitStep = stepCarbonWeatheringSpatial(cache, marineStocks, carbonPa, oceanPH,
                                                        dtYears, tempDriftK, &nextStocks);
    const double maxReactive = std::min(cache.marineReactiveCapacityMol, std::max(0.0, silicateCalciumMol));
    double nextSum = commitStep.nextReactiveSeafloorCaMol;
    if (std::abs(weatheredMol - cationsMol) > 1.0e-9 * std::max(1.0, cationsMol) && cationsMol > 0.0) {
        const double ratio = std::clamp(weatheredMol / cationsMol, 0.0, 1.0);
        nextSum = 0.0;
        for (size_t i = 0; i < marineStocks.size(); ++i) {
            const double delta = nextStocks[i] - marineStocks[i];
            nextStocks[i] = std::clamp(marineStocks[i] + (delta < 0.0 ? delta * ratio : delta),
                                       0.0, cache.marineCells[i].capacityMol);
            nextSum += nextStocks[i];
        }
    }
    if (nextSum > maxReactive && nextSum > 0.0) {
        const double capScale = maxReactive / nextSum;
        nextSum = 0.0;
        for (double& s : nextStocks) { s *= capScale; nextSum += s; }
    }
    marineStocks.swap(nextStocks);
    return nextSum;
}

CarbonWeatheringStep stepCarbonWeathering(const CarbonWeatheringCache& cache, double reactiveSeafloorCaMol,
                                          double carbonPa, double oceanPH,
                                          double dtYears, double tempDriftK) {
    if (!cache.marineCells.empty()) {
        const double cap = std::max(0.0, cache.marineReactiveCapacityMol);
        const double rTarget = std::clamp(reactiveSeafloorCaMol, 0.0, cap);
        const double initSum = cache.initialReactiveSeafloorCaMol;
        std::vector<double> stocks(cache.marineCells.size(), 0.0);
        if (rTarget > 0.0 && cap > 0.0) {
            if (initSum > 0.0 && std::abs(rTarget - initSum) <= 1.0e-6 * std::max(1.0, initSum)) {
                for (size_t i = 0; i < cache.marineCells.size(); ++i) stocks[i] = cache.marineCells[i].initialStockMol;
            } else if (initSum > 0.0) {
                const double scale = rTarget / initSum;
                for (size_t i = 0; i < cache.marineCells.size(); ++i)
                    stocks[i] = std::clamp(cache.marineCells[i].initialStockMol * scale, 0.0, cache.marineCells[i].capacityMol);
            } else {
                for (size_t i = 0; i < cache.marineCells.size(); ++i)
                    stocks[i] = rTarget * (cache.marineCells[i].capacityMol / cap);
            }
        }
        return stepCarbonWeatheringSpatial(cache, stocks, carbonPa, oceanPH, dtYears, tempDriftK, nullptr);
    }
    CarbonWeatheringStep out{};
    const double cap = std::max(0.0, cache.marineReactiveCapacityMol);
    const double r0 = std::clamp(reactiveSeafloorCaMol, 0.0, cap);
    out.nextReactiveSeafloorCaMol = r0;
    if (!cache.valid || !(dtYears > 0.0) || !std::isfinite(dtYears)) return out;
    out.landMol = computeLandWeatheringMol(cache, carbonPa, dtYears, tempDriftK);
    if (!(cap > 0.0)) return out;
    const double poreT = std::clamp(RefPoreK + 0.85 * tempDriftK, 250.0, 500.0);
    const double marineTempScale = (tempDriftK != 0.0 && std::isfinite(tempDriftK))
        ? core::approx::exp(std::clamp(SeafloorEaOverR * (1.0 / RefPoreK - 1.0 / poreT), -6.0, 6.0)) : 1.0;
    const double marineRate = std::isfinite(oceanPH) ? MarineDissolution / WeatheringReferenceOceanArea
        * core::approx::exp10(SeaPorePHExponent * (ReferenceOceanPH - oceanPH)) * marineTempScale : 0.0;
    const CellOdeOut res = integrateReactiveBasaltOde(r0, cap, std::max(0.0, marineRate * cache.marineBaseTotal),
                                                      std::max(0.0, cache.marineRidgeSupplyMolYr), dtYears);
    out.marineMol = res.weathered;
    out.marineReplenishedMol = res.replenished;
    out.nextReactiveSeafloorCaMol = res.nextStock;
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
