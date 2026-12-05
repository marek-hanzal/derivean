#include "carbon/fn/CarbonWeathering.hpp"
#include "carbon/fn/WeatheringInternal.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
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
constexpr size_t WeatheringBlockSize = 512;

double weatheredRateMolM2Yr(double supplyRate, double kineticRate) {
    if (supplyRate <= 0.0 || kineticRate <= 0.0) return 0.0;
    return supplyRate * -core::approx::expm1(-kineticRate / supplyRate);
}

struct CellOdeOut { double weathered{}, replenished{}, nextStock{}; };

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
        // Exact (<0.5 ULP) Taylor expansion for x < 1e-3 and saturation for x >= 40.
        const double oneMinusExp = (x < 1.0e-3)
            ? x * (1.0 - x * (0.5 - x * ((1.0 / 6.0) - x * ((1.0 / 24.0) - x * (1.0 / 120.0)))))
            : (x >= 40.0 ? 1.0 : -core::exact::expm1(-x));
        // Direct exp(-x) for x > 10 avoids premature cancellation in 1 - (-expm1(-x)) before x = 40.
        const double expNegX = (x > 10.0)
            ? (x >= 40.0 ? 0.0 : core::exact::exp(-x))
            : std::max(0.0, 1.0 - oneMinusExp);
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
    const double w1 = (tHit > 0.0) ? integrateUnbounded(tHit).first : 0.0;
    const double w = w1 + kKin * (dtYears - tHit);
    return {w, std::max(0.0, cap - r0 + w), cap};
}

double computeLandWeatheringMol(const CarbonWeatheringCache& cache, double carbonPa,
                                double dtYears, double tempDriftK, core::Workers* workers = nullptr) {
    if (cache.landCells.empty() || !std::isfinite(carbonPa)) return 0.0;
    const double tempScale = (tempDriftK != 0.0 && std::isfinite(tempDriftK))
        ? core::approx::exp(std::clamp(tempDriftK / ContinentalTemperatureScale, -4.0, 4.0)) : 1.0;
    const double landRate = cache.landShare * LandDissolution / WeatheringReferenceLandArea
        * core::approx::pow(std::max(0.0, carbonPa) / ReferenceCarbonPa, ContinentalCarbonExponent) * tempScale;
    if (!(landRate > 0.0)) return 0.0;
    const size_t nL = cache.landCells.size();
    const int blocks = int((nL + WeatheringBlockSize - 1) / WeatheringBlockSize);
    static thread_local std::vector<double> tlsLandBlocks;
    tlsLandBlocks.resize(size_t(blocks));
    double* landBlockPtr = tlsLandBlocks.data();
    const auto runBlocks = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            const size_t first = size_t(b) * WeatheringBlockSize, last = std::min(first + WeatheringBlockSize, nL);
            double sum = 0.0;
            for (size_t i = first; i < last; ++i)
                sum += cache.landCells[i].areaSolid * weatheredRateMolM2Yr(cache.landCells[i].supplyRate, landRate * cache.landCells[i].kineticBase) * dtYears;
            landBlockPtr[size_t(b)] = sum;
        }
    };
    if (workers && nL >= 1024 && blocks > 1) workers->parallelFor(blocks, runBlocks, 1);
    else runBlocks(0, blocks);
    double total = 0.0;
    for (int b = 0; b < blocks; ++b) total += tlsLandBlocks[size_t(b)];
    return total;
}

CarbonWeatheringStep runCarbonWeatheringSpatial(const CarbonWeatheringCache& cache, std::span<const double> marineStocks,
                                                double carbonPa, double oceanPH, double dtYears, double tempDriftK,
                                                std::vector<double>* nextMarineStocks, double sinkScale, core::Workers* workers) {
    CarbonWeatheringStep out{};
    const size_t nM = cache.marineCells.size();
    if (nextMarineStocks) nextMarineStocks->resize(nM);
    if (!cache.valid || !(dtYears > 0.0) || !std::isfinite(dtYears)) {
        double stockSum = 0.0;
        for (size_t i = 0; i < nM; ++i) {
            const double r0 = i < marineStocks.size()
                ? std::clamp(marineStocks[i], 0.0, cache.marineCells[i].capacityMol) : cache.marineCells[i].initialStockMol;
            stockSum += r0;
            if (nextMarineStocks) (*nextMarineStocks)[i] = r0;
        }
        out.nextReactiveSeafloorCaMol = stockSum;
        return out;
    }
    out.landMol = computeLandWeatheringMol(cache, carbonPa, dtYears, tempDriftK, workers);
    if (nM == 0) return out;
    const double basePhRate = std::isfinite(oceanPH)
        ? (MarineDissolution / WeatheringReferenceOceanArea) * core::approx::exp10(SeaPorePHExponent * (ReferenceOceanPH - oceanPH)) : 0.0;
    const bool hasDrift = tempDriftK != 0.0 && std::isfinite(tempDriftK);
    const double poreDriftK = 0.85 * tempDriftK;
    struct MarineBlockSum { double weathered{}, replenished{}, nextStock{}; };
    const int blocks = int((nM + WeatheringBlockSize - 1) / WeatheringBlockSize);
    static thread_local std::vector<MarineBlockSum> tlsMarineBlocks;
    tlsMarineBlocks.resize(size_t(blocks));
    MarineBlockSum* marineBlockPtr = tlsMarineBlocks.data();
    double* nextPtr = nextMarineStocks ? nextMarineStocks->data() : nullptr;
    const auto runMarineBlocks = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            const size_t first = size_t(b) * WeatheringBlockSize, last = std::min(first + WeatheringBlockSize, nM);
            double bWeathered = 0.0, bReplenished = 0.0, bNext = 0.0;
            for (size_t i = first; i < last; ++i) {
                const auto& m = cache.marineCells[i];
                const double r0 = i < marineStocks.size() ? std::clamp(marineStocks[i], 0.0, m.capacityMol) : m.initialStockMol;
                double driftScale = 1.0;
                if (hasDrift) {
                    const double t0 = std::clamp(m.poreKelvin > 0.0 ? m.poreKelvin : RefPoreK, 250.0, 500.0);
                    const double t1 = std::clamp(t0 + poreDriftK, 250.0, 500.0);
                    driftScale = core::approx::exp(std::clamp(SeafloorEaOverR * (1.0 / t0 - 1.0 / t1), -6.0, 6.0));
                }
                const double kKin = std::max(0.0, basePhRate * m.kineticBase * driftScale);
                const CellOdeOut res = integrateReactiveBasaltOde(r0, m.capacityMol, kKin, std::max(0.0, m.supplyMolYr), dtYears);
                // When mobile C limits accepted weathering, scale ONLY the weathering sink while preserving replenishment.
                const double nextR = sinkScale < 1.0
                    ? std::clamp(r0 + res.replenished - res.weathered * sinkScale, 0.0, m.capacityMol) : res.nextStock;
                bWeathered += res.weathered; bReplenished += res.replenished; bNext += nextR;
                if (nextPtr) nextPtr[i] = nextR;
            }
            marineBlockPtr[size_t(b)] = {bWeathered, bReplenished, bNext};
        }
    };
    if (workers && nM >= 1024 && blocks > 1) workers->parallelFor(blocks, runMarineBlocks, 1);
    else runMarineBlocks(0, blocks);
    for (int b = 0; b < blocks; ++b) {
        out.marineMol += tlsMarineBlocks[size_t(b)].weathered;
        out.marineReplenishedMol += tlsMarineBlocks[size_t(b)].replenished;
        out.nextReactiveSeafloorCaMol += tlsMarineBlocks[size_t(b)].nextStock;
    }
    return out;
}

} // namespace

CarbonWeatheringStep stepCarbonWeatheringSpatial(const CarbonWeatheringCache& cache, std::span<const double> marineStocks,
                                                 double carbonPa, double oceanPH, double dtYears, double tempDriftK,
                                                 std::vector<double>* nextMarineStocks, core::Workers* workers) {
    return runCarbonWeatheringSpatial(cache, marineStocks, carbonPa, oceanPH, dtYears, tempDriftK, nextMarineStocks, 1.0, workers);
}

double commitMarineWeatheringStep(const CarbonWeatheringCache& cache, std::vector<double>& marineStocks,
                                  double carbonPa, double oceanPH, double dtYears, double tempDriftK,
                                  double weatheredMol, double cationsMol, double silicateCalciumMol,
                                  core::Workers* workers) {
    const double sinkScale = (cationsMol > 0.0 && std::abs(weatheredMol - cationsMol) > 1.0e-9 * std::max(1.0, cationsMol))
        ? std::clamp(weatheredMol / cationsMol, 0.0, 1.0) : 1.0;
    std::vector<double> nextStocks;
    const auto commitStep = runCarbonWeatheringSpatial(cache, marineStocks, carbonPa, oceanPH,
                                                       dtYears, tempDriftK, &nextStocks, sinkScale, workers);
    const double maxReactive = std::min(cache.marineReactiveCapacityMol, std::max(0.0, silicateCalciumMol));
    double nextSum = commitStep.nextReactiveSeafloorCaMol;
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
    const double cap = std::max(0.0, cache.marineReactiveCapacityMol);
    const double r0 = std::clamp(reactiveSeafloorCaMol, 0.0, cap);
    if (!cache.marineCells.empty()) {
        const double initSum = cache.initialReactiveSeafloorCaMol;
        std::vector<double> stocks(cache.marineCells.size(), 0.0);
        if (r0 > 0.0 && cap > 0.0) {
            if (initSum > 0.0 && std::abs(r0 - initSum) <= 1.0e-6 * std::max(1.0, initSum)) {
                for (size_t i = 0; i < cache.marineCells.size(); ++i) stocks[i] = cache.marineCells[i].initialStockMol;
            } else if (initSum > 0.0) {
                const double scale = r0 / initSum;
                for (size_t i = 0; i < cache.marineCells.size(); ++i)
                    stocks[i] = std::clamp(cache.marineCells[i].initialStockMol * scale, 0.0, cache.marineCells[i].capacityMol);
            } else {
                for (size_t i = 0; i < cache.marineCells.size(); ++i) stocks[i] = r0 * (cache.marineCells[i].capacityMol / cap);
            }
        }
        return runCarbonWeatheringSpatial(cache, stocks, carbonPa, oceanPH, dtYears, tempDriftK, nullptr, 1.0, nullptr);
    }
    CarbonWeatheringStep out{};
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
    out.marineMol = res.weathered; out.marineReplenishedMol = res.replenished; out.nextReactiveSeafloorCaMol = res.nextStock;
    return out;
}

double weatherableCationsMol(const CarbonWeatheringCache& cache, double carbonPa, double oceanPH, double dtYears, double tempDriftK) {
    const auto step = stepCarbonWeathering(cache, cache.initialReactiveSeafloorCaMol, carbonPa, oceanPH, dtYears, tempDriftK);
    return step.landMol + step.marineMol;
}

double weatherableCationsMol(const CarbonView& view, double carbonPa, double oceanPH, double dtYears, core::Workers* workers) {
    if (view.ocean.surfaceWater <= 0.0 || !(dtYears > 0.0) || !std::isfinite(dtYears)) return 0.0;
    return weatherableCationsMol(prepareCarbonWeathering(view, workers), carbonPa, oceanPH, dtYears);
}

} // namespace derivean::carbon
