#include "water/fn/FreshwaterIce.hpp"

#include "core/fn/Exact.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::water {
namespace {

constexpr double kSecondsPerYear = 365.25 * 86400.0;
// Stefan (1891) / Ashton (1986) empirical ice growth coefficient alpha for snow-free freshwater lakes:
// h_ice (m) = alpha * sqrt(FDD [degC * day]).
constexpr double kStefanAlpha = 0.027;
// Characteristic seasonal freezing-degree-day accumulation window (~28 days at effective coldness).
constexpr double kSeasonalWindowDays = 28.0;
constexpr double kMaxSeasonalIceM = 1.80;
constexpr double kFullCoverThicknessM = 0.08;
// Gold (1971): ~10 cm of sound black ice safely supports foot travel.
constexpr double kWalkableThicknessM = 0.10;
// Millero (1978) seawater freezing-point depression at 35 g/kg for saline inland pools.
constexpr double kSalineFreezeC = -1.91;

} // namespace

FreshwaterIce freshwaterIceState(
    double airTempC,
    double meanClimateTempC,
    double riverDischargeM3Yr,
    double waterDepthM,
    bool salinePool,
    double flowSpeedMs) {
    if (!std::isfinite(airTempC) || !std::isfinite(waterDepthM) || waterDepthM <= 0.02) {
        return {};
    }
    const double meanC = std::isfinite(meanClimateTempC) ? meanClimateTempC : airTempC;
    const double freezeC = salinePool ? kSalineFreezeC : 0.0;

    // Deep lakes retain modest thermal inertia against brief mild frosts without preventing
    // winter freeze-up or summer melt (Ashton 1986).
    const double depthLag = std::clamp(waterDepthM / 80.0, 0.0, 0.28);
    const double effTempC = airTempC * (1.0 - depthLag) + meanC * depthLag;
    const double coldDeg = std::max(0.0, freezeC - effTempC);
    if (coldDeg <= 1e-6) return {};

    // Turbulent river discharge and local channel velocity delay freeze-up via bed/water mixing
    // (Ashton 1986): stagnant lakes freeze at 0 C, while fast rapids stay open until deeper cold.
    const double qM3S = std::max(0.0, std::isfinite(riverDischargeM3Yr) ? riverDischargeM3Yr : 0.0) / kSecondsPerYear;
    const double flowThreshQ = 1.6 * core::exact::log1p(qM3S / 8.0);
    const double flowThreshV = (std::isfinite(flowSpeedMs) && flowSpeedMs > 0.0)
        ? (3.2 * std::min(flowSpeedMs, 3.0))
        : 0.0;
    const double flowThresh = std::clamp(std::max(flowThreshQ, flowThreshV), 0.0, 9.5);

    const double netCold = std::max(0.0, coldDeg - flowThresh);
    if (netCold <= 1e-6) return {};

    const double fddEq = netCold * kSeasonalWindowDays;
    const double rawThick = kStefanAlpha * std::sqrt(fddEq);
    const double thick = std::min({waterDepthM * 0.90, kMaxSeasonalIceM, rawThick});
    const double cover = std::clamp(thick / kFullCoverThicknessM, 0.0, 1.0);
    return {cover, thick, thick >= kWalkableThicknessM};
}

} // namespace derivean::water
