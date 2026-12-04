#include "petrology/fn/SlabDehydration.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::petrology {
namespace {

constexpr double PressureStepPa = 0.5e9;
constexpr double InvPressureStepPa = 1.0 / PressureStepPa;
constexpr double MinPressurePa = MineralWaterMinPressurePa;
constexpr double CelsiusZeroK = 273.15;
constexpr double GaussOffset = 0.5773502691896258;

inline double flerp(double a, double b, double t) { return std::fma(t, b - a, a); }

// Hacker (2008), Figure 1(a) and Table 1, credits/planet.md. MORB mineral water capacity
// in wt% on the 0.5-4.0 GPa x 300-800 C grid. The anhydrous eclogite red bin (<0.1 wt%)
// uses 0.03 wt% (300 ppm nominally anhydrous omphacite/garnet; Hacker 2008 Table 1)
// so thick oceanic slabs do not artificially trap an ocean mass in dry eclogite.
constexpr std::array TemperatureC{300., 350., 400., 450., 500., 550., 600., 625., 650., 675., 700., 725., 750., 775., 800.};
constexpr std::array<double, TemperatureC.size()> CapacityPercent[]{
    {5.3, 5.3, 4.0, 3.0, 2.5, 2.0, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5}, // 0.5 GPa
    {5.3, 5.3, 4.0, 3.5, 2.5, 2.0, 2.0, 2.0, 2.0, 1.5, 1.5, 1.5, 1.5, 1.5, 1.5}, // 1.0 GPa
    {5.3, 5.3, 5.3, 5.3, 3.5, 2.0, 1.5, 1.5, 1.0, 1.0, 1.0, 1.0, 1.0, 0.5, 0.5}, // 1.5 GPa
    {5.3, 5.3, 5.3, 5.3, 4.0, 2.0, 1.0, 1.0, 0.5, 0.5, 0.03, 0.03, 0.03, 0.03, 0.03}, // 2.0 GPa
    {5.3, 5.3, 5.3, 5.3, 3.5, 2.5, 1.0, 0.5, 0.03, 0.03, 0.03, 0.03, 0.03, 0.03, 0.03}, // 2.5 GPa
    {5.3, 5.3, 5.3, 4.0, 3.0, 2.5, 1.5, 1.0, 0.5, 0.03, 0.03, 0.03, 0.03, 0.03, 0.03}, // 3.0 GPa
    {5.3, 5.3, 4.5, 3.5, 3.0, 2.5, 1.5, 1.0, 0.5, 0.5, 0.03, 0.03, 0.03, 0.03, 0.03}, // 3.5 GPa
    {4.5, 4.5, 4.5, 3.5, 3.0, 2.5, 1.5, 1.0, 1.0, 0.5, 0.03, 0.03, 0.03, 0.03, 0.03}, // 4.0 GPa
};
constexpr std::array WetSolidusC{690., 630., 630., 640., 670., 715., 750., 790.};
static_assert(WetSolidusC.size() == std::size(CapacityPercent));
constexpr double MaxPressurePa = PressureStepPa * WetSolidusC.size();
static_assert(MaxPressurePa == MineralWaterMaxPressurePa && TemperatureC.front() + CelsiusZeroK == MineralWaterMinKelvin);

inline int pressureTile(double pressurePa) {
    const double position = std::clamp((pressurePa - MinPressurePa) * InvPressureStepPa,
                                       0.0, double(WetSolidusC.size() - 2));
    return int(position);
}

inline int temperatureTile(double tempC) {
    // O(1) knot lookup on {300..600 by 50 C, 600..800 by 25 C} with exact boundary check.
    int t = tempC < 600.0
        ? int(std::clamp((tempC - 300.0) * 0.02, 0.0, 5.0))
        : 6 + int(std::clamp((tempC - 600.0) * 0.04, 0.0, 7.0));
    if (t < 13 && tempC >= TemperatureC[size_t(t + 1)]) ++t;
    return t;
}

inline double capacityInTile(int p, int t, double pressureShare, double tempC) {
    const double invDt = t < 6 ? 0.02 : 0.04;
    const double tempShare = (tempC - TemperatureC[size_t(t)]) * invDt;
    const double lower = flerp(CapacityPercent[p][size_t(t)], CapacityPercent[p][size_t(t + 1)], tempShare);
    const double upper = flerp(CapacityPercent[p + 1][size_t(t)], CapacityPercent[p + 1][size_t(t + 1)], tempShare);
    return 0.01 * flerp(lower, upper, pressureShare);
}

constexpr int temperatureTileConstexpr(double tempC) {
    for (int t = 0; t < int(TemperatureC.size()) - 2; ++t)
        if (tempC < TemperatureC[size_t(t + 1)]) return t;
    return int(TemperatureC.size()) - 2;
}

constexpr double capacityInTileConstexpr(int p, int t, double pressureShare, double tempC) {
    const double tempShare = (tempC - TemperatureC[size_t(t)]) / (TemperatureC[size_t(t + 1)] - TemperatureC[size_t(t)]);
    const double lower = CapacityPercent[p][size_t(t)] + tempShare * (CapacityPercent[p][size_t(t + 1)] - CapacityPercent[p][size_t(t)]);
    const double upper = CapacityPercent[p + 1][size_t(t)] + tempShare * (CapacityPercent[p + 1][size_t(t + 1)] - CapacityPercent[p + 1][size_t(t)]);
    return 0.01 * (lower + pressureShare * (upper - lower));
}

constexpr double solidusCapacityConstexpr(int p, double pShare) {
    const double solC = WetSolidusC[size_t(p)] + pShare * (WetSolidusC[size_t(p + 1)] - WetSolidusC[size_t(p)]);
    return capacityInTileConstexpr(p, temperatureTileConstexpr(solC), pShare, solC);
}

inline double solidusCapacityAt(int p, double pShare) {
    const double solC = flerp(WetSolidusC[size_t(p)], WetSolidusC[size_t(p + 1)], pShare);
    return capacityInTile(p, temperatureTile(solC), pShare, solC);
}

// Precomputed 2-point Gauss-Legendre mean of solidus capacity across each full 0.5 GPa tile
// (exact match to sampleSolidus inside crustMineralWaterInterval for suprasolidus intervals).
constexpr std::array<double, WetSolidusC.size() - 1> TileSolidusMean = [] {
    std::array<double, WetSolidusC.size() - 1> means{};
    for (size_t p = 0; p < means.size(); ++p) {
        means[p] = 0.5 * (solidusCapacityConstexpr(int(p), 0.5 - 0.5 * GaussOffset)
                        + solidusCapacityConstexpr(int(p), 0.5 + 0.5 * GaussOffset));
    }
    return means;
}();

// Intersect a path interval with offset + slope * position <= 0.
inline void clipUpper(double& first, double& last, double offset, double slope) {
    if (slope > 0.0) last = std::min(last, -offset / slope);
    else if (slope < 0.0) first = std::max(first, -offset / slope);
    else if (offset > 0.0) last = first;
}

} // namespace

std::optional<double> crustMineralWaterCapacityFraction(double pressurePa, double kelvin) {
    if (!(pressurePa >= MinPressurePa && pressurePa <= MaxPressurePa && kelvin >= CelsiusZeroK + TemperatureC.front()))
        return std::nullopt;
    const int p = pressureTile(pressurePa);
    const double share = (pressurePa - MinPressurePa) * InvPressureStepPa - p;
    if (kelvin > CelsiusZeroK + flerp(WetSolidusC[size_t(p)], WetSolidusC[size_t(p + 1)], share))
        return std::nullopt;
    const double tempC = kelvin - CelsiusZeroK;
    return capacityInTile(p, temperatureTile(tempC), share, tempC);
}

std::optional<double> crustMineralWaterSolidusKelvin(double pressurePa) {
    if (!(pressurePa >= MinPressurePa && pressurePa <= MaxPressurePa)) return std::nullopt;
    const int p = pressureTile(pressurePa);
    const double share = (pressurePa - MinPressurePa) * InvPressureStepPa - p;
    return CelsiusZeroK + flerp(WetSolidusC[size_t(p)], WetSolidusC[size_t(p + 1)], share);
}

MineralWaterInterval crustMineralWaterInterval(double topPa, double basePa, double topKelvin, double baseKelvin) {
    if (!(basePa >= topPa && basePa >= MinPressurePa) ||
        !std::isfinite(topPa) || !std::isfinite(basePa) || !std::isfinite(topKelvin) || !std::isfinite(baseKelvin))
        return {};
    const double spanPa = basePa - topPa;
    const double first = spanPa > 0.0 ? std::clamp((MinPressurePa - topPa) / spanPa, 0.0, 1.0)
                                      : (topPa >= MinPressurePa ? 0.0 : 1.0);
    const double last = spanPa > 0.0 ? std::clamp((MaxPressurePa - topPa) / spanPa, 0.0, 1.0)
                                     : (topPa <= MaxPressurePa ? 1.0 : 0.0);
    const double hpFirst = spanPa > 0.0 ? last : (topPa > MaxPressurePa ? 0.0 : 1.0);
    const double hpLast = 1.0;
    const bool hasTable = last > first;
    const bool hasHighP = hpLast > hpFirst;
    if (!hasTable && !hasHighP) return {};
    const double topC = topKelvin - CelsiusZeroK;
    const double spanC = baseKelvin - topKelvin;
    // Exact O(1)-per-tile fast-path when the entire interval is strictly above the maximum
    // wet solidus (790 C): subsolidus is empty and suprasolidus capacity depends only on P.
    if (std::min(topC, topC + spanC) > 790.0) {
        double supported = 0.0, capSum = 0.0;
        if (hasTable) {
            const int firstP = pressureTile(topPa + spanPa * first);
            const int lastP = pressureTile(topPa + spanPa * last);
            supported = std::min(1.0, last - first);
            if (firstP >= 5) {
                capSum = supported * AnhydrousEclogiteWaterFraction;
            } else {
                const double invStep = 1.0 / PressureStepPa;
                for (int p = firstP; p <= lastP; ++p) {
                    const double pLoPa = MinPressurePa + PressureStepPa * p;
                    const double pHiPa = pLoPa + PressureStepPa;
                    const double lo = spanPa > 0.0 ? std::max(first, (pLoPa - topPa) / spanPa) : first;
                    const double hi = spanPa > 0.0 ? std::min(last, (pHiPa - topPa) / spanPa) : last;
                    if (hi <= lo) continue;
                    const double width = hi - lo;
                    if (p >= 5) capSum += width * AnhydrousEclogiteWaterFraction;
                    else if (spanPa > 0.0 && lo == (pLoPa - topPa) / spanPa && hi == (pHiPa - topPa) / spanPa)
                        capSum += width * TileSolidusMean[size_t(p)];
                    else {
                        const double pOff = (topPa - pLoPa) * invStep, pSlope = spanPa * invStep;
                        const double mid = 0.5 * (lo + hi), shift = 0.5 * width * GaussOffset;
                        const double a = std::clamp(pOff + pSlope * (mid - shift), 0.0, 1.0);
                        const double b = std::clamp(pOff + pSlope * (mid + shift), 0.0, 1.0);
                        capSum += width * 0.5 * (solidusCapacityAt(p, a) + solidusCapacityAt(p, b));
                    }
                }
            }
        }
        const double hpShare = hasHighP ? std::min(1.0, hpLast - hpFirst) : 0.0;
        return {supported, capSum, hpShare, hpShare * AnhydrousEclogiteWaterFraction};
    }
    double supportedShare = 0.0, capacitySum = 0.0, hpShare = 0.0, hpCap = 0.0;
    const auto integrateSubsolidus = [&](int p, double pOff, double pSlope, double subLow, double subHigh,
                                         double& outShare, double& outCap) {
        if (!(subHigh > subLow)) return;
        const auto [cold, warm] = std::minmax({topC + spanC * subLow, topC + spanC * subHigh});
        for (int t = temperatureTile(cold), lastT = temperatureTile(warm); t <= lastT; ++t) {
            double left = subLow, right = subHigh;
            clipUpper(left, right, TemperatureC[size_t(t)] - topC, -spanC);
            clipUpper(left, right, topC - TemperatureC[size_t(t + 1)], spanC);
            if (right <= left) continue;
            const double mid = 0.5 * (left + right), shift = 0.5 * (right - left) * GaussOffset;
            const double width = right - left;
            outShare += width;
            outCap += width * 0.5 * (capacityInTile(p, t, pOff + pSlope * (mid - shift), topC + spanC * (mid - shift))
                                   + capacityInTile(p, t, pOff + pSlope * (mid + shift), topC + spanC * (mid + shift)));
        }
    };
    if (hasTable) {
        const int firstP = pressureTile(topPa + spanPa * first);
        const int lastP = pressureTile(topPa + spanPa * last);
        for (int p = firstP; p <= lastP; ++p) {
            const double pLoPa = MinPressurePa + PressureStepPa * p, pHiPa = pLoPa + PressureStepPa;
            double low = first, high = last;
            clipUpper(low, high, pLoPa - topPa, -spanPa);
            clipUpper(low, high, topPa - pHiPa, spanPa);
            if (high <= low) continue;
            const double pOff = (topPa - pLoPa) * InvPressureStepPa, pSlope = spanPa * InvPressureStepPa;
            const double solidusStep = WetSolidusC[size_t(p + 1)] - WetSolidusC[size_t(p)];
            const double solOff = topC - WetSolidusC[size_t(p)] - solidusStep * pOff;
            const double solSlope = spanC - solidusStep * pSlope;
            double subLow = low, subHigh = high;
            clipUpper(subLow, subHigh, solOff, solSlope);
            clipUpper(subLow, subHigh, TemperatureC.front() - topC, -spanC);
            integrateSubsolidus(p, pOff, pSlope, subLow, subHigh, supportedShare, capacitySum);
            if (!(solSlope == 0.0 && solOff <= 0.0)) {
                double supLow = low, supHigh = high;
                clipUpper(supLow, supHigh, -solOff, -solSlope);
                if (supHigh > supLow) {
                    const double mid = 0.5 * (supLow + supHigh), shift = 0.5 * (supHigh - supLow) * GaussOffset;
                    const double width = supHigh - supLow;
                    supportedShare += width;
                    capacitySum += width * 0.5 * (solidusCapacityAt(p, std::clamp(pOff + pSlope * (mid - shift), 0.0, 1.0))
                                                + solidusCapacityAt(p, std::clamp(pOff + pSlope * (mid + shift), 0.0, 1.0)));
                }
            }
        }
    }
    if (hasHighP) {
        // Above Hacker's 4.0 GPa upper grid edge, continue smoothly onto the 4.0 GPa eclogite/lawsonite boundary.
        constexpr int TopTile = int(WetSolidusC.size()) - 2;
        const double sol4GPaC = WetSolidusC.back();
        double subLow = hpFirst, subHigh = hpLast;
        clipUpper(subLow, subHigh, topC - sol4GPaC, spanC);
        clipUpper(subLow, subHigh, TemperatureC.front() - topC, -spanC);
        integrateSubsolidus(TopTile, 1.0, 0.0, subLow, subHigh, hpShare, hpCap);
        if (!(spanC == 0.0 && topC <= sol4GPaC)) {
            double supLow = hpFirst, supHigh = hpLast;
            clipUpper(supLow, supHigh, sol4GPaC - topC, -spanC);
            if (supHigh > supLow) {
                const double width = supHigh - supLow;
                hpShare += width;
                hpCap += width * AnhydrousEclogiteWaterFraction;
            }
        }
    }
    return {std::min(1.0, supportedShare), capacitySum, std::min(1.0, hpShare), hpCap};
}

} // namespace derivean::petrology
