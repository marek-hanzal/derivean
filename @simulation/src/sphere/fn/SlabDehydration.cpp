// Cohesive Hacker (2008) P-T MORB water capacity table, Gauss-Legendre path
// quadrature, and 2-host (shallow/buried) slab dehydration kernel (388 lines).
#include "sphere/fn/SlabDehydration.hpp"

#include "core/fn/Approx.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/CrustHydration.hpp"
#include "sphere/fn/SphereSlabPath.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>

namespace derivean::sim {
namespace {

constexpr double PressureStepPa = 0.5e9;
constexpr double InvPressureStepPa = 1.0 / PressureStepPa;
constexpr double MinPressurePa = MineralWaterMinPressurePa;
constexpr double CelsiusZeroK = 273.15;
constexpr double WaterToBasaltVolumeRatio = BasaltDensity / physics::LiquidEquivalentDensity;
constexpr double PressurePerPathMetre = physics::Gravity * mantle::MantleDensity * SlabDescent;
constexpr double GaussOffset = 0.5773502691896258;
constexpr double AnhydrousEclogiteFraction = 0.0003; // 0.03 wt% (300 ppm) NAMs in eclogite (Hacker 2008 Table 1)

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

struct HostPath {
    const SlabDehydrationStep& step;
    double topPa{}, basePa{}, topK{}, baseK{};

    double burialAt(double arclengthM) const {
        return arclengthM * PressurePerPathMetre;
    }

    double retainedAt(double fraction) const {
        if (fraction <= 0.0) return 1.0;
        if (step.thermalRetained >= 0.0) {
            if (fraction == 1.0) return step.thermalRetained;
            if (fraction == 0.5) return std::sqrt(step.thermalRetained);
        }
        return core::approx::exp(fraction * step.thermalExponent);
    }

    MineralWaterInterval at(double fraction) const {
        const double retained = retainedAt(fraction);
        const double upperK = flerp(step.ambientKelvin, topK, retained);
        const double lowerK = flerp(step.ambientKelvin, baseK, retained);
        const double nearM = flerp(step.enteringNearM, step.reachedNearM, fraction);
        const double farM = flerp(step.enteringFarM, step.reachedFarM, fraction);
        const double maxP = basePa + burialAt(farM);
        const double minP = topPa + burialAt(nearM);
        if (maxP < MineralWaterMinPressurePa || minP > MineralWaterMaxPressurePa ||
            std::max(upperK, lowerK) < MineralWaterMinKelvin) return {};
        // O(1) fast-path for fully suprasolidus deep eclogite (3.0-4.0 GPa, T >= 790 C):
        // across p >= 5 (3.0-4.0 GPa), WetSolidusC >= 715 C and every corner >= 700 C is 0.03 wt%.
        if (minP >= 3.0e9 && maxP <= MineralWaterMaxPressurePa && std::min(upperK, lowerK) >= 790.0 + CelsiusZeroK)
            return {1.0, AnhydrousEclogiteFraction};

        const double centre = 0.5 * (nearM + farM);
        const double shift = 0.5 * (farM - nearM) * GaussOffset;
        const auto capacity = [&](double position) {
            const double burial = burialAt(position);
            return crustMineralWaterInterval(topPa + burial, basePa + burial, upperK, lowerK);
        };
        const auto first = capacity(centre - shift);
        if (shift == 0.0) return first;
        const auto second = capacity(centre + shift);
        return {0.5 * (first.supportedShare + second.supportedShare),
                0.5 * (first.capacityFraction + second.capacityFraction)};
    }
};

double reachedSurplus(const HostPath& path, double volume, double bound) {
    if (!(volume > 0.0 && bound > 0.0)) return 0.0;
    const double waterScale = volume * WaterToBasaltVolumeRatio;
    // Fast-exit when bound water is already at or below the global minimum capacity (0.03 wt%).
    const double minRetainedM3 = AnhydrousEclogiteFraction * waterScale;
    if (bound <= minRetainedM3) return 0.0;
    const auto& step = path.step;
    const double maxFarM = std::max(step.enteringFarM, step.reachedFarM);
    const double maxP = path.basePa + path.burialAt(maxFarM);
    if (maxP < MineralWaterMinPressurePa) return 0.0;
    // Exact zero-surplus bounds from CapacityPercent (Hacker 2008 Fig. 1a):
    // every entry at P <= 1.0 GPa is >= 1.5 wt%, at T <= 550 C is >= 2.0 wt%,
    // at T <= 500 C is >= 2.5 wt%, and at T <= 450 C is >= 3.0 wt%.
    // When boundFrac > 1.5 wt% (e.g. 2.0 wt% serpentinized buriedWater), mineralWaterSurplusM3
    // also returns 0 whenever outside > Roundoff, so these bounds remain exact everywhere.
    const double boundFrac = bound / waterScale;
    if (maxP <= 1.0e9 && boundFrac <= HydratedBasaltWaterFraction) return 0.0;
    const double retainedEnd = path.retainedAt(1.0);
    const double maxEndK = std::max(flerp(step.ambientKelvin, path.topK, retainedEnd),
                                    flerp(step.ambientKelvin, path.baseK, retainedEnd));
    const double maxK = std::max({path.topK, path.baseK, maxEndK});
    if (maxK < MineralWaterMinKelvin) return 0.0;
    if ((maxK <= 550.0 + CelsiusZeroK && boundFrac <= 0.020)
        || (maxK <= 500.0 + CelsiusZeroK && boundFrac <= 0.025)
        || (maxK <= 450.0 + CelsiusZeroK && boundFrac <= 0.030)
        || (maxP <= 1.5e9 && maxK <= 600.0 + CelsiusZeroK && boundFrac <= HydratedBasaltWaterFraction))
        return 0.0;
    // Because crustMineralWaterInterval continues smoothly onto solidus capacity above WetSolidusC(P),
    // capacity is non-increasing with temperature. Stalled warming only needs the step endpoint.
    if (step.enteringNearM == step.reachedNearM && step.enteringFarM == step.reachedFarM
        && step.ambientKelvin >= std::max(path.topK, path.baseK))
        return mineralWaterSurplusM3(path.at(1.0), volume, bound);
    double surplus = mineralWaterSurplusM3(path.at(1.0), volume, bound);
    if (surplus >= bound - minRetainedM3) return surplus;
    surplus = std::max(surplus, mineralWaterSurplusM3(path.at(0.5), volume, bound));
    if (surplus >= bound - minRetainedM3) return surplus;
    return std::max(surplus, mineralWaterSurplusM3(path.at(0.0), volume, bound));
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
    if (!(basePa >= topPa && basePa >= MinPressurePa && topPa <= MaxPressurePa) ||
        !std::isfinite(topPa) || !std::isfinite(basePa) || !std::isfinite(topKelvin) || !std::isfinite(baseKelvin))
        return {};
    const double spanPa = basePa - topPa;
    const double first = spanPa > 0.0 ? std::max(0.0, (MinPressurePa - topPa) / spanPa) : 0.0;
    const double last = spanPa > 0.0 ? std::min(1.0, (MaxPressurePa - topPa) / spanPa) : 1.0;
    if (last <= first) return {};
    const double topC = topKelvin - CelsiusZeroK;
    const double spanC = baseKelvin - topKelvin;
    const int firstP = pressureTile(topPa + spanPa * first);
    const int lastP = pressureTile(topPa + spanPa * last);
    // Exact O(1)-per-tile fast-path when the entire interval is strictly above the maximum
    // wet solidus (790 C): subsolidus is empty and suprasolidus capacity depends only on P.
    if (std::min(topC, topC + spanC) > 790.0) {
        const double supported = std::min(1.0, last - first);
        if (firstP >= 5) return {supported, supported * AnhydrousEclogiteFraction};
        double capSum = 0.0;
        const double invStep = 1.0 / PressureStepPa;
        for (int p = firstP; p <= lastP; ++p) {
            const double pLoPa = MinPressurePa + PressureStepPa * p;
            const double pHiPa = pLoPa + PressureStepPa;
            const double lo = spanPa > 0.0 ? std::max(first, (pLoPa - topPa) / spanPa) : first;
            const double hi = spanPa > 0.0 ? std::min(last, (pHiPa - topPa) / spanPa) : last;
            if (hi <= lo) continue;
            const double width = hi - lo;
            if (p >= 5) {
                capSum += width * AnhydrousEclogiteFraction;
            } else if (spanPa > 0.0 && lo == (pLoPa - topPa) / spanPa && hi == (pHiPa - topPa) / spanPa) {
                capSum += width * TileSolidusMean[size_t(p)];
            } else {
                const double pOff = (topPa - pLoPa) * invStep;
                const double pSlope = spanPa * invStep;
                const double mid = 0.5 * (lo + hi);
                const double shift = 0.5 * width * GaussOffset;
                const double a = std::clamp(pOff + pSlope * (mid - shift), 0.0, 1.0);
                const double b = std::clamp(pOff + pSlope * (mid + shift), 0.0, 1.0);
                capSum += width * 0.5 * (solidusCapacityAt(p, a) + solidusCapacityAt(p, b));
            }
        }
        return {supported, capSum};
    }
    double supportedShare = 0.0, capacitySum = 0.0;
    for (int p = firstP; p <= lastP; ++p) {
        const double pLoPa = MinPressurePa + PressureStepPa * p;
        const double pHiPa = pLoPa + PressureStepPa;
        double low = first, high = last;
        clipUpper(low, high, pLoPa - topPa, -spanPa);
        clipUpper(low, high, topPa - pHiPa, spanPa);
        if (high <= low) continue;
        const double pressureOffset = (topPa - pLoPa) * InvPressureStepPa;
        const double pressureSlope = spanPa * InvPressureStepPa;
        const double solidusStep = WetSolidusC[size_t(p + 1)] - WetSolidusC[size_t(p)];
        const double solOff = topC - WetSolidusC[size_t(p)] - solidusStep * pressureOffset;
        const double solSlope = spanC - solidusStep * pressureSlope;

        // Subsolidus segment (T >= 300 C and T <= WetSolidusC(P)): Hacker (2008) MORB grid.
        double subLow = low, subHigh = high;
        clipUpper(subLow, subHigh, solOff, solSlope);
        clipUpper(subLow, subHigh, TemperatureC.front() - topC, -spanC);
        if (subHigh > subLow) {
            const auto [cold, warm] = std::minmax({topC + spanC * subLow, topC + spanC * subHigh});
            const int firstT = temperatureTile(cold), lastT = temperatureTile(warm);
            for (int t = firstT; t <= lastT; ++t) {
                double left = subLow, right = subHigh;
                clipUpper(left, right, TemperatureC[size_t(t)] - topC, -spanC);
                clipUpper(left, right, topC - TemperatureC[size_t(t + 1)], spanC);
                if (right <= left) continue;
                const double mid = 0.5 * (left + right);
                const double shift = 0.5 * (right - left) * GaussOffset;
                const auto sample = [&](double s) {
                    return capacityInTile(p, t, pressureOffset + pressureSlope * s, topC + spanC * s);
                };
                const double width = right - left;
                supportedShare += width;
                capacitySum += width * 0.5 * (sample(mid - shift) + sample(mid + shift));
            }
        }

        // Suprasolidus segment (T > WetSolidusC(P) within 0.5-4.0 GPa): subsolidus hydrous
        // phases have broken down; skip when exactly on the solidus (solSlope == 0 && solOff <= 0)
        // to avoid double-integrating the boundary.
        if (!(solSlope == 0.0 && solOff <= 0.0)) {
            double supLow = low, supHigh = high;
            clipUpper(supLow, supHigh, -solOff, -solSlope);
            if (supHigh > supLow) {
                const double mid = 0.5 * (supLow + supHigh);
                const double shift = 0.5 * (supHigh - supLow) * GaussOffset;
                const auto sampleSolidus = [&](double s) {
                    return solidusCapacityAt(p, std::clamp(pressureOffset + pressureSlope * s, 0.0, 1.0));
                };
                const double width = supHigh - supLow;
                supportedShare += width;
                capacitySum += width * 0.5 * (sampleSolidus(mid - shift) + sampleSolidus(mid + shift));
            }
        }
    }
    return {std::min(1.0, supportedShare), capacitySum};
}

double mineralWaterSurplusM3(MineralWaterInterval interval, double basaltM3, double boundM3) {
    if (!(interval.supportedShare > 0.0 && basaltM3 > 0.0 && boundM3 > 0.0)) return 0.0;
    const double outside = std::max(0.0, 1.0 - interval.supportedShare);
    constexpr double Roundoff = 32.0 * std::numeric_limits<double>::epsilon();
    const double nominal = basaltM3 * WaterToBasaltVolumeRatio * HydratedBasaltWaterFraction;
    if (outside > Roundoff && boundM3 > nominal * (1.0 + Roundoff)) return 0.0;
    const double retainedShare = interval.capacityFraction + outside * HydratedBasaltWaterFraction;
    return std::max(0.0, boundM3 - retainedShare * basaltM3 * WaterToBasaltVolumeRatio);
}

double liberateMineralWater(double& boundM3, double& fluidM3, double surplusM3) {
    double excess = std::min(boundM3, surplusM3);
    for (int attempt = 0; attempt < 3 && excess > 0.0; ++attempt) {
        double remaining = boundM3 - excess;
        if (boundM3 - remaining > excess) remaining = std::nextafter(remaining, boundM3);
        const double paid = boundM3 - remaining;
        double after = fluidM3 + paid;
        if (after - fluidM3 > paid) after = std::nextafter(after, fluidM3);
        const double added = after - fluidM3;
        if (paid == added) {
            boundM3 = remaining;
            fluidM3 = after;
            return added;
        }
        excess = std::min(paid, added);
    }
    return 0.0;
}

void dehydrateSlabMafic(SlabPathIntake& intake, const SlabDehydrationStep& step) {
    auto& material = intake.material;
    if (intake.shallowBasaltShare < 0.0 || !(material.basalt > 0.0) ||
        !(material.shallowWater > 0.0 || material.buriedWater > 0.0)) return;
    const double upper = std::clamp(intake.shallowBasaltShare, 0.0, 1.0);
    const double topPa = intake.basaltTopPressurePa;
    const double basePa = std::max(topPa, intake.basaltBasePressurePa);
    const double topK = step.enteringKelvin - 0.5 * step.enteringSpanK;
    const double baseK = step.enteringKelvin + 0.5 * step.enteringSpanK;
    if (!std::isfinite(topPa) || !std::isfinite(basePa) || !std::isfinite(topK) || !std::isfinite(baseK)) return;
    const double boundaryPa = flerp(topPa, basePa, upper);
    const double boundaryK = flerp(topK, baseK, upper);
    const HostPath shallow{step, topPa, boundaryPa, topK, boundaryK};
    if (upper == 1.0) {
        const double bound = material.shallowWater + material.buriedWater;
        const double surplus = reachedSurplus(shallow, material.basalt, bound);
        const double upperSurplus = surplus * (material.shallowWater / bound);
        liberateMineralWater(material.shallowWater, material.shallowFluidWater, upperSurplus);
        liberateMineralWater(material.buriedWater, material.buriedFluidWater, surplus - upperSurplus);
        return;
    }
    const double shallowVolume = material.basalt * upper;
    // Bound the buried hydrated host and its P-T interval consistently to the shared
    // bend-fault zone (BendFaultHydrationDepthM) below the 2 km sheeted-dike layer.
    constexpr double MaxBuriedHydratedRatio = BendFaultHydrationDepthM / CrustHydrationDepthM;
    const double buriedEndShare = upper > 0.0
        ? std::min(1.0, upper * (1.0 + MaxBuriedHydratedRatio))
        : 1.0;
    const double buriedBasePa = flerp(topPa, basePa, buriedEndShare);
    const double buriedBaseK = flerp(topK, baseK, buriedEndShare);
    const HostPath buried{step, boundaryPa, buriedBasePa, boundaryK, buriedBaseK};
    const double buriedVolume = material.basalt * (buriedEndShare - upper);
    liberateMineralWater(material.shallowWater, material.shallowFluidWater,
                         reachedSurplus(shallow, shallowVolume, material.shallowWater));
    liberateMineralWater(material.buriedWater, material.buriedFluidWater,
                         reachedSurplus(buried, buriedVolume, material.buriedWater));
}

} // namespace derivean::sim
