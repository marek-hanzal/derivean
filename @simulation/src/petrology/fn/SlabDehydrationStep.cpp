#include "petrology/fn/SlabDehydration.hpp"

#include "core/fn/Approx.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::petrology {
namespace {

constexpr double CelsiusZeroK = 273.15;
constexpr double WaterToBasaltVolumeRatio = BasaltDensity / physics::LiquidEquivalentDensity;
constexpr double PressurePerPathMetre = physics::Gravity * MantleDensity * SlabDescent;
constexpr double GaussOffset = 0.5773502691896258;

inline double flerp(double a, double b, double t) { return std::fma(t, b - a, a); }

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
        if (maxP < MineralWaterMinPressurePa || std::max(upperK, lowerK) < MineralWaterMinKelvin) return {};
        // O(1) fast-path for fully suprasolidus deep eclogite (>= 3.0 GPa, T >= 790 C):
        // across p >= 5 (3.0-4.0 GPa) and its 4.0 GPa continuation, every corner >= 700 C is 0.03 wt%.
        if (minP >= 3.0e9 && std::min(upperK, lowerK) >= 790.0 + CelsiusZeroK) {
            if (maxP <= MineralWaterMaxPressurePa) return {1.0, AnhydrousEclogiteWaterFraction, 0.0, 0.0};
            if (minP >= MineralWaterMaxPressurePa) return {0.0, 0.0, 1.0, AnhydrousEclogiteWaterFraction};
        }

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
                0.5 * (first.capacityFraction + second.capacityFraction),
                0.5 * (first.highPressureShare + second.highPressureShare),
                0.5 * (first.highPressureCap + second.highPressureCap)};
    }
};

double reachedSurplus(const HostPath& path, double volume, double bound, double totalWater) {
    if (!(volume > 0.0 && bound > 0.0)) return 0.0;
    const double waterScale = volume * WaterToBasaltVolumeRatio;
    // Fast-exit when bound water is already at or below the global minimum capacity (0.03 wt%).
    const double minRetainedM3 = AnhydrousEclogiteWaterFraction * waterScale;
    if (bound <= minRetainedM3) return 0.0;
    const auto& step = path.step;
    const double maxFarM = std::max(step.enteringFarM, step.reachedFarM);
    const double maxP = path.basePa + path.burialAt(maxFarM);
    if (maxP < MineralWaterMinPressurePa) return 0.0;
    // Exact zero-surplus bounds from CapacityPercent (Hacker 2008 Fig. 1a):
    // every entry at P <= 1.0 GPa is >= 1.5 wt%, at T <= 550 C is >= 2.0 wt%,
    // at T <= 500 C is >= 2.5 wt%, and at T <= 450 C is >= 3.0 wt%.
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
        return mineralWaterSurplusM3(path.at(1.0), volume, bound, totalWater);
    double surplus = mineralWaterSurplusM3(path.at(1.0), volume, bound, totalWater);
    if (surplus >= bound - minRetainedM3) return surplus;
    surplus = std::max(surplus, mineralWaterSurplusM3(path.at(0.5), volume, bound, totalWater));
    if (surplus >= bound - minRetainedM3) return surplus;
    return std::max(surplus, mineralWaterSurplusM3(path.at(0.0), volume, bound, totalWater));
}

} // namespace

double mineralWaterSurplusM3(MineralWaterInterval interval, double basaltM3, double boundM3, double totalWaterM3) {
    const double reactedShare = std::min(1.0, std::max(0.0, interval.supportedShare) + std::max(0.0, interval.highPressureShare));
    if (!(reactedShare > 0.0 && basaltM3 > 0.0 && boundM3 > 0.0)) return 0.0;
    // Low-P/low-T unreacted rock (1 - reactedShare) retains its pre-reaction inventory
    // totalM3 = bound + liberated fluid (strictly idempotent across fixed P-T steps and
    // path-split invariant across 0.5 GPa entry), while P > 4.0 GPa rock continues smoothly
    // onto the 4.0 GPa Hacker (2008) boundary capacity without freezing prior dehydration.
    const double totalM3 = totalWaterM3 >= 0.0 ? std::max(boundM3, totalWaterM3) : boundM3;
    const double capFraction = std::max(0.0, interval.capacityFraction) + std::max(0.0, interval.highPressureCap);
    const double retainedCapM3 = (1.0 - reactedShare) * totalM3 + capFraction * basaltM3 * WaterToBasaltVolumeRatio;
    return std::max(0.0, boundM3 - retainedCapM3);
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

void dehydrateSlabMafic(SlabMaficHost& host, const SlabDehydrationStep& step) {
    if (host.shallowBasaltShare < 0.0 || !(host.basaltM3 > 0.0) ||
        !(host.shallowWaterM3 > 0.0 || host.buriedWaterM3 > 0.0)) return;
    const double upper = std::clamp(host.shallowBasaltShare, 0.0, 1.0);
    const double topPa = host.topPressurePa;
    const double basePa = std::max(topPa, host.basePressurePa);
    const double topK = step.enteringKelvin - 0.5 * step.enteringSpanK;
    const double baseK = step.enteringKelvin + 0.5 * step.enteringSpanK;
    if (!std::isfinite(topPa) || !std::isfinite(basePa) || !std::isfinite(topK) || !std::isfinite(baseK)) return;
    const double boundaryPa = flerp(topPa, basePa, upper);
    const double boundaryK = flerp(topK, baseK, upper);
    const HostPath shallow{step, topPa, boundaryPa, topK, boundaryK};
    if (upper == 1.0) {
        const double bound = host.shallowWaterM3 + host.buriedWaterM3;
        const double total = bound + host.shallowFluidWaterM3 + host.buriedFluidWaterM3;
        const double surplus = reachedSurplus(shallow, host.basaltM3, bound, total);
        const double upperSurplus = surplus * (host.shallowWaterM3 / bound);
        liberateMineralWater(host.shallowWaterM3, host.shallowFluidWaterM3, upperSurplus);
        liberateMineralWater(host.buriedWaterM3, host.buriedFluidWaterM3, surplus - upperSurplus);
        return;
    }
    const double shallowVolume = host.basaltM3 * upper;
    // Bound the buried hydrated host and its P-T interval consistently to the shared
    // bend-fault zone (BendFaultHydrationDepthM) below the 2 km sheeted-dike layer.
    constexpr double MaxBuriedHydratedRatio = BendFaultHydrationDepthM / CrustHydrationDepthM;
    const double buriedEndShare = upper > 0.0
        ? std::min(1.0, upper * (1.0 + MaxBuriedHydratedRatio))
        : 1.0;
    const double buriedBasePa = flerp(topPa, basePa, buriedEndShare);
    const double buriedBaseK = flerp(topK, baseK, buriedEndShare);
    const HostPath buried{step, boundaryPa, buriedBasePa, boundaryK, buriedBaseK};
    const double buriedVolume = host.basaltM3 * (buriedEndShare - upper);
    liberateMineralWater(host.shallowWaterM3, host.shallowFluidWaterM3,
                         reachedSurplus(shallow, shallowVolume, host.shallowWaterM3,
                                        host.shallowWaterM3 + host.shallowFluidWaterM3));
    liberateMineralWater(host.buriedWaterM3, host.buriedFluidWaterM3,
                         reachedSurplus(buried, buriedVolume, host.buriedWaterM3,
                                        host.buriedWaterM3 + host.buriedFluidWaterM3));
}

} // namespace derivean::petrology
