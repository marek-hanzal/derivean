#include "radiation/fn/TemperateRadiation.hpp"

#include "core/fn/Approx.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::radiation {
namespace {

constexpr std::size_t SurfaceCount = 17;
constexpr std::size_t StratosphereCount = 4;
constexpr std::size_t WaterCount = 34;
constexpr std::size_t CarbonCount = 24;
constexpr std::size_t FluxCount = SurfaceCount * StratosphereCount * WaterCount * CarbonCount;
constexpr double MinSurfaceK = 250.0;

// Krissansen-Totton et al. (2021), Appendix A.5, in the source order
// surface temperature, stratospheric temperature, water inventory, CO₂.
// The rows store log10(W/m²) rounded to binary32. See credits/planet.md.
constexpr std::array<float, FluxCount> RawLogFlux{
#include "../../../assets/climate/olr-krissansen-totton-2021.csv"
};
static_assert(RawLogFlux.back() > 0.0f);

// Enforce strict monotonicity along the surface-temperature axis via 1D isotonic
// regression (Pool Adjacent Violators in log10 F along s), pooling isolated upward
// outlier spikes toward neighboring knots instead of forward-locking spikes across
// the Simpson-Nakajima steam plateau, then applying a 1e-4f tie-breaker on flat blocks.
struct PavBlock {
    double sum{};
    int count{};
    std::size_t start{};
};

const auto LogFlux = [] {
    std::array<float, FluxCount> mono = RawLogFlux;
    std::array<PavBlock, SurfaceCount> stack{};
    for (std::size_t e = 0; e < StratosphereCount; ++e) {
        for (std::size_t w = 0; w < WaterCount; ++w) {
            for (std::size_t c = 0; c < CarbonCount; ++c) {
                std::size_t top = 0;
                for (std::size_t s = 0; s < SurfaceCount; ++s) {
                    const std::size_t idx = ((s * StratosphereCount + e) * WaterCount + w) * CarbonCount + c;
                    stack[top++] = {double(mono[idx]), 1, s};
                    while (top >= 2) {
                        const double prevMean = stack[top - 2].sum / double(stack[top - 2].count);
                        const double curMean = stack[top - 1].sum / double(stack[top - 1].count);
                        if (prevMean <= curMean) break;
                        stack[top - 2].sum += stack[top - 1].sum;
                        stack[top - 2].count += stack[top - 1].count;
                        --top;
                    }
                }
                float prev = -1.0e9f;
                for (std::size_t b = 0; b < top; ++b) {
                    const float mean = float(stack[b].sum / double(stack[b].count));
                    for (int k = 0; k < stack[b].count; ++k) {
                        const std::size_t s = stack[b].start + std::size_t(k);
                        const std::size_t idx = ((s * StratosphereCount + e) * WaterCount + w) * CarbonCount + c;
                        float v = mean;
                        if (v <= prev) v = prev + 1.0e-4f;
                        mono[idx] = v;
                        prev = v;
                    }
                }
            }
        }
    }
    return mono;
}();

template<std::size_t Count>
constexpr std::array<double, Count> temperatures(double first, double spacing) {
    std::array<double, Count> values{};
    for (std::size_t i = 0; i < Count; ++i) values[i] = first + spacing * double(i);
    return values;
}

template<std::size_t Count>
std::array<double, Count> pressures(double finalLogPa) {
    std::array<double, Count> values{};
    for (std::size_t i = 0; i < Count; ++i)
        values[i] = core::approx::exp10(std::lerp(1.0, finalLogPa, double(i) / double(Count - 1)));
    return values;
}

constexpr auto SurfaceK = temperatures<SurfaceCount>(MinSurfaceK, (4000.0 - MinSurfaceK) / 199.0);
constexpr auto StratosphereK = temperatures<StratosphereCount>(180.0, (350.0 - 180.0) / 9.0);
const auto WaterPa = pressures<WaterCount>(9.0);
const auto CarbonPa = pressures<CarbonCount>(8.0);

struct Interval {
    std::size_t lower;
    std::array<double, 2> weight;
};

template<std::size_t Count>
Interval intervalAt(const std::array<double, Count>& axis, double value) {
    const auto upper = std::upper_bound(axis.begin() + 1, axis.end() - 1, value);
    const auto lower = std::size_t(upper - axis.begin() - 1);
    const double fraction = std::clamp((value - axis[lower]) / (axis[lower + 1] - axis[lower]), 0.0, 1.0);
    return {lower, {1.0 - fraction, fraction}};
}

double rawTemperateLongwave(double surfaceKelvin, double stratosphereKelvin,
                            double waterColumnPa, double carbonPartialPa) {
    // The source uses linear weights in each physical axis, with log10 flux
    // at the knots. Zero and out-of-range pressures use the nearest table edge.
    const auto surface = intervalAt(SurfaceK, surfaceKelvin);
    const auto stratosphere = intervalAt(StratosphereK, stratosphereKelvin);
    const auto water = intervalAt(WaterPa, waterColumnPa);
    const auto carbon = intervalAt(CarbonPa, carbonPartialPa);
    double interpolated = 0.0;
    for (std::size_t s = 0; s < 2; ++s) {
        for (std::size_t e = 0; e < 2; ++e) {
            for (std::size_t w = 0; w < 2; ++w) {
                const std::size_t row = (((surface.lower + s) * StratosphereCount + stratosphere.lower + e)
                                         * WaterCount + water.lower + w) * CarbonCount;
                const auto* flux = LogFlux.data() + row + carbon.lower;
                const double column = carbon.weight[0] * flux[0] + carbon.weight[1] * flux[1];
                interpolated += surface.weight[s] * stratosphere.weight[e] * water.weight[w] * column;
            }
        }
    }

    // Below the coldest knot, hold effective emissivity fixed as in the
    // authors' optional cold continuation.
    const double coldRatio = std::clamp(surfaceKelvin / MinSurfaceK, 0.0, 1.0);
    const double squared = coldRatio * coldRatio;
    return core::approx::exp10(interpolated) * squared * squared;
}

} // namespace

double temperateLongwave(double surfaceKelvin, double stratosphereKelvin,
                         double waterColumnPa, double carbonPartialPa) {
    constexpr double StefanBoltzmann = 5.670374419e-8;
    const double topStratK = StratosphereK.back();
    double flux = rawTemperateLongwave(surfaceKelvin, std::min(stratosphereKelvin, topStratK),
                                       waterColumnPa, carbonPartialPa);
    if (stratosphereKelvin > topStratK) {
        // Above the 4-knot embedded KT21 stratospheric ceiling (~236.67 K, reached past ~8.5 Gyr
        // as solar luminosity rises), continue optically thick stratospheric emission smoothly:
        // start with the local log-log stratospheric sensitivity at T = 500 K, and once T_strat
        // exceeds the tropospheric emission temperature (e.g. Red Giant T_strat ~ 1200 K), smoothly
        // transition toward optically thick isothermal stratospheric emission ε_opt σ T_strat⁴
        // while keeping dF/dT_surf > 0 everywhere.
        const double fPrev = rawTemperateLongwave(500.0, StratosphereK[StratosphereCount - 2],
                                                  waterColumnPa, carbonPartialPa);
        const double fTop = rawTemperateLongwave(500.0, topStratK, waterColumnPa, carbonPartialPa);
        const double slope = std::clamp(
            core::approx::log(std::max(fTop, 1.0e-6) / std::max(fPrev, 1.0e-6))
                / core::approx::log(topStratK / StratosphereK[StratosphereCount - 2]),
            0.0, 4.0);
        const double powerFlux = flux * core::approx::pow(stratosphereKelvin / topStratK, slope);
        const double tRadTop = std::sqrt(std::sqrt(std::max(1.0, fTop) / StefanBoltzmann));
        const double optDepth = std::clamp(
            (core::approx::log10(std::max(10.0, waterColumnPa + carbonPartialPa)) - 3.0) / 3.0, 0.0, 1.0);
        const double stratWeight = std::clamp((stratosphereKelvin - tRadTop) / std::max(50.0, 0.5 * tRadTop), 0.0, 1.0);
        const double s2 = stratosphereKelvin * stratosphereKelvin;
        // Retain a tiny surface-temperature sensitivity (1 + 1e-3 * T_surf/500) so dF/dT_surf > 0 strictly.
        const double stratBlackbody = (0.15 + 0.70 * optDepth) * StefanBoltzmann * s2 * s2
                                    * (1.0 + 1.0e-3 * (surfaceKelvin / 500.0));
        flux = std::lerp(powerFlux, std::max(powerFlux, stratBlackbody), stratWeight * stratWeight);
        const double maxT = std::max(surfaceKelvin, stratosphereKelvin);
        const double maxT2 = maxT * maxT;
        flux = std::min(StefanBoltzmann * maxT2 * maxT2, flux);
    }
    return flux;
}

} // namespace derivean::radiation
