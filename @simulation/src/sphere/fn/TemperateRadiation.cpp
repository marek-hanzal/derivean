#include "sphere/fn/TemperateRadiation.hpp"

#include "core/fn/Exact.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::sim {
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
constexpr std::array<float, FluxCount> LogFlux{
#include "../../../assets/climate/olr-krissansen-totton-2021.csv"
};
static_assert(LogFlux.back() > 0.0f);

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
        values[i] = exact::exp10(std::lerp(1.0, finalLogPa, double(i) / double(Count - 1)));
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

} // namespace

double temperateLongwave(double surfaceKelvin, double stratosphereKelvin,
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
    return exact::exp10(interpolated) * squared * squared;
}

} // namespace derivean::sim
