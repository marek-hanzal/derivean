#include "pyrolite/fn/SolidDensity.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstring>

namespace derivean::simulation::pyrolite {
namespace {
// Stixrude & Lithgow-Bertelloni (2022), gdrift SLB_21_pyroliteCFMAS.
// Followed by residual crystal densities from the BurnMan SLB_2022
// endmembers. See import_pyrolite.py for the fixed assemblage continuation.
constexpr unsigned char samples[] = {
#embed "../../../assets/SolidPyrolite.bin"
};
static_assert(std::endian::native == std::endian::little && sizeof(double) == 8);
static_assert(sizeof(samples) == (1401 * 85 + 701 * 20) * sizeof(double));

double tabulated(std::size_t row, std::size_t column) noexcept {
    double value;
    const auto offset = column < 85 ? row * 85 + column : 1401 * 85 + (row - 700) * 20 + column - 85;
    std::memcpy(&value, samples + offset * sizeof(double), sizeof(double));
    return value;
}

// Only the 300 K isotherm is strictly increasing across all shallow
// pressure nodes. A reversed density gradient makes pressure ambiguous
// at fixed density and temperature. See Silicate internal energy in
// docs/architecture.md for the retained rows and sensitivity check.
constexpr auto pressureBrackets() {
    // Row 225 is the 22.5 GPa phase-curve join. Its 2625 K liquidus
    // needs data through column 47 (2650 K) for bilinear interpolation.
    using Interval = std::pair<std::size_t, std::size_t>;
    constexpr std::array<Interval, 19> intervals{{{1, 4},
                                                  {4, 7},
                                                  {8, 11},
                                                  {11, 14},
                                                  {14, 17},
                                                  {17, 20},
                                                  {21, 26},
                                                  {26, 29},
                                                  {30, 33},
                                                  {37, 40},
                                                  {40, 43},
                                                  {44, 47},
                                                  {47, 50},
                                                  {50, 53},
                                                  {54, 59},
                                                  {59, 62},
                                                  {68, 95},
                                                  {98, 101},
                                                  {118, 135}}};
    std::array<Interval, intervals.back().second> brackets{};
    for (const auto& interval : intervals) {
        for (auto index = interval.first + 1; index < interval.second; ++index) {
            brackets[index] = interval;
        }
    }
    return brackets;
}

double sample(std::size_t row, std::size_t column) noexcept {
    static constexpr auto brackets = pressureBrackets();
    if (row >= brackets.size() || brackets[row].second == 0 || column == 0) {
        return tabulated(row, column);
    }
    const auto [lower, upper] = brackets[row];
    const double position = (tabulated(row, 0) - tabulated(lower, 0)) / (tabulated(upper, 0) - tabulated(lower, 0));
    return std::lerp(tabulated(lower, column), tabulated(upper, column), position);
}

} // namespace

std::optional<double> solidDensityKilogramsPerCubicMeter(double pressurePascals, double temperatureKelvin) noexcept {
    if (!(pressurePascals >= 0. && pressurePascals <= 140.e9 && temperatureKelvin >= 300. &&
          temperatureKelvin <= 5500.)) {
        return {};
    }
    const double position = pressurePascals / 1.e8;
    const auto row = std::min<std::size_t>(static_cast<std::size_t>(position), 1399);
    const auto atPressure = [&](std::size_t column) {
        return std::lerp(sample(row, column), sample(row + 1, column), position - row);
    };
    if (temperatureKelvin > maximumSolidTableTemperatureKelvin && pressurePascals < 70.e9) {
        return {};
    }
    const double thermalPosition = (temperatureKelvin - 300.) / 50.;
    const auto column = std::min<std::size_t>(static_cast<std::size_t>(thermalPosition),
                                              temperatureKelvin <= maximumSolidTableTemperatureKelvin ? 83 : 103);
    return std::lerp(atPressure(column), atPressure(column + 1), thermalPosition - column);
}
} // namespace derivean::simulation::pyrolite
