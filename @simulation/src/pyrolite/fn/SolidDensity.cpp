#include "pyrolite/fn/SolidDensity.hpp"
#include <algorithm>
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

double sample(std::size_t row, std::size_t column) noexcept {
    double value;
    const auto offset = column < 85 ? row * 85 + column : 1401 * 85 + (row - 700) * 20 + column - 85;
    std::memcpy(&value, samples + offset * sizeof(double), sizeof(double));
    return value;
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
