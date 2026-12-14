#include "iron/fn/Domain.hpp"
#include "iron/constant/Parameters.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <format>

namespace derivean::simulation::iron {
namespace {
// NIST-JANAF Fe(g), standard pressure 0.1 MPa, log10 formation constant. See docs/iron.md.
constexpr std::array temperatures{298.15, 300.,  350.,  400.,  450.,  500.,  600.,  700.,  800.,
                                  900.,   1000., 1100., 1200., 1300., 1400., 1500., 1600., 1700.,
                                  1800.,  1900., 2000., 2100., 2200., 2300., 2400., 2500., 2600.};
constexpr std::array logarithms{-64.788, -64.339, -54.005, -46.255, -40.228, -35.409, -28.186, -23.037, -19.185,
                                -16.200, -13.824, -11.895, -10.299, -8.955,  -7.808,  -6.816,  -5.952,  -5.193,
                                -4.522,  -3.944,  -3.429,  -2.966,  -2.548,  -2.168,  -1.822,  -1.505,  -1.215};
static_assert(temperatures.size() == logarithms.size());

double saturationTemperatureKelvin(double pressurePascals) {
    const double logarithm = std::log10(pressurePascals) - 5.;
    const auto upper = std::ranges::lower_bound(logarithms, logarithm);
    if (upper == logarithms.end()) {
        return temperatures.back();
    }
    const auto index = static_cast<std::size_t>(upper - logarithms.begin());
    if (index == 0 || *upper == logarithm) {
        return temperatures[index];
    }
    const double fraction = (logarithm - logarithms[index - 1]) / (*upper - logarithms[index - 1]);
    return 1. / std::lerp(1. / temperatures[index - 1], 1. / temperatures[index], fraction);
}
} // namespace

double minimumPressurePascals() {
    return std::pow(10., logarithms.front() + 5.);
}

std::unexpected<thermodynamics::ThermodynamicError> error(thermodynamics::ThermodynamicFailure failure,
                                                          std::string_view reason, double pressurePascals,
                                                          double temperatureKelvin) {
    return std::unexpected(thermodynamics::ThermodynamicError{
        failure,
        std::format("Iron at {} Pa, {} K: {}", pressurePascals, temperatureKelvin, reason),
        {thermodynamics::ironComponent}});
}

std::expected<double, thermodynamics::ThermodynamicError> upperTemperature(double pressurePascals,
                                                                           thermodynamics::EvaluationPurpose purpose) {
    using thermodynamics::EvaluationPurpose;
    using thermodynamics::ThermodynamicFailure;
    if (!std::isfinite(pressurePascals) || pressurePascals < 0. ||
        (purpose != EvaluationPurpose::occupiedVolume && purpose != EvaluationPurpose::condensedReference) ||
        (purpose == EvaluationPurpose::condensedReference && pressurePascals != 0.)) {
        return error(ThermodynamicFailure::invalidInput, "expected nonnegative finite pressure or a 0 Pa reference",
                     pressurePascals, minimumTemperatureKelvin);
    }
    if (pressurePascals > maximumPressurePascals) {
        return error(ThermodynamicFailure::unsupportedState, "pressure exceeds 208.1 GPa", pressurePascals,
                     minimumTemperatureKelvin);
    }
    if (purpose == EvaluationPurpose::condensedReference) {
        return 2500.;
    }
    if (pressurePascals < minimumPressurePascals()) {
        return error(ThermodynamicFailure::unsupportedState, "vapor required even at minimum temperature",
                     pressurePascals, minimumTemperatureKelvin);
    }
    // The compressed-liquid coverage envelope stays below 2600 K up to 0.1 MPa.
    const double ceiling = std::min(6000., 2500. + 50.e-9 * pressurePascals);
    if (pressurePascals >= 100000.) {
        return ceiling;
    }
    return std::min(ceiling, saturationTemperatureKelvin(pressurePascals));
}
} // namespace derivean::simulation::iron
