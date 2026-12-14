#pragma once
#include "thermodynamics/schema/EvaluationPurpose.hpp"
#include "thermodynamics/schema/ThermodynamicError.hpp"
#include <expected>
#include <string_view>

namespace derivean::simulation::iron {
inline constexpr double maximumPressurePascals = 208.1e9;
[[nodiscard]] double minimumPressurePascals();
[[nodiscard]] std::expected<double, thermodynamics::ThermodynamicError> upperTemperature(
    double pressurePascals, thermodynamics::EvaluationPurpose purpose);
[[nodiscard]] std::unexpected<thermodynamics::ThermodynamicError> error(thermodynamics::ThermodynamicFailure failure,
                                                                        std::string_view reason, double pressurePascals,
                                                                        double temperatureKelvin);
} // namespace derivean::simulation::iron
