#pragma once
#include "hydrostatic/schema/RadialDiagnostics.hpp"
#include "thermodynamics/schema/ThermodynamicError.hpp"
#include <optional>

namespace derivean::simulation::hydrostatic {
enum class RadialFailure { invalidInput, materialFailure, numericalFailure, iterationLimit };

struct RadialError {
    RadialFailure failure;
    std::string reason;
    double innerMassFraction{};
    double outerMassFraction{1};
    double pressurePascals{};
    double temperatureKelvin{};
    RadialDiagnostics diagnostics{};
    std::optional<thermodynamics::ThermodynamicError> materialError{};
};
} // namespace derivean::simulation::hydrostatic
