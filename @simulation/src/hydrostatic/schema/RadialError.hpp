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
    // NaN when the isentropic solve failed before a local temperature was available.
    double temperatureKelvin{};
    RadialDiagnostics diagnostics{};
    std::optional<thermodynamics::ThermodynamicError> materialError{};
};
} // namespace derivean::simulation::hydrostatic
