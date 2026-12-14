#pragma once
#include "hydrostatic/schema/MaterialRequest.hpp"
#include "thermodynamics/schema/ThermodynamicError.hpp"
#include <expected>
#include <functional>
#include <optional>

namespace derivean::simulation::hydrostatic {
enum class PhaseProbe { unavailable, unchanged, alternative };

struct MaterialResponse {
    double specificVolumeCubicMetersPerKilogram;
    double specificInternalEnergyJoulesPerKilogram;
    // When a phase constraint selects a different pressure, both properties must be evaluated there.
    std::optional<double> pressurePascals{};
    // Compare against this response’s validated state. Only a hint for choosing another start.
    PhaseProbe (*differentPhase)(const MaterialRequest& request, double otherPressurePascals){};
    // Required at fixed entropy. The specific properties refer to this local temperature.
    std::optional<double> temperatureKelvin{};
};

using MaterialLaw =
    std::function<std::expected<MaterialResponse, thermodynamics::ThermodynamicError>(const MaterialRequest&)>;
} // namespace derivean::simulation::hydrostatic
