#pragma once
#include "hydrostatic/schema/MaterialRequest.hpp"
#include "thermodynamics/schema/ThermodynamicError.hpp"
#include <expected>
#include <functional>
#include <optional>

namespace derivean::simulation::hydrostatic {
struct MaterialResponse {
    double specificVolumeCubicMetersPerKilogram;
    double specificInternalEnergyJoulesPerKilogram;
    // When a phase constraint selects a different pressure, both properties must be evaluated there.
    std::optional<double> pressurePascals{};
    // True only for a supported distinct branch at fixed temperature and composition, with all constraints.
    bool (*differentPhase)(const MaterialRequest& request, double otherPressurePascals){};
};

using MaterialLaw =
    std::function<std::expected<MaterialResponse, thermodynamics::ThermodynamicError>(const MaterialRequest&)>;
} // namespace derivean::simulation::hydrostatic
