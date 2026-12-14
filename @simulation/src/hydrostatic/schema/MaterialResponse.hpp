#pragma once
#include "hydrostatic/schema/MaterialRequest.hpp"
#include "thermodynamics/schema/ThermodynamicError.hpp"
#include <expected>
#include <functional>

namespace derivean::simulation::hydrostatic {
struct MaterialResponse {
    double specificVolumeCubicMetersPerKilogram;
    double specificInternalEnergyJoulesPerKilogram;
};

using MaterialLaw =
    std::function<std::expected<MaterialResponse, thermodynamics::ThermodynamicError>(const MaterialRequest&)>;
} // namespace derivean::simulation::hydrostatic
