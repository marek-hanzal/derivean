#pragma once
#include "hydrostatic/schema/RadialInput.hpp"
#include "initial-planet/schema/Parameters.hpp"
#include "thermodynamics/schema/ThermodynamicError.hpp"
#include <cstddef>
#include <expected>

namespace derivean::simulation::initialPlanet {
[[nodiscard]] std::expected<hydrostatic::RadialInput, thermodynamics::ThermodynamicError> prepare(
    Parameters parameters, std::size_t shellCount);
} // namespace derivean::simulation::initialPlanet
