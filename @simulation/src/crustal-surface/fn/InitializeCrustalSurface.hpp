#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <expected>
#include <span>
#include <string>

namespace derivean::simulation::crustalSurface {

// Initializes the authoritative L_surface = min(L_mantle + 2, 7) 2D crustal state conservatively from
// the 3D planetary MaterialFields, ThermodynamicState, data-driven EOS laws, and per-column radiating
// surface skin temperatures.
[[nodiscard]] std::expected<CrustalSurfaceState, std::string> initializeCrustalSurface(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws,
    std::span<const double> columnRadiatingSurfaceTemperaturesKelvin);

} // namespace derivean::simulation::crustalSurface
