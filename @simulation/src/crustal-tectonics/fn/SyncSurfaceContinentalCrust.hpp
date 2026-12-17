#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <expected>
#include <span>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalTectonics {

// Conservatively reconciles the outermost 3D MaterialFields shell's buoyant continental crust distribution against
// the authoritative drifting 2D CrustalSurfaceState stratigraphy so continental thermal blanketing (Gurnis 1988;
// Coltice et al. 2007) and crustal radiogenic heating physically follow moving continents across deep time.
// Exchanges mass strictly within each surface cell's conserved silicate chemical family (exact 0.0 mass error,
// exact 0.0 internal-energy change, and 1T == NT bitwise deterministic).
[[nodiscard]] std::expected<bool, std::string> synchronizeSurfaceShellContinentalCrust(
    world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    const crustalSurface::CrustalSurfaceState& crustalSurface, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalTectonics
