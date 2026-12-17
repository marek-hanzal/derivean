#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <string>

namespace derivean::simulation::crustalTectonics {

struct LithosphericStrengthProfile {
    double frictionCoefficient = 0.0;
    double cohesionPascals = 0.0;
    double fluidMobilityFactor = 0.0;
    double conductiveCrustThicknessMeters = 0.0;
    double brittleDuctileTransitionDepthMeters = 0.0;
    double intactYieldStressPascals = 0.0;
    double peakLithosphericStrengthPascals = 0.0;
    double depthAveragedCreepViscosityPascalSeconds = 0.0;
    double estimatedSurfaceSkinTemperatureKelvin = 0.0;
    bool isMolten = false;
};

// Evaluates the dry Byerlee (1978) + Karato & Wu (1993) brittle-ductile lithospheric strength envelope
// (Kohlstedt, Evans & Mackwell 1995) by integrating min(sigma_brittle(z), sigma_ductile(z)) across the
// surface cell thickness [0, H_cell] along its local Stefan conductive geotherm without pore-water or depth caps.
[[nodiscard]] std::expected<LithosphericStrengthProfile, std::string> evaluateLithosphericStrengthProfile(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, std::uint32_t columnIndex, std::uint32_t surfaceCellIndex,
    std::uint32_t upperMantleCellIndex, double surfaceGravityMetersPerSecondSquared,
    double strainRateInvariantPerSecond, double surfaceSkinTemperatureKelvin = 0.0);

} // namespace derivean::simulation::crustalTectonics
