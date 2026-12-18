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

// Evaluates the intact host-rock Byerlee (1978) / Hubbert & Rubey (1959) + Karato & Wu (1993) brittle-ductile
// lithospheric strength envelope (Kohlstedt, Evans & Mackwell 1995) across [0, integrationDepth] along the local
// conductive geotherm. Defaults to intact dry host rock (porePressureRatio = 0.0) for unfractured magmatic dike
// ascent barriers (Lister & Kerr 1991), distinct from the 2D plate-boundary fault-zone pore pressure (lambda = 0.85)
// used in CrustalSurfaceConfiguration. When explicitLithosphereThicknessMeters > 0, integrates strictly over
// [0, explicitLithosphereThicknessMeters] independent of 3D K-1 radial shell thickness.
[[nodiscard]] std::expected<LithosphericStrengthProfile, std::string> evaluateLithosphericStrengthProfile(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, std::uint32_t columnIndex, std::uint32_t surfaceCellIndex,
    std::uint32_t upperMantleCellIndex, double surfaceGravityMetersPerSecondSquared,
    double strainRateInvariantPerSecond, double surfaceSkinTemperatureKelvin = 0.0,
    double explicitLithosphereThicknessMeters = 0.0, double porePressureRatio = 0.0);

} // namespace derivean::simulation::crustalTectonics
