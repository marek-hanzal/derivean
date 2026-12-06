#pragma once

#include <cstdint>

namespace derivean::simulation::material {

// Constitutive flow resistance law shared across CPU and GPU continuum solvers:
//   NewtonianFluid         : constant / weak-T viscosity (Water, light fluids)
//   VogelFulcherTammannMelt: log10(eta) = A + B / (T - C) silicate melts (Giordano et al. 2008)
//   GranularCoulomb        : dry/wet granular avalanche friction mu = tan(frictionAngle) (Savage & Hutter 1989)
//   RigidSolid             : non-flowing intact rock / ice (only flows when fractured or melted)
enum class RheologyModel : std::uint8_t {
    NewtonianFluid = 0U,
    VogelFulcherTammannMelt = 1U,
    GranularCoulomb = 2U,
    RigidSolid = 3U,
};

} // namespace derivean::simulation::material
