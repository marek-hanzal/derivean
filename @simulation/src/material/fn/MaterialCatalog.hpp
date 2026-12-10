#pragma once

#include "material/type/MaterialIdentifier.hpp"
#include "material/type/MaterialProperties.hpp"

namespace derivean::simulation::material {

// Returns the authoritative physical, mechanical, thermodynamic, rheological, and optical properties
// of any base material or its molten counterpart (preserving parent rock chemistry for VFT viscosity).
MaterialProperties getMaterialProperties(MaterialIdentifier materialIdentifier) noexcept;

// Evaluates constitutive dynamic viscosity [Pa*s] for any material using its RheologyModel:
//   - NewtonianFluid: temperature-aware Newtonian viscosity (Kestin et al. 1978 for Water)
//   - VogelFulcherTammannMelt: Giordano, Russell & Dingwell (2008) silicate melt viscosity
//   - GranularCoulomb: effective grain-collision shear viscosity (Coulomb bed friction applied separately)
//   - RigidSolid: high solid creep ceiling
double computeDynamicViscosityPascalSeconds(MaterialIdentifier materialIdentifier, double temperatureKelvin) noexcept;

// Evaluates thermal-expansion-adjusted bulk density [kg/m^3].
double computeMaterialDensityKilogramsPerCubicMeter(MaterialIdentifier materialIdentifier,
                                                    double temperatureKelvin) noexcept;

// Returns Coulomb basal friction coefficient mu = tan(frictionAngleDegrees) for GranularCoulomb
// materials (Savage & Hutter 1989), and 0.0 for Newtonian/VFT liquids.
double computeCoulombFrictionTangent(MaterialIdentifier materialIdentifier) noexcept;

} // namespace derivean::simulation::material
