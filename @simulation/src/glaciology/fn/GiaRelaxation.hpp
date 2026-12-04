#pragma once

#include "glaciology/constant/Ice.hpp"
#include "glaciology/type/IceState.hpp"

namespace derivean::core { class Workers; }

namespace derivean::glaciology {

// Upper-mantle viscoelastic GIA relaxation timescale tau_GIA = 2 * eta_um(T_p) * k / (rho_a * g)
// in Julian years (Peltier 1974; Lambeck 1993; Turcotte & Schubert 2014 §6.10, docs/credits/ice.md).
double giaRelaxationYears(double mantlePotentialKelvin, double wavelengthM = GiaRefWavelengthM);

// Relaxes ice.giaEffectiveLoadM toward ice.thicknessM over dtYears using exact exponential
// viscoelastic relaxation 1 - exp(-dt / tau_GIA) = -expm1(-dt / tau_GIA).
void relaxGiaLoad(IceState& ice, double dtYears, double mantlePotentialKelvin,
                  core::Workers* workers = nullptr, double wavelengthM = GiaRefWavelengthM);

} // namespace derivean::glaciology
