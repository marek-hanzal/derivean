#pragma once

#include "glaciology/constant/Ice.hpp"
#include "glaciology/type/IceState.hpp"

#include <span>

namespace derivean::core { class Workers; }

namespace derivean::glaciology {

// Upper-mantle viscoelastic GIA relaxation timescale tau_GIA = 2 * eta_um(T_p) * k / (rho_a * g)
// in Julian years (Peltier 1974; Lambeck 1993; Turcotte & Schubert 2014 §6.10, docs/credits/ice.md).
double giaRelaxationYears(double mantlePotentialKelvin, double wavelengthM = GiaRefWavelengthM);

// Exact analytical solution of dw/dt = (h(t) - w) / tau_GIA over [0, dtYears] for a
// piecewise-linear ice load trajectory h(t) = hStartM + (hEndM - hStartM) * (t / dtYears)
// (Peltier 1974; Turcotte & Schubert 2014 §6.10). Reduces to exact exponential relaxation when hStartM == hEndM.
double relaxGiaLoadLinearScalar(double currentLoadM, double hStartM, double hEndM,
                                double dtYears, double tauYears) noexcept;

// Advances per-cell viscoelastic effective load giaLoadM in place over dtYears for a
// piecewise-linear load ramp from hStartM to hEndM (Peltier 1974).
void relaxGiaLoadLinear(std::span<double> giaLoadM, std::span<const double> hStartM,
                        std::span<const double> hEndM, double dtYears,
                        double mantlePotentialKelvin, core::Workers* workers = nullptr,
                        double wavelengthM = GiaRefWavelengthM);

// Relaxes ice.giaEffectiveLoadM toward constant ice.thicknessM over dtYears using exact exponential
// viscoelastic relaxation 1 - exp(-dt / tau_GIA) = -expm1(-dt / tau_GIA).
void relaxGiaLoad(IceState& ice, double dtYears, double mantlePotentialKelvin,
                  core::Workers* workers = nullptr, double wavelengthM = GiaRefWavelengthM);

} // namespace derivean::glaciology
