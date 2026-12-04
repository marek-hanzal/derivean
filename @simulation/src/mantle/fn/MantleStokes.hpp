#pragma once

#include <span>

namespace derivean::mantle {

// Dimensionless coefficient of the unit-sphere gradient for each spherical-harmonic degree
// in a 2-layer mantle (η_lower / η_upper = 20 at 660 km; Hager 1984; Kramer, Davies & Wilson 2021).
std::span<const double> mantleStokesTangentialGains();

// Dimensionless buoyancy-weighted convective work W_l = (1 / (1 - a)) ∫ f_b(x) u_r(x) dx per degree l.
std::span<const double> mantleStokesModalWork();

// Dimensionless surface dynamic topography admittance kernel H_l = -τ_rr,l(1) / ∫ f_b(x) dx
// at the free-slip outer boundary r = R_p (Hager & Richards 1989 Eq. 11 & Fig. 2;
// Forte & Peltier 1987; Kramer, Davies & Wilson 2021 §2.3).
// Air-loaded dynamic topography per harmonic mode is:
//   h_dyn,lm = (UpperMantleDensity / AsthenosphereDensity) * H_l * LithosphereExpansion
//            * mantleStokesBuoyancyLayerDepthM() * T_lm.
std::span<const double> mantleStokesDynamicTopographyKernels();

// Equivalent integrated buoyancy column depth D_layer = R_p * ∫_a^1 f_b(x) dx (m)
// for the 2-layer mantle buoyancy profile (~938 km).
double mantleStokesBuoyancyLayerDepthM();

// Analytical benchmark helper: dimensionless surface dynamic topography admittance kernel H_l
// for a single parabolic buoyancy shell on [baseRadius, 1] in a 2-layer free-slip spherical shell
// with viscosity ratio lowerViscosityRatio = η_lower / η_upper (Hager & Richards 1989 Fig. 2).
double mantleStokesShellDynamicKernel(int degree, double lowerViscosityRatio, double baseRadius);

} // namespace derivean::mantle
