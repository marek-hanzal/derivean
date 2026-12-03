#pragma once

#include "mantle/constant/Mantle.hpp"

namespace derivean::mantle {

double shallowMeltFraction(double potentialKelvin);          // mass-weighted melt fraction in 0..242 km shallow upper mantle
double mantleSolidFraction(double potentialKelvin);          // 1 - shallow melt convection lock-up transition
double mantleEnthalpyJm2(double potentialKelvin);
double mantlePotentialFromEnthalpy(double enthalpyJm2);
double mantleMeltMassKgM2(double potentialKelvin);
double mantleSolidMassKgM2(double potentialKelvin);
double mantleSolidViscosityRatio(double potentialKelvin);    // relative to the reference mantle potential temperature
double mantleConvectionSpeed(double potentialKelvin, double surfaceKelvin); // coherent solid-mantle flow in m/yr
double mantleBoundaryDepth(double potentialKelvin, double surfaceKelvin, double mobileShare = 1.0); // m below conductive lid

} // namespace derivean::mantle
