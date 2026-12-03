#pragma once

#include "material/constant/Materials.hpp"
#include "geometry/type/Vec3.hpp"

#include <cstdint>

namespace derivean::sim {

double seedPrimitiveSilica(uint64_t seed);
double primordialMeltFraction(double surfaceKelvin);
double primordialMeltSilica(double primitiveSilica, double meltFraction);
double primordialMeltExposure(double meltFraction);
double chamberMeltSilica(double primitiveSilica, double basaltM3, double felsicM3,
                         double mantleAnomalyK, bool volcanicArc,
                         double solvedMeltFraction = -1.0, double activeFelsicMeltM3 = 0.0);
material::Material volcanicRock(double silicaMassFraction);

} // namespace derivean::sim
