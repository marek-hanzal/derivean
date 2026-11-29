#pragma once

#include "material/constant/Materials.hpp"
#include "geometry/type/Vec3.hpp"

#include <cstdint>

namespace derivean::sim {

double seedPrimitiveSilica(uint64_t seed);
double primordialMeltFraction(double surfaceKelvin, double mantleAnomalyK);
double primordialMeltSilica(double primitiveSilica, double meltFraction);
double primordialMeltExposure(uint64_t seed, Vec3 unitDir, double meltFraction);
bool primordialMeltExposed(uint64_t seed, Vec3 unitDir, double meltFraction);
double primordialCrustDepth(double meltFraction);
double chamberMeltSilica(double primitiveSilica, double basaltM3, double felsicM3,
                         double mantleAnomalyK, bool volcanicArc);
Material volcanicRock(double silicaMassFraction);

} // namespace derivean::sim
