#pragma once

#include "planet/fn/SurfacePhase.hpp"

#include <cstddef>
#include <span>

namespace derivean::planet {

double mantleAnomalyAt(const Planet& planet, size_t cell);
double meanPositiveDrive(double a, double b);
double phaseSaturationPressure(double kelvin);
double condensationDrive(double t0, double t1, double p0, double p1);
void condenseSurfaceLiquid(Planet& planet, std::span<double> weights, double amount,
                           double poleEquatorSpanK, double meanRawOffset, double refElev, bool hasElev);
void evaporateSurfaceLiquid(Planet& planet, std::span<double> remaining, std::span<double> weights,
                            double amount, double roundoff);

} // namespace derivean::planet
