#pragma once

#include "sphere/type/SphereMantle.hpp"

#include <cstdint>
#include <vector>

namespace derivean::sim {

// Radiogenic + primordial mantle internal heat relative to present (~4x early Hadean -> ~1x at 4.6 Ga).
double radiogenicHeatAt(double timeYears);

// Seeds a primordial molten Hadean mantle from pure spherical-harmonic thermal fluctuations (zero Voronoi).
SphereMantle makeSphereMantle(uint64_t seed, double timeYears, int truncation = 21);

// Advances spherical mantle convection, Coriolis vortices, thermal blanketing, and slab cooling by `dtYears`.
// `blanketing` (0..1) represents insulating thick continental crust; `slabCooling` (>=0) represents cold
// subducting lithosphere; `torque` (1/yr²) represents lateral viscosity-gradient torque (∇η × v).
void stepSphereMantle(SphereMantle& mantle,
                      const std::vector<double>& blanketing,
                      const std::vector<double>& slabCooling,
                      const std::vector<double>& torque,
                      double timeYears,
                      double dtYears,
                      bool hasOcean);

// Smoothly samples mantle temperature anomaly, ECEF basal flow velocity, divergence and vorticity on S².
MantleSample sampleMantleAt(const SphereMantle& mantle, Vec3 unitDir);

} // namespace derivean::sim
