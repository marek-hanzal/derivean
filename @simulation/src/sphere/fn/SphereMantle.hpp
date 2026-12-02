#pragma once

#include "sphere/constant/Mantle.hpp"
#include "sphere/type/SphereMantle.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::sim {

class Workers;

struct MantleLidCooling {
    std::span<const double> conductance;           // W/(m² K), inverse series thermal resistance of crust + lithospheric lid
    double contrastKelvin{};                       // K, bulk mantle minus surface temperature
    double potentialKelvin{ReferenceMantleKelvin}; // K, bulk mantle potential temperature
    double surfaceKelvin{288.0};                   // K, global surface temperature
    bool magmaOceanClosed{true};                   // true once surface lid / shallow mantle locks up
    std::span<const double> crustalHeatFlux{};     // W/m², crustal radiogenic heat retained above mantle
};

// Radiogenic + primordial mantle internal heat relative to present (~4x early Hadean -> ~1x at 4.6 Ga).
double radiogenicHeatAt(double timeYears);

// Seeds spherical-harmonic thermal fluctuations in the primordial mantle.
SphereMantle makeSphereMantle(uint64_t seed, int truncation = 21);

// Computes physical Stokes-buoyancy velocity and divergence from the committed thermal field and viscosity.
void refreshMantleStokesVelocity(SphereMantle& mantle, double potentialKelvin, double surfaceKelvin);

// Rescales Stokes velocity linearly when only (potentialKelvin, surfaceKelvin) changed after stepSphereMantle,
// avoiding a redundant forward+inverse SHT pair (falls back to full solve if previous scale was zero).
void rescaleMantleStokesVelocity(SphereMantle& mantle, double potentialKelvin, double surfaceKelvin);

// Sets the speed from the committed thermal state (used by kinematic unit checks).
void setMantleConvectionSpeed(SphereMantle& mantle, double speedMPerYear);

// Advances advective and mixing terms over coherent overturns. Local lid, slab cooling,
// and optional overlying plate velocity (Couette toroidal stirring) use elapsed years.
void stepSphereMantle(SphereMantle& mantle, MantleLidCooling cooling, const std::vector<double>& slabCooling,
                      double timeYears, double dtYears,
                      std::span<const double> plateVelEast = {},
                      std::span<const double> plateVelNorth = {},
                      SpectralWorkspace* ws = nullptr,
                      Workers* workers = nullptr);

// Prepares cached ECEF velocities and polar-ring averages once per step for O(1) cell sampling.
MantleSampleCache prepareMantleSampleCache(const SphereMantle& mantle);

// Samples mantle temperature anomaly, ECEF basal flow velocity and divergence on S².
MantleSample sampleMantleAt(const SphereMantle& mantle, Vec3 unitDir);
MantleSample sampleMantleAt(const SphereMantle& mantle, Vec3 unitDir, const MantleInterpolation& sample);
MantleSample sampleMantleAt(const SphereMantle& mantle, Vec3 unitDir, const MantleInterpolation& sample,
                            const MantleSampleCache& cache);

MantleInterpolation mantleInterpolation(const SpectralBasis& basis, Vec3 unitDir);
double interpolateMantle(const MantleInterpolation& sample, std::span<const double> field);

} // namespace derivean::sim
