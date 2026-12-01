#pragma once

#include "sphere/type/SphereMantle.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::sim {

inline constexpr double MantleAnomalyLayerM = 60'000.0; // effective depth of the sublid thermal anomaly

struct MantleLidCooling {
    std::span<const double> conductance; // W/(m² K), local lid and sublid boundary in series
    double contrastKelvin{};           // bulk mantle minus surface temperature
};

// Radiogenic + primordial mantle internal heat relative to present (~4x early Hadean -> ~1x at 4.6 Ga).
double radiogenicHeatAt(double timeYears);

// Seeds spherical-harmonic thermal fluctuations in the primordial mantle.
SphereMantle makeSphereMantle(uint64_t seed, int truncation = 21);

// Sets the speed from the committed thermal state. Divergence scales with the same velocity.
void setMantleConvectionSpeed(SphereMantle& mantle, double speedMPerYear);

// Advances advective and mixing terms over coherent overturns. Local lid, slab cooling,
// and optional overlying plate velocity (Couette toroidal stirring) use elapsed years.
void stepSphereMantle(SphereMantle& mantle, MantleLidCooling cooling, const std::vector<double>& slabCooling,
                      double timeYears, double dtYears,
                      std::span<const double> plateVelEast = {},
                      std::span<const double> plateVelNorth = {});

// Samples mantle temperature anomaly, ECEF basal flow velocity and divergence on S².
MantleSample sampleMantleAt(const SphereMantle& mantle, Vec3 unitDir);
MantleSample sampleMantleAt(const SphereMantle& mantle, Vec3 unitDir, const MantleInterpolation& sample);

MantleInterpolation mantleInterpolation(const SpectralBasis& basis, Vec3 unitDir);
double interpolateMantle(const MantleInterpolation& sample, std::span<const double> field);

} // namespace derivean::sim
