#pragma once

#include "material/constant/ThermodynamicConstants.hpp"

namespace derivean::engine::ballisticVoxels {

// Minimum 0.25 m physical voxel edge, Stefan-Boltzmann constant, and Turcotte & Schubert (2014) silicate diffusivity.
inline constexpr double ballisticVoxelMinimumEdgeMeters = 0.25;
inline constexpr double stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth =
    simulation::material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
inline constexpr double silicateThermalDiffusivitySquareMetersPerSecond = 1.0e-6;
inline constexpr int maximumBallisticVoxelGranularReposeSteps = 4;

} // namespace derivean::engine::ballisticVoxels
