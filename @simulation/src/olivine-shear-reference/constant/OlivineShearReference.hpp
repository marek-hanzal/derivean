#pragma once

#include <numbers>

namespace derivean::simulation::olivineShearReference {

// Demouchy et al. (2023), Table 1, CMT16-6 SIII: early deformation of polycrystalline San Carlos olivine.
inline constexpr double olivineCompressionDifferentialStressPascals = 80e6;
inline constexpr double olivineCompressionConfiningPressurePascals = 300e6;
inline constexpr double olivineCompressionTemperatureCelsius = 1000.0;
inline constexpr double olivineCompressionEquivalentStrainRatePerSecond = 1.9e-6;
inline constexpr double olivineCompressionFiniteStrain = 0.0011;

// Match the von Mises equivalent stress in the measured axisymmetric compression and in simple shear.
inline constexpr double olivineShearYieldProxyPascals = olivineCompressionDifferentialStressPascals / std::numbers::sqrt3;

} // namespace derivean::simulation::olivineShearReference
