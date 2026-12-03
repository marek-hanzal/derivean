#pragma once

#include "water/fn/Waves.hpp"

#include <array>
#include <cstddef>

namespace derivean::water {

inline constexpr double TwoPi = 6.28318530717958647692;
inline constexpr double Gravity = 9.80665;        // m/s^2
inline constexpr double SeaDensity = 1025.0;      // kg/m^3
inline constexpr double LoveFactor = 0.69;        // 1 + k2 - h2 (IERS Conventions)
inline constexpr double ShelfAmplification = 2.2; // realistic open-coast tidal amplification (~+-1.1 m spring)
inline constexpr std::size_t SwellBands = 2;
// Airy 1845: a sinusoid of amplitude A has variance A^2/2. Hs = 4 sqrt(variance).
inline constexpr double WaveHeightPerAmplitude = 2.8284271247461901;
inline constexpr std::array<double, WaveComponentCount> PhaseSeeds{0.41, 1.93, 3.17, 4.62, 5.81, 0.96};

inline double carrierPhase(const WaveComponent& wave, double x, double z, double time) {
    return (TwoPi / wave.wavelength) * (wave.dirX * x + wave.dirZ * z - wave.speed * time);
}

} // namespace derivean::water
