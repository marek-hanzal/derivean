#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::planetInitialization {

namespace detail {

[[nodiscard]] constexpr std::uint64_t splitMix64Next(std::uint64_t& state) noexcept {
    state += 0x9E3779B97F4A7C15ULL;
    std::uint64_t mixed = state;
    mixed = (mixed ^ (mixed >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94D049BB133111EBULL;
    return mixed ^ (mixed >> 31U);
}

[[nodiscard]] inline double nextUnitSigned(std::uint64_t& state) noexcept {
    const std::uint64_t bits = splitMix64Next(state) >> 11U;
    return (static_cast<double>(bits) * (1.0 / 4503599627370496.0)) - 1.0;
}

struct SphericalHarmonicWave {
    core::Vector3Double waveVector{};
    double phaseRadians = 0.0;
    double sphericalMeanOffset = 0.0;
    double amplitude = 0.0;
};

struct SeededSphericalField {
    static constexpr std::size_t octaveCount = 7U;
    static constexpr std::size_t wavesPerOctave = 6U;
    static constexpr std::size_t waveCount = octaveCount * wavesPerOctave;
    std::array<SphericalHarmonicWave, waveCount> waves{};

    [[nodiscard]] static SeededSphericalField build(std::uint64_t seed, std::uint64_t salt) noexcept {
        std::uint64_t state = seed ^ (salt * 0xD1B54A32D192ED03ULL);
        SeededSphericalField field{};
        // Red convective accretion and magma-ocean heterogeneity spectrum (Deng et al. 2019; Elkins-Tanton 2008):
        // preserves coherent plate-scale l = 2..6 mantle driving power while shifting variance from smooth degree-2
        // ellipses into regional l = 3..8 arcs and k = 11..25 coastal irregularity (exact S^2 zero mean via j_0(k)).
        constexpr std::array<double, octaveCount> octaveFrequencies{1.85, 3.1, 4.8, 7.2, 11.0, 16.8, 25.0};
        constexpr std::array<double, octaveCount> octaveAmplitudes{0.32, 0.25, 0.18, 0.12, 0.07, 0.035, 0.025};
        for (std::size_t index = 0U; index < waveCount; ++index) {
            const std::size_t octave = index / wavesPerOctave;
            core::Vector3Double direction{nextUnitSigned(state), nextUnitSigned(state), nextUnitSigned(state)};
            const double length = std::sqrt(direction.coordinateX * direction.coordinateX +
                                            direction.coordinateY * direction.coordinateY +
                                            direction.coordinateZ * direction.coordinateZ);
            const double wavenumber = octaveFrequencies[octave];
            const double scale = (length > 1.0e-6) ? (wavenumber / length) : wavenumber;
            const double phase = nextUnitSigned(state) * std::numbers::pi;
            const double sphericalBesselZero = (wavenumber > 1.0e-9) ? (std::sin(wavenumber) / wavenumber) : 1.0;
            field.waves[index] = SphericalHarmonicWave{
                .waveVector = {direction.coordinateX * scale, direction.coordinateY * scale,
                               direction.coordinateZ * scale},
                .phaseRadians = phase,
                .sphericalMeanOffset = std::sin(phase) * sphericalBesselZero,
                .amplitude = octaveAmplitudes[octave] / static_cast<double>(wavesPerOctave),
            };
        }
        return field;
    }

    [[nodiscard]] double evaluate(const core::Vector3Double& unitDirection) const noexcept {
        double value = 0.0;
        for (const auto& wave : waves) {
            const double argument = unitDirection.coordinateX * wave.waveVector.coordinateX +
                                    unitDirection.coordinateY * wave.waveVector.coordinateY +
                                    unitDirection.coordinateZ * wave.waveVector.coordinateZ + wave.phaseRadians;
            value += wave.amplitude * (std::sin(argument) - wave.sphericalMeanOffset);
        }
        return value;
    }
};

} // namespace detail

} // namespace derivean::simulation::planetInitialization
