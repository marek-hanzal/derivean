#pragma once

#include "world-vector/schema/Vector3Double.hpp"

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
    world::Vector3Double waveVector{};
    double phaseRadians = 0.0;
    double amplitude = 0.0;
};

struct SeededSphericalField {
    static constexpr std::size_t waveCount = 24U;
    std::array<SphericalHarmonicWave, waveCount> waves{};

    [[nodiscard]] static SeededSphericalField build(std::uint64_t seed, std::uint64_t salt) noexcept {
        std::uint64_t state = seed ^ (salt * 0xD1B54A32D192ED03ULL);
        SeededSphericalField field{};
        constexpr std::array<double, 4> octaveFrequencies{2.2, 4.3, 8.1, 14.5};
        constexpr std::array<double, 4> octaveAmplitudes{0.48, 0.28, 0.16, 0.08};
        for (std::size_t index = 0U; index < waveCount; ++index) {
            const std::size_t octave = index / 6U;
            world::Vector3Double direction{nextUnitSigned(state), nextUnitSigned(state), nextUnitSigned(state)};
            const double length = std::sqrt(direction.coordinateX * direction.coordinateX +
                                            direction.coordinateY * direction.coordinateY +
                                            direction.coordinateZ * direction.coordinateZ);
            const double scale = (length > 1.0e-6) ? (octaveFrequencies[octave] / length) : octaveFrequencies[octave];
            field.waves[index] = SphericalHarmonicWave{
                .waveVector = {direction.coordinateX * scale, direction.coordinateY * scale,
                               direction.coordinateZ * scale},
                .phaseRadians = nextUnitSigned(state) * std::numbers::pi,
                .amplitude = octaveAmplitudes[octave] / 6.0,
            };
        }
        return field;
    }

    [[nodiscard]] double evaluate(const world::Vector3Double& unitDirection) const noexcept {
        double value = 0.0;
        for (const auto& wave : waves) {
            const double argument = unitDirection.coordinateX * wave.waveVector.coordinateX +
                                    unitDirection.coordinateY * wave.waveVector.coordinateY +
                                    unitDirection.coordinateZ * wave.waveVector.coordinateZ + wave.phaseRadians;
            value += wave.amplitude * std::sin(argument);
        }
        return value;
    }
};

} // namespace detail

} // namespace derivean::simulation::planetInitialization
