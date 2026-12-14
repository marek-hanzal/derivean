#pragma once
#include "initial-planet/schema/Parameters.hpp"
#include <array>
#include <cmath>
#include <format>
#include <stdexcept>

namespace derivean::application::test::seededPlanet {
using Color = std::array<int, 3>;

struct Scale {
    const char* heading;
    double center;
    double radius;
    Color low;
    Color middle;
    Color high;
    bool emphasizeSmallChanges;
};

// Fixed diagnostic windows, independent of seed and angular resolution. Surface optics never use this palette.
inline constexpr Color blue{28, 91, 188};
inline constexpr Color ivory{242, 240, 224};
inline constexpr Color red{202, 47, 27};
inline constexpr std::array scales{
    Scale{"Železo   /   hm. %", 100 * simulation::initialPlanet::Parameters{}.ironMassFraction, 0.25, blue, ivory, red,
          true},
    Scale{"Tlak   /   GPa", 80, 80, {43, 27, 85}, {39, 154, 165}, {242, 242, 136}, false},
    Scale{"Změna tlaku   /   MPa", 0, 600, blue, ivory, red, true}};

inline Color colorFor(const Scale& scale, double value) {
    const double fraction = (value - scale.center) / scale.radius;
    if (!(std::abs(fraction) <= 1)) {
        throw std::runtime_error(
            std::format("{} value {} outside {} ± {}", scale.heading, value, scale.center, scale.radius));
    }
    const auto& end = fraction < 0 ? scale.low : scale.high;
    const double weight = scale.emphasizeSmallChanges ? std::sqrt(std::abs(fraction)) : std::abs(fraction);
    Color color{};
    for (std::size_t channel = 0; channel < color.size(); ++channel) {
        color[channel] = static_cast<int>(std::lround(std::lerp(scale.middle[channel], end[channel], weight)));
    }
    return color;
}
} // namespace derivean::application::test::seededPlanet
