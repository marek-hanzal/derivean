#pragma once
#include <array>
#include <cstdint>
#include <string>

namespace derivean::application::test {
struct ThermalPanel {
    std::uint64_t revision;
    double temperatureKelvin;
    double pressurePascals;
    double densityKilogramsPerCubicMeter;
    double liquidMassFraction;
    double liquidVolumeFraction;
    std::string composition;
};

[[nodiscard]] std::string thermalLabels(const std::array<ThermalPanel, 3>& panels);
} // namespace derivean::application::test
