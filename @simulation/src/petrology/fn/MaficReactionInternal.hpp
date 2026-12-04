#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::petrology::detail {

inline double flerp(double a, double b, double t) { return std::fma(t, b - a, a); }

inline constexpr double PressureStepPa = 1.0e8;
inline constexpr double TemperatureStartK = 300.0;
inline constexpr double TemperatureStepK = 50.0;
inline constexpr int PressureSamples = 61;
inline constexpr int TemperatureSamples = 31;
inline constexpr double WetActivationSpanK = 150.0;

// Petersen et al. (2021), Data Set S1, DOI 10.5281/zenodo.4670347.
// Match the saturated MORB neutral boundary by shifting the dry curve in
// pressure. The shape of the dry curve approximates both branches.
struct PressureShift {
    double kelvin, pressurePa;
};

inline constexpr std::array SaturatedShifts{PressureShift{773.15, 5.4e9}, PressureShift{823.15, 1.45e9},
    PressureShift{873.15, 0.78e9}, PressureShift{923.15, 0.20e9}, PressureShift{973.15, 0.09e9},
    PressureShift{1073.15, 0.10e9}, PressureShift{1173.15, 0.03e9}};

inline double wetOnsetK(bool shallow) { return shallow ? 423.15 : 673.15; }

inline double temperatureCoordinate(double kelvin) {
    return std::clamp((kelvin - TemperatureStartK) / TemperatureStepK, 0.0, double(TemperatureSamples - 1));
}

inline double saturatedPressureShiftPa(double kelvin) {
    if (kelvin <= SaturatedShifts.front().kelvin) return SaturatedShifts.front().pressurePa;
    for (std::size_t i = 1; i < SaturatedShifts.size(); ++i) {
        const auto [lowK, lowPa] = SaturatedShifts[i - 1];
        const auto [highK, highPa] = SaturatedShifts[i];
        if (kelvin <= highK) return flerp(lowPa, highPa, (kelvin - lowK) / (highK - lowK));
    }
    return SaturatedShifts.back().pressurePa;
}

double equilibriumContractionShare(double pressurePa, int temperatureColumn, double temperatureWeight);

} // namespace derivean::petrology::detail
