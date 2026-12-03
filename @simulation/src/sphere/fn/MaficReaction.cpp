// The published density table and its contraction interpolants share their pressure and temperature axes (290 lines).
#include "sphere/fn/MaficReaction.hpp"

#include "mantle/constant/Mantle.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numeric>

namespace derivean::sim {
namespace {

inline double flerp(double a, double b, double t) { return std::fma(t, b - a, a); }

constexpr double PressureStepPa = 1.0e8;
constexpr double TemperatureStartK = 300.0;
constexpr double TemperatureStepK = 50.0;
constexpr int PressureSamples = 61;
constexpr int TemperatureSamples = 31;

// Davies et al. (2024), data DOI 10.5281/zenodo.13960492, CC BY 4.0.
// Morgan et al. (2025), §2.2, describes the Perple_X bulk compositions
// and thermodynamic data. From seis_tables.tar.gz, SHA-256
// f5592e5f2ef6bf1f1e43ce0f2d7f25f556325f373d55c349e643892c9924e0df.
// Match rows of seis_tables/crust_anelastic_properties.dat and
// seis_tables/lhz_anelastic_properties.dat by [Pa, K] in columns 1–2.
// Subtract column 8 (MORB minus lherzolite), round to nearest kg/m³,
// and retain 0–6 GPa by 0.1 GPa and 300–1800 K by 50 K.
// Rows are increasing pressure; columns are increasing temperature.
constexpr std::int16_t DryDensityContrast[PressureSamples][TemperatureSamples] = {
    {-92, -100, -108, -224, -223, -222, -221, -220, -219, -217, -216, -215, -214, -242, -241, -239, -237, -235, -233, -231, -230, -207, -203, -202, -200, -198, -196, -194, -192, -191, -189},
    {-30, -63, -81, -98, -222, -221, -197, -222, -221, -220, -219, -218, -216, -215, -215, -213, -211, -210, -209, -208, -207, -204, -203, -200, -200, -197, -195, -193, -191, -189, -188},
    {-13, -19, -26, -62, -90, -224, -222, -222, -220, -219, -218, -216, -215, -214, -213, -212, -209, -209, -207, -206, -208, -203, -196, -199, -196, -194, -194, -187, -190, -188, -186},
    {130, -20, -27, -28, -48, -75, -221, -219, -219, -219, -215, -214, -214, -212, -213, -211, -208, -207, -205, -203, -206, -202, -198, -193, -190, -182, -193, -183, -189, -187, -185},
    {105, 104, -14, -16, -31, -36, -46, -157, -219, -219, -214, -213, -211, -210, -212, -209, -205, -205, -204, -202, -197, -199, -188, -181, -186, -192, -191, -180, -187, -185, -183},
    {106, 104, 103, 37, 2, 1, 4, -35, -225, -154, -212, -211, -210, -208, -207, -206, -204, -204, -203, -202, -199, -199, -188, -181, -188, -177, -190, -177, -185, -182, -178},
    {108, 105, 104, 103, 32, 16, 7, 0, -26, -163, -208, -209, -208, -208, -206, -203, -202, -202, -202, -200, -196, -199, -183, -198, -168, -175, -188, -174, -182, -163, -171},
    {108, 105, 104, 104, 104, 24, 26, 22, 10, 1, -110, -140, -204, -205, -203, -202, -200, -201, -197, -198, -194, -186, -179, -191, -189, -176, -186, -169, -175, -173, -166},
    {109, 107, 107, 106, 105, 105, 22, 18, 10, 17, -30, -115, -88, -108, -151, -237, -202, -197, -196, -196, -190, -193, -178, -189, -188, -185, -171, -168, -176, -162, -156},
    {109, 107, 107, 106, 105, 105, 106, 30, 24, 26, 12, -14, -59, -119, -109, -116, -127, -182, -220, -220, -207, -195, -193, -184, -183, -168, -166, -168, -161, -157, -149},
    {111, 110, 109, 109, 109, 107, 107, 109, 59, 52, 35, 5, -34, -56, -61, -127, -122, -112, -121, -161, -176, -176, -195, -188, -181, -171, -166, -158, -150, -151, -152},
    {111, 110, 110, 109, 109, 107, 107, 110, 113, 77, 70, 55, 22, -38, -42, -49, -72, -128, -129, -112, -130, -140, -176, -171, -161, -159, -155, -155, -156, -157, -157},
    {105, 110, 110, 110, 109, 109, 110, 113, 114, 105, 80, 81, 67, 40, -34, -35, -38, -45, -68, -133, -136, -140, -147, -154, -169, -164, -163, -162, -162, -162, -162},
    {105, 111, 110, 110, 109, 110, 110, 113, 115, 93, 93, 93, 73, 58, 23, -17, -21, -29, -36, -39, -64, -107, -142, -150, -158, -166, -165, -164, -163, -162, -161},
    {100, 107, 112, 112, 113, 113, 114, 115, 97, 93, 93, 93, 94, 79, 65, 6, -18, -11, -6, -18, -19, -28, -60, -126, -152, -162, -164, -163, -162, -161, -160},
    {101, 93, 109, 112, 113, 113, 111, 98, 93, 94, 94, 94, 94, 94, 93, 71, 29, 1, -8, -6, 7, -4, -12, -20, -22, -86, -116, -157, -154, -150, -145},
    {87, 93, 98, 108, 109, 108, 98, 94, 94, 94, 94, 94, 94, 94, 94, 92, 91, 35, 26, 9, 15, 20, 11, 0, -5, -13, -39, -84, -124, -134, -130},
    {87, 93, 98, 108, 109, 108, 94, 94, 94, 94, 94, 94, 94, 94, 94, 93, 91, 88, 51, 32, 23, 21, 34, 23, 15, 9, 0, -5, -41, -78, -114},
    {88, 92, 94, 96, 95, 93, 94, 94, 94, 94, 94, 95, 95, 95, 95, 93, 92, 88, 84, 76, 56, 43, 41, 38, 36, 28, 22, 11, 4, -10, -57},
    {88, 90, 90, 91, 92, 93, 94, 94, 94, 94, 94, 95, 95, 95, 95, 94, 93, 90, 86, 82, 77, 77, 63, 52, 49, 51, 41, 32, 23, 16, 8},
    {89, 90, 90, 91, 94, 94, 94, 94, 95, 95, 95, 95, 95, 95, 95, 94, 94, 90, 88, 84, 80, 77, 76, 76, 70, 64, 63, 71, 42, 35, 27},
    {89, 90, 90, 91, 94, 94, 94, 94, 95, 95, 95, 95, 96, 95, 95, 95, 94, 92, 89, 86, 82, 79, 76, 76, 77, 76, 77, 73, 65, 53, 45},
    {89, 91, 92, 93, 94, 94, 95, 95, 95, 95, 95, 95, 96, 96, 96, 95, 96, 94, 91, 88, 85, 80, 77, 76, 77, 77, 78, 78, 79, 71, 65},
    {90, 91, 92, 93, 95, 95, 95, 95, 95, 95, 96, 96, 96, 96, 96, 96, 96, 93, 93, 89, 87, 83, 78, 77, 75, 76, 77, 77, 78, 78, 74},
    {90, 91, 93, 94, 95, 95, 95, 95, 95, 96, 96, 96, 96, 96, 97, 96, 96, 93, 92, 91, 87, 85, 81, 77, 78, 78, 77, 77, 77, 78, 75},
    {90, 100, 102, 105, 105, 106, 107, 107, 108, 96, 96, 96, 97, 97, 97, 97, 97, 94, 93, 91, 88, 85, 82, 78, 77, 78, 77, 76, 76, 77, 77},
    {98, 100, 103, 105, 105, 106, 107, 107, 108, 109, 110, 111, 97, 97, 98, 97, 97, 96, 94, 92, 89, 86, 83, 80, 78, 78, 74, 75, 75, 75, 76},
    {99, 101, 104, 105, 106, 106, 107, 108, 108, 110, 110, 112, 113, 114, 116, 98, 98, 97, 96, 93, 91, 88, 85, 80, 81, 79, 74, 77, 74, 74, 75},
    {99, 101, 104, 105, 106, 106, 107, 108, 109, 110, 111, 112, 114, 115, 117, 118, 120, 98, 97, 95, 92, 89, 87, 82, 80, 79, 74, 78, 74, 74, 74},
    {100, 103, 104, 105, 106, 107, 107, 108, 109, 110, 111, 113, 114, 116, 117, 120, 121, 123, 98, 96, 93, 90, 88, 84, 81, 77, 75, 77, 73, 73, 73},
    {100, 103, 104, 105, 106, 107, 107, 108, 109, 111, 112, 114, 115, 116, 118, 120, 122, 124, 125, 125, 94, 92, 89, 86, 83, 79, 75, 78, 73, 73, 72},
    {100, 104, 104, 105, 106, 107, 107, 108, 109, 111, 112, 114, 116, 117, 119, 121, 123, 125, 126, 125, 123, 93, 90, 87, 84, 80, 76, 75, 73, 73, 72},
    {100, 104, 104, 105, 106, 107, 107, 108, 110, 111, 112, 115, 117, 118, 120, 123, 124, 126, 127, 126, 124, 122, 92, 89, 86, 83, 77, 76, 74, 73, 72},
    {102, 104, 104, 105, 106, 107, 108, 109, 110, 111, 113, 116, 118, 119, 122, 124, 125, 127, 128, 126, 125, 123, 121, 119, 87, 85, 80, 77, 74, 73, 72},
    {102, 104, 104, 105, 106, 107, 108, 109, 111, 113, 113, 116, 119, 119, 123, 125, 126, 127, 128, 127, 125, 124, 123, 120, 120, 86, 82, 81, 74, 73, 72},
    {102, 104, 104, 105, 106, 107, 108, 109, 110, 113, 114, 116, 118, 120, 124, 125, 127, 128, 128, 127, 125, 124, 123, 121, 119, 117, 84, 80, 75, 74, 73},
    {102, 104, 104, 105, 106, 107, 108, 109, 111, 113, 114, 117, 119, 121, 124, 126, 128, 129, 128, 127, 126, 125, 124, 121, 120, 118, 116, 82, 76, 74, 73},
    {103, 104, 104, 105, 106, 108, 109, 110, 111, 113, 115, 117, 121, 122, 125, 127, 130, 129, 129, 128, 127, 125, 123, 122, 120, 119, 117, 116, 79, 75, 74},
    {103, 104, 104, 105, 106, 108, 109, 110, 111, 114, 115, 119, 122, 123, 126, 128, 130, 129, 129, 128, 126, 126, 125, 123, 122, 120, 117, 118, 114, 76, 74},
    {103, 104, 104, 105, 106, 108, 109, 110, 112, 115, 116, 119, 122, 124, 127, 130, 130, 129, 129, 128, 126, 126, 124, 123, 121, 120, 118, 117, 115, 113, 75},
    {103, 104, 104, 105, 106, 108, 109, 110, 112, 115, 117, 120, 123, 125, 128, 130, 130, 129, 129, 129, 127, 127, 124, 124, 121, 120, 119, 117, 116, 114, 112},
    {103, 104, 104, 106, 107, 108, 110, 111, 113, 115, 118, 122, 124, 126, 130, 130, 130, 130, 129, 129, 128, 127, 126, 124, 123, 122, 120, 119, 117, 115, 113},
    {103, 104, 104, 106, 107, 108, 110, 111, 113, 117, 119, 123, 125, 128, 130, 130, 130, 129, 129, 128, 127, 127, 125, 125, 123, 121, 121, 120, 118, 116, 115},
    {103, 104, 104, 106, 107, 108, 110, 111, 114, 116, 119, 122, 126, 129, 130, 130, 129, 129, 129, 129, 129, 128, 126, 126, 123, 122, 121, 119, 118, 116, 115},
    {103, 104, 105, 106, 107, 109, 111, 113, 114, 117, 121, 124, 127, 130, 130, 130, 130, 130, 129, 129, 128, 127, 127, 126, 124, 123, 122, 120, 119, 117, 116},
    {103, 104, 105, 106, 107, 109, 111, 113, 116, 118, 122, 125, 128, 130, 130, 130, 130, 130, 129, 129, 128, 127, 127, 126, 125, 123, 122, 120, 119, 118, 116},
    {93, 104, 105, 106, 107, 109, 111, 113, 117, 120, 122, 126, 129, 130, 130, 130, 130, 129, 130, 129, 128, 128, 127, 126, 126, 124, 123, 121, 120, 118, 117},
    {93, 104, 105, 106, 107, 109, 111, 113, 117, 121, 123, 127, 129, 130, 130, 130, 130, 129, 130, 129, 129, 128, 127, 127, 125, 124, 123, 122, 120, 119, 117},
    {93, 94, 105, 106, 108, 110, 112, 115, 118, 122, 124, 128, 129, 129, 130, 129, 130, 129, 129, 130, 129, 128, 128, 127, 126, 125, 124, 122, 121, 120, 118},
    {93, 94, 95, 106, 108, 110, 112, 115, 119, 122, 125, 129, 129, 129, 130, 129, 130, 130, 130, 130, 129, 129, 129, 127, 126, 125, 125, 123, 122, 121, 119},
    {93, 94, 95, 106, 108, 110, 112, 115, 119, 122, 126, 129, 129, 129, 130, 130, 130, 130, 130, 129, 129, 129, 128, 128, 127, 126, 125, 124, 123, 122, 120},
    {93, 94, 95, 96, 108, 110, 112, 115, 118, 123, 127, 129, 129, 129, 129, 130, 130, 130, 130, 129, 129, 129, 128, 128, 128, 127, 126, 124, 123, 122, 121},
    {93, 94, 95, 97, 98, 111, 114, 117, 120, 124, 128, 129, 129, 129, 129, 129, 130, 130, 130, 130, 129, 129, 129, 129, 128, 127, 126, 125, 124, 123, 122},
    {93, 94, 95, 96, 98, 101, 114, 117, 121, 125, 128, 129, 129, 129, 129, 129, 129, 130, 130, 130, 129, 129, 128, 129, 127, 127, 127, 125, 125, 124, 122},
    {93, 94, 95, 96, 98, 101, 114, 117, 122, 126, 128, 128, 129, 129, 129, 129, 129, 130, 130, 129, 129, 129, 129, 129, 129, 128, 127, 126, 125, 124, 123},
    {93, 94, 95, 96, 98, 101, 104, 117, 122, 128, 128, 128, 129, 129, 129, 129, 129, 129, 130, 129, 129, 129, 129, 129, 129, 127, 127, 126, 126, 125, 123},
    {93, 94, 95, 97, 99, 103, 106, 121, 122, 128, 128, 128, 129, 129, 129, 129, 129, 129, 129, 129, 129, 129, 129, 129, 129, 128, 128, 126, 126, 125, 124},
    {93, 94, 95, 97, 99, 102, 106, 111, 122, 128, 128, 128, 128, 129, 129, 129, 129, 129, 129, 129, 129, 129, 129, 129, 128, 128, 128, 126, 126, 126, 125},
    {93, 94, 95, 97, 99, 102, 106, 111, 126, 127, 128, 128, 128, 129, 129, 129, 129, 129, 129, 129, 130, 129, 129, 129, 129, 129, 128, 127, 127, 126, 125},
    {92, 94, 95, 97, 99, 102, 106, 111, 118, 127, 128, 128, 128, 128, 129, 129, 129, 129, 129, 129, 129, 129, 129, 129, 129, 129, 129, 128, 127, 126, 126},
    {92, 94, 95, 98, 101, 104, 109, 115, 118, 127, 128, 128, 128, 128, 129, 129, 129, 129, 129, 129, 129, 129, 129, 129, 129, 129, 129, 128, 128, 127, 126},
};

double temperatureCoordinate(double kelvin) {
    return std::clamp((kelvin - TemperatureStartK) / TemperatureStepK, 0.0, double(TemperatureSamples - 1));
}

double dryDensityContrastAt(double pressurePa, int column, double weight) {
    const double p = std::clamp(pressurePa / PressureStepPa, 0.0, double(PressureSamples - 1));
    const int row = std::min(int(p), PressureSamples - 2);
    const auto at = [&](int pressureIndex) {
        return flerp(double(DryDensityContrast[pressureIndex][column]),
                         double(DryDensityContrast[pressureIndex][column + 1]), weight);
    };
    return flerp(at(row), at(row + 1), p - row);
}

double equilibriumContractionShare(double pressurePa, int temperatureColumn, double temperatureWeight) {
    // Preserve the model's density datum while taking the same-P/T contrast
    // from the table. The two retained volumes mix at fixed basalt mass.
    const double density = mantle::MantleDensity + dryDensityContrastAt(pressurePa, temperatureColumn, temperatureWeight);
    return std::clamp((1.0 - BasaltDensity / density) / (1.0 - EclogiteThicknessRatio), 0.0, 1.0);
}

// Petersen et al. (2021), Data Set S1, DOI 10.5281/zenodo.4670347.
// Match the saturated MORB neutral boundary by shifting the dry curve in
// pressure. The shape of the dry curve approximates both branches.
struct PressureShift {
    double kelvin, pressurePa;
};
constexpr std::array SaturatedShifts{PressureShift{773.0, 5.4e9}, PressureShift{823.15, 1.45e9},
    PressureShift{873.15, 0.78e9}, PressureShift{923.15, 0.20e9}, PressureShift{973.15, 0.09e9},
    PressureShift{1073.15, 0.10e9}, PressureShift{1173.15, 0.03e9}};
constexpr double WetActivationSpanK = 150.0;

double wetOnsetK(bool shallow) { return shallow ? 423.15 : 673.15; }

double saturatedPressureShiftPa(double kelvin) {
    if (kelvin <= SaturatedShifts.front().kelvin) return SaturatedShifts.front().pressurePa;
    for (std::size_t i = 1; i < SaturatedShifts.size(); ++i) {
        const auto [lowK, lowPa] = SaturatedShifts[i - 1];
        const auto [highK, highPa] = SaturatedShifts[i];
        if (kelvin <= highK) return flerp(lowPa, highPa, (kelvin - lowK) / (highK - lowK));
    }
    return SaturatedShifts.back().pressurePa;
}

double saturatedContraction(double shiftedPa, double kelvin, double onsetK) {
    const double gate = std::clamp((kelvin - onsetK) / WetActivationSpanK, 0.0, 1.0);
    if (gate <= 0.0) return 0.0;
    const double t = temperatureCoordinate(kelvin);
    const int column = std::min(int(t), TemperatureSamples - 2);
    return gate * equilibriumContractionShare(shiftedPa, column, t - column);
}

} // namespace

MaficReactionCurve maficReactionCurve(double kelvin, double hydratedFraction, bool shallowHydration) {
    if (!std::isfinite(kelvin) || !std::isfinite(hydratedFraction)) return {};
    const double t = temperatureCoordinate(kelvin);
    const int column = std::min(int(t), TemperatureSamples - 2);
    const double hydrated = std::clamp(hydratedFraction, 0.0, 1.0);
    const double dryGate = hydrated < 1.0 ? std::clamp((kelvin - 873.15) / 200.0, 0.0, 1.0) : 0.0;
    const double onset = wetOnsetK(shallowHydration);
    const double wetGate = hydrated > 0.0 ? std::clamp((kelvin - onset) / WetActivationSpanK, 0.0, 1.0) : 0.0;
    const double shift = wetGate > 0.0 ? saturatedPressureShiftPa(kelvin) : 0.0;
    return {column, t - column, hydrated, dryGate, wetGate, shift};
}

double maficReactionFraction(double pressurePa, const MaficReactionCurve& curve) {
    if (!(pressurePa > MaficReactionOnsetPa) || !std::isfinite(pressurePa)) return 0.0;
    // The reduced compact phase represents deep metamorphism. Use the
    // 15–30 km chlorite reaction interval of Ahrens & Schubert (1975)
    // as the shallow limit, expressed as original basalt overburden.
    const double confinement = std::min(1.0, (pressurePa - MaficReactionOnsetPa) / MaficReactionOnsetPa);

    // Keep kinetic accessibility separate from equilibrium stability.
    // Ahrens & Schubert (1975), credits/planet.md. Dry diffusion needs
    // more heat than reactions along hydrous grain boundaries.
    const auto equilibrium = [&](double pressure) {
        return equilibriumContractionShare(pressure, curve.temperatureColumn, curve.temperatureWeight);
    };
    const double dry = curve.dryGate > 0.0 ? curve.dryGate * equilibrium(pressurePa) : 0.0;
    if (curve.hydrated == 0.0) return confinement * dry;
    const double wet = curve.wetGate > 0.0 ? curve.wetGate * equilibrium(pressurePa - curve.wetPressureShiftPa) : 0.0;
    return confinement * flerp(dry, wet, curve.hydrated);
}

double maficReactionFraction(double pressurePa, double kelvin, double hydratedFraction, bool shallowHydration) {
    if (!(pressurePa > MaficReactionOnsetPa) || !std::isfinite(pressurePa)) return 0.0;
    return maficReactionFraction(pressurePa, maficReactionCurve(kelvin, hydratedFraction, shallowHydration));
}

double maficEquilibriumDensityKgM3(double pressurePa, double kelvin) {
    if (!std::isfinite(pressurePa) || !std::isfinite(kelvin)) return BasaltDensity;
    const double t = temperatureCoordinate(kelvin);
    const int column = std::min(int(t), TemperatureSamples - 2);
    return mantle::MantleDensity + dryDensityContrastAt(pressurePa, column, t - column);
}

double maficEffectiveDensityKgM3(double pressurePa, double kelvin,
                                 double hydratedFraction, bool shallowHydration) {
    if (!(pressurePa > MaficGarnetOnsetPa) || !std::isfinite(pressurePa) || !std::isfinite(kelvin))
        return BasaltDensity;
    const double reaction = maficReactionFraction(pressurePa, kelvin, hydratedFraction, shallowHydration);
    if (!(reaction > 0.0)) return BasaltDensity;
    const double blend = std::min(1.0, (pressurePa - MaficGarnetOnsetPa) / MaficGarnetRampPa);
    return BasaltDensity / std::fma(reaction * blend, EclogiteThicknessRatio - 1.0, 1.0);
}

void blendHydratedMaficDepth(double topPa, double basePa, double topK, double baseK,
                            double hydratedFraction, bool shallowHydration, double nearBurialPa,
                            double burialStepPa, std::span<double> averages) {
    if (averages.empty() || !(hydratedFraction > 0.0) || !std::isfinite(hydratedFraction) ||
        !std::isfinite(topPa) || !std::isfinite(basePa) || !std::isfinite(topK) || !std::isfinite(baseK) ||
        !std::isfinite(nearBurialPa) || !std::isfinite(burialStepPa))
        return;
    const double hyd = std::min(1.0, hydratedFraction);
    const double onset = wetOnsetK(shallowHydration);
    constexpr std::size_t MaxTemperatureCuts = TemperatureSamples + SaturatedShifts.size() + 4;
    std::array<double, MaxTemperatureCuts> cuts{0.0, 1.0};
    std::size_t count = 2;
    const auto splitTemperature = [&](double kelvin) {
        if (std::min(topK, baseK) < kelvin && kelvin < std::max(topK, baseK))
            cuts[count++] = (kelvin - topK) / (baseK - topK);
    };
    splitTemperature(onset);
    splitTemperature(onset + WetActivationSpanK);
    for (const auto& shift : SaturatedShifts) splitTemperature(shift.kelvin);
    const int firstKnot = int(std::clamp(std::ceil((std::min(topK, baseK) - TemperatureStartK) / TemperatureStepK),
                                        0.0, double(TemperatureSamples)));
    const int lastKnot = int(std::clamp(std::floor((std::max(topK, baseK) - TemperatureStartK) / TemperatureStepK),
                                       -1.0, double(TemperatureSamples - 1)));
    for (int i = firstKnot; i <= lastKnot; ++i) splitTemperature(TemperatureStartK + i * TemperatureStepK);
    std::sort(cuts.begin(), cuts.begin() + count);

    struct Depth {
        double massShare, kelvin, pressurePa, shiftedPa;
    };
    std::array<Depth, MaxTemperatureCuts> points;
    for (std::size_t i = 0; i < count; ++i) {
        const double kelvin = flerp(topK, baseK, cuts[i]);
        const double pressure = flerp(topPa, basePa, cuts[i]);
        points[i] = {cuts[i], kelvin, pressure, pressure - saturatedPressureShiftPa(kelvin)};
    }

    // Inside a temperature segment the pressure shift is linear. Split at
    // every native pressure knot it crosses, including the table clamps.
    // Two-point Gauss–Legendre then integrates each smooth piece (Temme,
    // credits/numerics.md). The published axes bound the number of cuts.
    constexpr double GaussOffset = 0.5773502691896258;
    for (std::size_t j = 0; j < averages.size(); ++j) {
        const double burial = nearBurialPa + j * burialStepPa;
        double wet = 0.0;
        for (std::size_t i = 1; i < count; ++i) {
            const auto& a = points[i - 1];
            const auto& b = points[i];
            const double width = b.massShare - a.massShare;
            const double firstPa = a.pressurePa + burial, lastPa = b.pressurePa + burial;
            if (width <= 0.0 || std::max(a.kelvin, b.kelvin) <= onset ||
                std::max(firstPa, lastPa) <= MaficReactionOnsetPa) continue;
            const double firstWet = a.shiftedPa + burial, lastWet = b.shiftedPa + burial;
            std::array<double, PressureSamples + 4> pressureCuts;
            pressureCuts[0] = 0.0;
            pressureCuts[1] = 1.0;
            std::size_t spans = 2;
            const auto splitPressure = [&](double from, double to, double knot) {
                if (std::min(from, to) < knot && knot < std::max(from, to))
                    pressureCuts[spans++] = (knot - from) / (to - from);
            };
            splitPressure(firstPa, lastPa, MaficReactionOnsetPa);
            splitPressure(firstPa, lastPa, 2.0 * MaficReactionOnsetPa);
            const int first = int(std::clamp(std::ceil(std::min(firstWet, lastWet) / PressureStepPa),
                                             0.0, double(PressureSamples)));
            const int last = int(std::clamp(std::floor(std::max(firstWet, lastWet) / PressureStepPa),
                                            -1.0, double(PressureSamples - 1)));
            for (int p = first; p <= last; ++p) splitPressure(firstWet, lastWet, p * PressureStepPa);
            std::sort(pressureCuts.begin(), pressureCuts.begin() + spans);
            const auto sample = [&](double f) {
                const double excess = flerp(firstPa, lastPa, f) - MaficReactionOnsetPa;
                const double confinement = std::clamp(excess / MaficReactionOnsetPa, 0.0, 1.0);
                return confinement * saturatedContraction(flerp(firstWet, lastWet, f),
                                                           flerp(a.kelvin, b.kelvin, f), onset);
            };
            double integrated = 0.0;
            for (std::size_t p = 1; p < spans; ++p) {
                const double lo = pressureCuts[p - 1], hi = pressureCuts[p];
                const double mid = std::midpoint(lo, hi), half = 0.5 * (hi - lo);
                integrated += half * (sample(mid - half * GaussOffset) + sample(mid + half * GaussOffset));
            }
            wet += width * integrated;
        }
        wet = std::clamp(wet, 0.0, 1.0);
        averages[j] = hyd == 1.0 ? wet : flerp(averages[j], wet, hyd);
    }
}

} // namespace derivean::sim
