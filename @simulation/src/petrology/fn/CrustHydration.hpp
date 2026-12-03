#pragma once

#include <algorithm>

namespace derivean::petrology {

inline constexpr double CrustHydrationDepthM = 2000.0; // connected volcanic and sheeted-dike section, Alt et al. (1996)
inline constexpr double HydratedBasaltWaterFraction = 0.015; // mass fraction, Carlson (2003), credits/planet.md
inline constexpr double HydrothermalKelvin = 673.15; // ~400 °C brittle-ductile hydrothermal circulation limit (Alt et al. 1996)
// Outer-rise bend-fault serpentinization zone below the 2 km sheeted-dike section
// (Ranero et al. 2003; Faccenda et al. 2009; van Keken et al. 2011, credits/planet.md).
inline constexpr double BendFaultHydrationDepthM = 3'000.0;
inline constexpr double SerpentiniteWaterFraction = 0.020; // 2.0 wt% H2O

// Smooth Ingebritsen & Manning (1999) permeability attenuation through overlying cover:
// k(z) / k0 = 1 / (1 + 0.25 * (z / 1 km)^3), C∞-smooth without arbitrary 1 km / 5 km cliffs.
inline constexpr double hydrothermalCoverAttenuation(double coverM) {
    const double zKm = std::max(0.0, coverM) * 1.0e-3;
    return 1.0 / (1.0 + 0.25 * zKm * zKm * zKm);
}

// Smooth outer-rise bend-fault serpentinization room below the upper hydrated basalt layer,
// shared across seafloor uptake (SphereCrustWater) and prograde dewatering (SphereCrust).
inline double bendFaultSerpentiniteDepthM(double lidM, double felsicM, double basaltM, double coverM,
                                          double surfaceK, double gradientKm, double damage,
                                          double coverAccess) {
    const double bendShare = std::clamp((damage - 0.35) / 0.65, 0.0, 1.0);
    // Smooth rigidity ramp over mature oceanic lithosphere (~25..45 km) and thin cover (< 8 km felsic).
    const double rigidShare = std::clamp((lidM - 25'000.0) / 20'000.0, 0.0, 1.0);
    const double oceanicShare = std::clamp(1.0 - felsicM / 8'000.0, 0.0, 1.0);
    const double effShare = bendShare * rigidShare * oceanicShare * std::clamp(coverAccess, 0.0, 1.0);
    if (effShare <= 0.0 || basaltM <= CrustHydrationDepthM) return 0.0;
    const double deepTopM = coverM + CrustHydrationDepthM;
    const double deepTopK = surfaceK + gradientKm * deepTopM;
    if (deepTopK >= HydrothermalKelvin) return 0.0;
    const double thermalRoom = gradientKm > 0.0
        ? (HydrothermalKelvin - deepTopK) / gradientKm : BendFaultHydrationDepthM;
    return std::min({std::max(0.0, lidM - deepTopM), thermalRoom, BendFaultHydrationDepthM * effShare});
}

struct CrustHydration {
    double capacityKg{};       // bound water capacity of the connected basalt
    double reactedFraction{};  // fraction of vacant capacity reached in this interval
};

// The caller supplies actual liquid contact with exposed solid basalt,
// spends its available water on uptake, and retains the bound water in rock.
CrustHydration crustHydration(double contactPressurePa, double surfaceKelvin, double basalKelvin,
                              double basaltThicknessM, double wettedYears, double areaM2);

} // namespace derivean::petrology
