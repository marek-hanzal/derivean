#pragma once

namespace derivean::sim {

inline constexpr double CrustHydrationDepthM = 2000.0; // connected volcanic and sheeted-dike section, Alt et al. (1996)
inline constexpr double HydratedBasaltWaterFraction = 0.015; // mass fraction, Carlson (2003), credits/planet.md

struct CrustHydration {
    double capacityKg{};       // bound water capacity of the connected basalt
    double reactedFraction{};  // fraction of vacant capacity reached in this interval
};

// The caller supplies actual liquid contact with exposed solid basalt,
// spends its available water on uptake, and retains the bound water in rock.
CrustHydration crustHydration(double contactPressurePa, double surfaceKelvin, double basalKelvin,
                              double basaltThicknessM, double wettedYears, double areaM2);

} // namespace derivean::sim
