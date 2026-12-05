#pragma once

#include "radiation/fn/AirThermodynamics.hpp"

namespace derivean::glaciology {

// Atmospheric forcing shared identically with weather/fn/ClimateTemperature.cpp via
// radiation::environmentalAirState and ocean::oceanTemperatureForInsolation.
struct MassBalanceForcing {
    double surfaceKelvin{};
    double tropopauseKelvin{};
    double lapseKelvinPerM{};
    double refElevationM{};
    double surfaceThermalResponse{};
    bool hasOcean{false};
    double obliquityRad{0.4070205024184038}; // rad, secular mean obliquity 23.320556 deg (Berger 1978)
    double eccentricity{0.0};                // orbital eccentricity e for seasonal precession forcing
    double precessionPhaseRad{0.0};          // rad, climatic precession longitude varpi
};

struct SurfaceMassBalance {
    double iceSurfaceKelvin{};  // K, air temperature at ice surface z_bed + h_ice
    double snowAccumIceMYr{};   // m ice/yr, net snowfall accumulation after sublimation
    double ablationIceMYr{};    // m ice/yr, PDD + radiative melt loss (>= 0)
    double netBalanceIceMYr{};  // m ice/yr, snowAccumIceMYr - ablationIceMYr
};

// Builds the unified atmospheric forcing from planetary gas composition and surface state.
MassBalanceForcing buildMassBalanceForcing(double co2Bar, double oxygenBar, double surfacePressurePa,
                                           double surfaceKelvin, double tropopauseKelvin,
                                           double refElevationM, double surfaceThermalResponse,
                                           bool hasOcean,
                                           double obliquityRad = 0.4070205024184038,
                                           double eccentricity = 0.0,
                                           double precessionPhaseRad = 0.0);

// Unified bare-bed air temperature (K), matching weather/fn/ClimateTemperature.cpp (North 1975 + moist/dry lapse).
double bedSurfaceTemperatureK(double sinLat, double bedElevationM, double mantleTempK,
                              const MassBalanceForcing& forcing);

// Air temperature at the ice-sheet surface z_bed + h_ice using the unified environmental lapse rate.
double iceSurfaceTemperatureK(double bedTempK, double iceThicknessM, const MassBalanceForcing& forcing);

// Clausius-Clapeyron snowfall fallback (m w.e./yr) used only when spatial precipitation is absent or
// zeroed during a global Snowball state (Trenberth et al. 2007; Held & Soden 2006).
double fallbackPrecipitationMYr(double bedTempK);

// Annual ice-sheet surface mass balance in m ice/yr (Hock 2003; Paterson 1994; Cuffey & Paterson 2010 Ch. 5;
// seasonal/regional obliquity & climatic precession forcing per Berger 1978; Huybers 2006).
SurfaceMassBalance evaluateSurfaceMassBalance(double bedTempK, double iceThicknessM, double sinLat,
                                              double bedPrecipMYr, const MassBalanceForcing& forcing);

} // namespace derivean::glaciology
