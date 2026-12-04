#pragma once

#include "geometry/type/Vec3.hpp"
#include "ocean/constant/Salinity.hpp"
#include "ocean/type/OceanState.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include <span>

namespace derivean::core { class Workers; }
namespace derivean::grid { struct IcoGrid; }

namespace derivean::ocean {

inline constexpr double OceanMixedLayerDepthM = 60.0; // m, surface mixed-layer depth for air-sea / upwelling exchange

struct OceanSolveInput {
    const grid::IcoGrid& grid;
    std::span<const float> elevation;
    OceanState& ocean;
    std::span<const double> freshwaterLevel{};
    std::span<const float> precipitation{};
    std::span<const float> magmaShare{};
    std::span<const double> lavaVolumeM3{};
    double timeYears{};
    double omega{};
    double surfaceKelvin{};
    double boilingKelvin{};
    double surfacePressurePa{};
    radiation::DryGasColumn dryGases{};
};

// Abyssal deep-ocean temperature (K) coupled to surface temperature and salinity-dependent freezing/density.
double abyssalOceanKelvin(double surfaceKelvin, double boilingKelvin, double salinity = MatureSalinity);

// Radiative equilibrium sea surface temperature (K) before and after liquid limits.
double oceanTemperatureForInsolation(double cosLat, double surfaceKelvin);
double equilibriumOceanSst(double cosLat, double surfaceKelvin, double boilingKelvin,
                           double salinity = MatureSalinity);
// Held & Hou (1980), JAS 37(3), Eqs. 16-17: Hadley cell poleward extent
// phi_H = sqrt(5 g H Delta_H / (3 Omega^2 R_p^2)), bounded strictly by physical [0, pi/2].
double hadleyLatitudeRad(double omega);
geometry::Vec3 prevailingWind(geometry::Vec3 direction, double angularSpeed);
double oceanIceCover(double salinity, double surfaceKelvin);

// Solves steady-state wind-driven ocean gyres with westward intensification (Sverdrup 1947; Stommel 1948; Munk 1950),
// coastal & equatorial Ekman upwelling (Ekman 1905), and thermohaline overturning + coupled SST, salinity & sea ice
// (Stommel 1961; Millero 1978; Budyko 1969) directly on the planet's wet IcoGrid basins.
// Pass per-cell surface marine winds in `surfaceWind`, or an empty span to fall back to `prevailingWind`.
void solveOcean(const OceanSolveInput& input, std::span<const geometry::Vec3> surfaceWind = {},
                core::Workers* workers = nullptr);

} // namespace derivean::ocean
