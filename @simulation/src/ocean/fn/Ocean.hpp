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
    double dtSec{};                              // s, optional finite thermal evolution step (0 => default mixed-layer relaxation step)
    double ledgerSaltKg{-1.0};                   // kg, optional authoritative global marine salt ledger (>= 0 overrides scalar salinity * wetVol)
    std::span<const double> riverRunoffM3Yr{};   // m³/yr coastal river mouth freshwater discharge (optional)
    std::span<const double> ablationMeltM3Yr{};  // m³/yr glacial ablation meltwater / meltwater pulses (optional)
};

// Linearized UNESCO/TEOS-10 surface seawater density rho(T, S) in kg/m³ (IOC, SCOR & IAPSO 2010).
double seawaterDensityKgM3(double tempK, double salinityKgM3);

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

struct OceanTransectFlux {
    double volumeTransportM3S{}; // m³/s signed barotropic volume transport from side 1 -> side 2
    double heatFluxW{};          // W signed advective + eddy-diffusive heat transport (side 1 -> side 2)
    double saltFluxKgS{};        // kg/s signed advective + eddy-diffusive salt transport (side 1 -> side 2)
    int32_t wetEdges{};          // connected wet-to-wet edges crossing the transect
};

// Solves steady-state wind-driven ocean gyres with westward intensification (Sverdrup 1947; Stommel 1948; Munk 1950),
// Godfrey (1989) island-rule boundary streamfunctions, Patankar (1980) Peclet-limited advection-diffusion via
// Jacobi-BiCGSTAB (van der Vorst 1992), coastal & equatorial Ekman upwelling (Ekman 1905), and per-basin
// thermohaline overturning + coupled SST, salinity & sea ice (Stommel 1961; Millero 1978; Budyko 1969).
// Pass per-cell surface marine winds in `surfaceWind`, or an empty span to fall back to `prevailingWind`.
// Computes instantaneous redox diagnostics (deepVentilation, anoxiaIndex) without mutating persistent blackShaleDepositedM.
void solveOcean(const OceanSolveInput& input, std::span<const geometry::Vec3> surfaceWind = {},
                core::Workers* workers = nullptr);

struct BlackShaleDepositInput {
    const grid::IcoGrid& grid;
    std::span<const float> elevation;
    OceanState& ocean;                           // reads MarineBasinState only; appends persistent blackShaleDepositedM
    std::span<const double> freshwaterLevel{};
    std::span<const float> precipitation{};      // optional committed step annual precipitation
    std::span<const float> magmaShare{};         // optional committed magma share
    std::span<const double> lavaVolumeM3{};      // optional committed submarine lava volume
    double omega{};                              // rad/s planetary rotation rate at committed epoch
    double surfaceKelvin{};                      // K committed planetary surface temperature
    double boilingKelvin{};                      // K committed water boiling point
    double surfacePressurePa{};                  // Pa committed surface atmospheric pressure
    radiation::DryGasColumn dryGases{};          // Pa committed CO2 & O2 partial pressures
    double ledgerSaltKg{-1.0};                   // kg committed global marine salt ledger
    std::span<const double> riverRunoffM3Yr{};   // m³/yr committed step river mouth discharge (optional)
    std::span<const double> ablationMeltM3Yr{};  // m³/yr committed step glacial ablation meltwater (optional)
    double dtYears{};                            // yr committed geological step duration
};

// Committed-time geological owner for persistent seafloor black shale deposition (Weiss 1970;
// Demaison & Moore 1980; Jenkyns 2010). Evaluates equilibrium basin overturning, Ekman upwelling
// export productivity, and deep-ocean redox strictly from committed geological state.
void depositBlackShale(const BlackShaleDepositInput& input);

// Measures net volume, heat, and salt transport across all connected wet edges separating
// side 1 (`transectSides[c] == 1`) from side 2 (`transectSides[c] == 2`).
OceanTransectFlux measureOceanTransect(const grid::IcoGrid& grid,
                                       const OceanState& ocean,
                                       std::span<const float> elevation,
                                       std::span<const uint8_t> transectSides,
                                       std::span<const double> freshwaterLevel = {});

} // namespace derivean::ocean
