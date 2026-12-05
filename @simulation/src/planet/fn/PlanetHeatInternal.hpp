#pragma once

#include "carbon/fn/Carbon.hpp"
#include "geometry/constant/Sphere.hpp"
#include "mantle/fn/MantleWater.hpp"
#include "physics/constant/Water.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "radiation/fn/PlanetClouds.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include <algorithm>
#include <numbers>

namespace derivean::planet {

inline constexpr double HeatPlanetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
inline constexpr double HeatBar = 1e5;
inline constexpr double WaterToColumnMass = physics::LiquidEquivalentDensity / HeatPlanetArea;
inline constexpr double TripleKelvin = radiation::WaterTripleKelvin;
inline constexpr double IceHeatCapacity = 2100.0;    // J/(kg K)
inline constexpr double VaporHeatCapacity = 2000.0;  // J/(kg K)
inline constexpr double DryHeatCapacity = 1000.0;    // J/(kg K), N2/CO2/O2 sensible heat

inline double heatSmooth01(double x) {
    const double t = std::clamp(x, 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

inline radiation::DryGasColumn dryGases(const Planet& planet) {
    return {planet.state.co2Bar * HeatBar, planet.state.oxygenBar * HeatBar};
}

struct SurfaceColumn {
    radiation::DryGasColumn dry;
    double waterKgM2;
    double dissolvedCarbonKgM2;
    double interiorCondensedKgM2; // bound + slab + magmatic water sharing freshwater condensed enthalpy baseline
    double iceSheetKgM2;          // solid continental ice sheets carrying -L_f fusion enthalpy (Feistel & Wagner 2006)
    double freshwaterKgM2;        // inland freshwater stock freezing at 273.15 K
    double oceanSalinityKgM3;     // seawater salinity (kg/m^3) for Millero (1978) freezing-point depression
    bool magmaOceanOpen;
};

struct SurfacePartition {
    radiation::WaterPartition water;
    radiation::DryGasColumn dry;
    double mantleCarbonKgM2{};
};

double interiorFlux(double potentialKelvin, double surfaceKelvin, const rheology::LidConductance& lid, double mobileShare);
double geodynamoFieldMicroT(double coreCmbK, double qCmbSurfaceWm2, double innerCoreRadiusM, double dInnerCoreMassKgS);
void updateSnowballState(Planet& planet, double freezeK);
double incidentShortwaveWm2(double age);
double absorbedShortwave(double age, double albedo);
double bseRadiogenicFlux(double age);

SurfaceColumn surfaceColumn(const Planet& planet);
double atmosphereEnthalpy(const SurfaceColumn& column, radiation::DryGasColumn dry,
                          double vaporKgM2, double liquidKgM2,
                          double dissolvedAndTrappedKgM2, double surfaceKelvin);
SurfacePartition surfacePartitionAt(const SurfaceColumn& column, mantle::MantleWaterPartition mantle,
                                    carbon::MagmaCarbonPartition carbon, double kelvin);
void setSurface(Planet& planet, const SurfaceColumn& column, const rheology::LidConductance& lid,
                const radiation::HeatContext& ctx, const radiation::PlanetClouds& clouds,
                mantle::MantleWaterPartition mantleWater, carbon::MagmaCarbonPartition carbon, double kelvin,
                double incidentWm2, bool hasIceSheet, double mobileShare, double peakAnomaly);
double applyAtmosphericEscapeAndScrubbing(Planet& planet, double midAge, double seconds,
                                          double skinKelvin, double outgoingFlux,
                                          const GeodynamoState& dynamo);

} // namespace derivean::planet
