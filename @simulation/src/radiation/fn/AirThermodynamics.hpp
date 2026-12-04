#pragma once

#include "radiation/fn/WaterPhase.hpp"
#include "radiation/type/AirColumnGas.hpp"

namespace derivean::radiation {

struct AirPointThermodynamics {
    double densityKgM3{};
    double gasConstantJkgK{};
    double heatCapacityJkgK{};
    double vaporPartialPa{};
    double saturationVaporKgM2{};
    double relativeHumidity{};         // dimensionless and may exceed one
    double dryLapseKelvinPerM{};       // unsaturated ascent of the actual mixture
    double pseudoadiabatKelvinPerM{};  // saturated ascent at this pressure and temperature
    double phaseLatentJkg{};           // vaporisation or sublimation heat
};

struct AirThermalBasis {
    double dryCpJkgK{};
    double vaporCpJkgK{};
    double saturationPressurePa{};
    double saturationLogTemperatureSlope{};
    double saturationLatentJkg{};
};

struct AirGasHeatCapacities {
    double dryCpJkgK{};
    double vaporCpJkgK{};
};

// Global mean near-surface relative humidity (Peixoto & Oort 1992 Table 12.1; docs/credits/atmosphere.md).
inline constexpr double MeanSurfaceRelativeHumidity = 0.77;

struct EnvironmentalAirState {
    AirColumnGas gas;
    AirPointThermodynamics surface;
    double lapseKelvinPerM{}; // moist pseudoadiabat on wet worlds, dry adiabat on dry worlds
};

// Single authoritative near-surface atmospheric thermodynamics and environmental lapse rate shared
// by weather (ClimateTemperature.cpp) and glaciology (IceMassBalance.cpp).
EnvironmentalAirState environmentalAirState(DryGasColumn dry, double surfacePressurePa,
                                            double surfaceKelvin, bool hasWater);

// Dry component weights share the same column and molar masses as WaterPhase.
AirColumnGas airColumnGas(DryGasColumn dry);

// NASA Glenn polynomial dry-air and water-vapour specific heat capacities at temperature.
AirGasHeatCapacities airGasHeatCapacities(const AirColumnGas& gas, double kelvin);

// Precomputes temperature-only dry/vapour heat capacities and water saturation state
// once so repeated pressure/moisture refinements at the same temperature avoid redundant
// polynomial and exponential evaluations.
AirThermalBasis airThermalBasisAt(const AirColumnGas& gas, double kelvin);

// Use positive finite local absolute pressure and temperature, and all existing vapour
// column (kg/m²). The saturation capacity is infinite when saturation is
// inaccessible at this pressure or above the critical temperature of water.
double airSaturationVaporKgM2(const AirColumnGas& gas, double pressurePa, double kelvin);
// Equivalent mass for local mixing ratio at fixed total pressure. This does
// not add any mass to the real vapor column.
double airVaporAtPartialPressureKgM2(const AirColumnGas& gas, double pressurePa, double vaporPa);
// Fast ideal-gas mixture density (kg/m³), identical to airPointThermodynamics().densityKgM3
// without evaluating heat-capacity polynomials or saturation slopes.
double airDensityKgM3(const AirColumnGas& gas, double pressurePa, double kelvin, double vaporKgM2);
AirPointThermodynamics airPointThermodynamicsAt(const AirColumnGas& gas, const AirThermalBasis& basis,
                                               double pressurePa, double kelvin, double vaporKgM2);
AirPointThermodynamics airPointThermodynamics(const AirColumnGas& gas, double pressurePa,
                                             double kelvin, double vaporKgM2);

// Equivalent mixed mass for near-surface humidity of a dilute rain-active
// column. The transported inventory remains activeVapourKgM2.
double diluteSurfaceVapourFromSlope(const AirColumnGas& gas, double logTemperatureSlope,
                                    double lapseKelvinPerM, double activeVapourKgM2);
double diluteSurfaceVapourKgM2(const AirColumnGas& gas, double kelvin, double lapseKelvinPerM,
                               double activeVapourKgM2);

// Signed hydrostatic height relative to the given ground state. The gas
// constant and lapse are held fixed along the segment. A positive
// tropopause temperature continues the upward profile isothermally.
double airPressureAtHeight(double groundPressurePa, double groundKelvin, double gasConstantJkgK,
                           double lapseKelvinPerM, double heightM, double tropopauseKelvin = 0.0);
double airTemperatureAtHeight(double groundKelvin, double lapseKelvinPerM,
                              double heightM, double tropopauseKelvin);
double groundPressureFromDatum(double datumPressurePa, double groundKelvin, double gasConstantJkgK,
                               double lapseKelvinPerM, double groundAboveDatumM, double tropopauseKelvin);

} // namespace derivean::radiation
