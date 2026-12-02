#pragma once

#include "sphere/fn/WaterPhase.hpp"
#include "sphere/type/AirColumnGas.hpp"

namespace derivean::sim {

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

// Dry component weights share the same column and molar masses as WaterPhase.
AirColumnGas airColumnGas(DryGasColumn dry);

// Use positive finite local absolute pressure and temperature, and all existing vapour
// column (kg/m²). The saturation capacity is infinite when saturation is
// inaccessible at this pressure or above the critical temperature of water.
double airSaturationVaporKgM2(const AirColumnGas& gas, double pressurePa, double kelvin);
// Equivalent mass for local mixing ratio at fixed total pressure. This does
// not add any mass to the real vapor column.
double airVaporAtPartialPressureKgM2(const AirColumnGas& gas, double pressurePa, double vaporPa);
AirPointThermodynamics airPointThermodynamics(const AirColumnGas& gas, double pressurePa,
                                             double kelvin, double vaporKgM2);

// Equivalent mixed mass for near-surface humidity of a dilute rain-active
// column. The transported inventory remains activeVapourKgM2.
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

} // namespace derivean::sim
