#pragma once

#include <algorithm>
#include <array>

namespace derivean::radiation {

// Critical point of water (IAPWS SR1-86, docs/credits/planet.md) and shared thermodynamic constants.
inline constexpr double WaterCriticalKelvin = 647.096;
inline constexpr double WaterCriticalPressurePa = 22.064e6;
inline constexpr double WaterTripleKelvin = 273.16;
inline constexpr double IceFusionJkg = 333'550.0;              // J/kg latent heat of fusion of ice at 273.15 K
inline constexpr double StefanBoltzmann = 5.670374419e-8;      // W/(m² K⁴), CODATA 2018 exact

// Linear seawater freezing-point depression (Millero 1978, UNESCO Tech. Papers in Marine Science 28,
// -0.054 K per kg/m³ salinity, floored at eutectic ~252 K; docs/credits/ice.md).
inline constexpr double seawaterFreezeKelvin(double salinityKgM3) {
    return std::clamp(273.15 - 0.054 * std::max(0.0, salinityKgM3), 252.0, 273.15);
}

struct DryGasColumn {
    double carbonWeightPa{};
    double oxygenWeightPa{};
};

struct GasPressures {
    double totalPa{};
    double vaporPa{};
    double carbonPa{};
    double waterWeightToPartial{1.0}; // atmospheric mean molar mass / water molar mass
};

struct WaterPhase {
    double liquidShare;
    double vaporPa;
};

struct WaterPartition {
    double vaporKgM2;
    double dissolvedKgM2;
    double liquidKgM2;
};

struct MagmaVolatilePartition {
    WaterPartition water;
    double carbonGasKgM2;  // atmospheric CO₂-equivalent mass
    double carbonRockKgM2;
};

GasPressures gasPressures(DryGasColumn dry, double vaporKgM2);
WaterPartition partitionWater(DryGasColumn dry, double kelvin, double availableKgM2, double dissolvedPerRootPa);
MagmaVolatilePartition partitionMagmaVolatiles(double oxygenWeightPa, double kelvin,
                                              double waterKgM2, double waterPerRootPa,
                                              double carbonKgM2, double carbonPerPa);
WaterPhase waterPhaseAt(double kelvin, double waterInventoryPa);
double saturatedWaterPressurePa(double kelvin);    // Pa, Murphy & Koop (2005) ice sublimation (< 273.16 K) + IAPWS liquid/supercritical
double saturatedLiquidWaterDensity(double kelvin); // kg/m³
double waterVaporisationHeat(double kelvin);
double boilingPointK(double totalPressurePa);

struct SurfaceBoiling {
    double surfacePressurePa{};
    double boilingKelvin{};
};

inline SurfaceBoiling surfaceBoilingPoint(DryGasColumn dry, double vaporKgM2) {
    const double pressurePa = gasPressures(dry, vaporKgM2).totalPa;
    return {pressurePa, boilingPointK(pressurePa)};
}

} // namespace derivean::radiation
