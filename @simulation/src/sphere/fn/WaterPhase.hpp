#pragma once

#include <array>

namespace derivean::sim {

// Critical point of water (IAPWS SR1-86, docs/credits/planet.md).
inline constexpr double WaterCriticalKelvin = 647.096;
inline constexpr double WaterCriticalPressurePa = 22.064e6;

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

// Integral of the latent heat along the saturation curve, tabulated in vapor mass.
struct WaterEnergyCurve {
    std::array<double, 66> vaporKgM2;
    std::array<double, 66> latentJm2;
};

GasPressures gasPressures(DryGasColumn dry, double vaporKgM2);
WaterPartition partitionWater(DryGasColumn dry, double kelvin, double availableKgM2, double dissolvedPerRootPa);
MagmaVolatilePartition partitionMagmaVolatiles(double oxygenWeightPa, double kelvin,
                                              double waterKgM2, double waterPerRootPa,
                                              double carbonKgM2, double carbonPerPa);
WaterEnergyCurve waterEnergyCurve(DryGasColumn dry);
double waterLatentJm2(const WaterEnergyCurve& curve, double vaporKgM2);
WaterPhase waterPhaseAt(double kelvin, double waterInventoryPa);
double saturatedWaterPressurePa(double kelvin);    // Pa, Murphy & Koop (2005) ice sublimation (< 273.16 K) + IAPWS liquid/supercritical
double saturatedLiquidWaterDensity(double kelvin); // kg/m³
double waterVaporisationHeat(double kelvin);
double boilingPointK(double totalPressurePa);

} // namespace derivean::sim
