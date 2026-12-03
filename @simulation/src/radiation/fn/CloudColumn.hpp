#pragma once

#include "radiation/fn/AirThermodynamics.hpp"
#include "radiation/fn/ShortwaveAtmosphere.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include <span>

namespace derivean::radiation {

struct CloudColumn {
    double liquidKgM2{}, iceKgM2{}; // diagnosed subset of the supplied atmospheric water
    double topKelvin{}, topPressurePa{}, topHeightM{}; // effective optical altitude above ground
    double liquidRadiusM{}, iceRadiusM{};
    ShortwaveGasColumn above{}; // gas above the effective layer, excluding particles
    double peakSettlingKgM2s{}; // largest downward liquid-plus-ice flux through a layer
    double precipitatingUpdraftKgM2s{}; // dry airflow weighted by settling through the pressure layers
    double dewPressurePa{}, dewKelvin{}; // lifting condensation level when a cloud is present
    double liquidMeanKelvin{}, iceMeanKelvin{}; // mass-weighted temperatures, zero for an absent phase
};

CloudColumn cloudColumn(DryGasColumn dry, double availableWaterKgM2, double groundKelvin,
                        double skinKelvin, double convectiveWm2, double wetSurfaceShare = 0.0,
                        double wetSaturationPa = 0.0);

namespace detail {

inline constexpr double CloudTripleKelvin = 273.16; // IAPWS, credits/planet.md
inline constexpr double CloudLiquidRadiusM = 10.0e-6;
inline constexpr double CloudIceRadiusM = 30.0e-6;
inline constexpr double CloudIceDensityKgM3 = 917.0;
inline constexpr double CloudLogPressureStep = 0.125;

struct CloudLevel {
    double pressure, kelvin, height;
};

struct CloudLayer {
    CloudLevel low, high;
    double dry, vapor, liquid, ice; // kg/m²
};

struct CloudAirSample {
    AirPointThermodynamics air;
    double saturation;
};

CloudAirSample cloudAirAt(const AirColumnGas& gas, CloudLevel level, double waterRatio);
double cloudAscent(const AirPointThermodynamics& air, bool saturated);
CloudLevel cloudHigher(CloudLevel from, const AirPointThermodynamics& air, double& width, double slope, double skinK);
CloudLayer cloudLayerAt(CloudLevel low, CloudLevel high, double vapor, double cloud = 0.0, double iceFraction = 0.0);
double cloudWetBoundaryVaporPa(DryGasColumn dry, double availableWaterKgM2, double saturationPa, double wetShare);
// Returns true if the entire dry step stayed unsaturated (caller continues to next step).
bool advanceDryCloudStep(const AirColumnGas& gas, double totalWater, double skinKelvin,
                         CloudLevel& level, CloudAirSample& low, double& width,
                         CloudLayer* layers, int& count);
bool finalizeCloudTopOptics(const AirColumnGas& gas, DryGasColumn dry, double availableWaterKgM2,
                            double totalWater, CloudLevel topLevel, std::span<const CloudLayer> layers,
                            CloudColumn& cloud);

} // namespace detail
} // namespace derivean::radiation
