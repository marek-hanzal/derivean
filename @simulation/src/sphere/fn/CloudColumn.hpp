#pragma once

#include "sphere/fn/ShortwaveAtmosphere.hpp"
#include "sphere/fn/WaterPhase.hpp"

namespace derivean::sim {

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

} // namespace derivean::sim
