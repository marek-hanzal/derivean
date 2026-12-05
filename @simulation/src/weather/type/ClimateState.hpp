#pragma once

#include <vector>

namespace derivean::weather {

// Radiative surface climate datum and per-cell annual mean temperature and precipitation.
struct ClimateState {
    double surfaceKelvin{1800.0};     // K mean radiating surface temperature
    double weatherDatumM{};           // altitude that represents the global hydrostatic surface pressure
    std::vector<float> temperature;   // K annual mean surface temperature
    std::vector<float> precipitation; // m/yr baseline precipitation
    bool operator==(const ClimateState&) const = default;
};

} // namespace derivean::weather
