#pragma once

#include "grid/type/IcoGrid.hpp"
#include "hydrology/type/HydrologyState.hpp"
#include "isostasy/type/TopographyState.hpp"
#include "ocean/type/OceanState.hpp"
#include "tectonics/type/CrustState.hpp"
#include "weather/type/ClimateState.hpp"

#include <cstdint>
#include <span>

namespace derivean::weather {

struct WeatherSurfaceContext {
    const grid::IcoGrid* grid{};
    const tectonics::CrustState& crust;
    const isostasy::TopographyState& topography;
    const ocean::OceanState& ocean;
    const hydrology::HydrologyState& hydrology;
    double weatherDatumM{};
};

struct ClimateContext {
    const grid::IcoGrid* grid{};
    const tectonics::CrustState& crust;
    const isostasy::TopographyState& topography;
    ocean::OceanState& ocean;
    const hydrology::HydrologyState& hydrology;
    ClimateState& climate;
    std::span<const float> mantleTemp;
    double time{};
    double mantleOmega{};
    double co2Bar{};
    double oxygenBar{};
    double surfacePressurePa{};
    double boilingKelvin{};
    double surfaceThermalResponse{};
    double tropopauseKelvin{};
};

struct SpectralAirContext {
    const grid::IcoGrid* grid{};
    const tectonics::CrustState& crust;
    const isostasy::TopographyState& topography;
    const ocean::OceanState& ocean;
    const hydrology::HydrologyState& hydrology;
    const ClimateState& climate;
    uint64_t seed{};
    double time{};
    double mantleOmega{};
    double co2Bar{};
    double oxygenBar{};
    double surfacePressurePa{};
    double boilingKelvin{};
    double bondAlbedo{};
    double mantleHeatFlux{};
    double tropopauseKelvin{};
    double vaporWaterM3{};
    double rockWaterM3{};
    double iceSheetWaterM3{};
    double escapedWaterM3{};
    double riverWaterVolumeM3{};

    WeatherSurfaceContext surface() const {
        return {grid, crust, topography, ocean, hydrology, climate.weatherDatumM};
    }
};

} // namespace derivean::weather
