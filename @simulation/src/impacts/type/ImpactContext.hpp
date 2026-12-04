#pragma once

#include "grid/type/IcoGrid.hpp"
#include "hydrology/type/HydrologyState.hpp"
#include "impacts/type/ImpactState.hpp"
#include "isostasy/type/TopographyState.hpp"
#include "ocean/type/OceanState.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"
#include "weather/type/ClimateState.hpp"
#include "weather/type/WeatherContext.hpp"

#include <cstdint>
#include <span>

namespace derivean::impacts {

struct ImpactView {
    const grid::IcoGrid* grid{};
    const tectonics::CrustState& crust;
    const isostasy::TopographyState& topography;
    const ocean::OceanState& ocean;
    const hydrology::HydrologyState& hydrology;
    const weather::ClimateState& climate;
    const ImpactState& impacts;
    std::span<const float> mantleTemp;
    uint64_t seed{};
    double time{};
    double co2Bar{};
    double oxygenBar{};
    double surfacePressurePa{};
    double surfaceThermalResponse{};
};

struct ImpactContext {
    const grid::IcoGrid* grid{};
    tectonics::CrustState& crust;
    const rheology::LidState& lid;
    tectonics::TectonicsState& tectonics;
    const isostasy::TopographyState& topography;
    ocean::OceanState& ocean;
    hydrology::HydrologyState& hydrology;
    weather::ClimateState& climate;
    ImpactState& impacts;
    std::span<const float> mantleTemp;
    uint64_t seed{};
    double time{};
    double mantleOmega{};
    double co2Bar{};
    double oxygenBar{};
    double& surfacePressurePa;
    double& boilingKelvin;
    double& mantlePotentialKelvin;
    double lithosphereM{};
    double surfaceThermalResponse{};
    double tropopauseKelvin{};
    double& boundWater;
    double waterInventory{};
    double nonBoundRockWater{};
    double iceSheetWater{};
    double escapedWater{};

    ImpactView view() const {
        return {
            grid, crust, topography, ocean, hydrology, climate, impacts, mantleTemp,
            seed, time, co2Bar, oxygenBar, surfacePressurePa, surfaceThermalResponse,
        };
    }

    weather::ClimateContext climateContext() const {
        return {
            grid, crust, topography, ocean, hydrology, climate, mantleTemp,
            time, mantleOmega, co2Bar, oxygenBar, surfacePressurePa,
            boilingKelvin, surfaceThermalResponse, tropopauseKelvin,
        };
    }
};

} // namespace derivean::impacts
