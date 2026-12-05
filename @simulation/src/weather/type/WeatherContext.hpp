#pragma once

#include "grid/type/GridRemap.hpp"
#include "grid/type/GridTags.hpp"
#include "grid/type/IcoGrid.hpp"
#include "hydrology/type/HydrologyState.hpp"
#include "isostasy/type/TopographyState.hpp"
#include "ocean/type/OceanState.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/StructuralFabric.hpp"
#include "weather/type/ClimateState.hpp"
#include "weather/type/OrographyDescriptor.hpp"

#include <cstdint>
#include <span>

namespace derivean::weather {

// Explicit boundary adapter coupling live Day-Time T42 SpectralAir (Gaussian lat-lon grid)
// to SynopticGrid (climate/SST/sea-ice) and TectonicGrid (orography/land-mask/vents).
struct SpectralSurfaceAdapter {
    const grid::IcoGrid* synopticGrid{};
    const grid::IcoGrid* tectonicGrid{};
    grid::GridSpan<grid::SynopticTag, const float> climateTemperatureK{};
    grid::GridSpan<grid::SynopticTag, const float> seaSurfaceTempK{};
    grid::GridSpan<grid::SynopticTag, const float> seaIceShare{};
    grid::GridSpan<grid::TectonicTag, const float> orographyM{};
    grid::GridSpan<grid::TectonicTag, const uint8_t> oceanWet{};
};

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
    const tectonics::StructuralFabric* structuralFabric{};
    std::span<const DirectionalOrographyCell> orography{};
    const grid::IcoGrid* synopticGrid{};
    const grid::TypedRemapPlan<grid::TectonicTag, grid::SynopticTag>* tectonicToSynoptic{};
    double oceanDtSec{0.0};    // s, optional finite ocean thermal/salinity step (0 => steady-state equilibrium)
    double oceanSaltKg{-1.0};  // kg, optional authoritative planetary marine salt ledger (< 0 => derive from ocean.salinity)
    std::span<const double> ablationMeltM3Yr{}; // m³/yr per-cell glacial ablation & basal meltwater runoff (optional)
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
