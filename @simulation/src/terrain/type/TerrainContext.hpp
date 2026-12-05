#pragma once

#include "channels/type/RiverWater.hpp"
#include "glaciology/type/IceState.hpp"
#include "grid/type/IcoGrid.hpp"
#include "hydrology/type/HydrologyState.hpp"
#include "impacts/type/ImpactState.hpp"
#include "isostasy/type/TopographyState.hpp"
#include "landform/type/Landform.hpp"
#include "ocean/type/OceanState.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/StructuralFabric.hpp"
#include "tectonics/type/TectonicsContext.hpp"
#include "volcanism/type/VolcanicFlow.hpp"
#include "weather/type/ClimateState.hpp"

#include <span>

namespace derivean::geomorphology {
struct CascadeSampleProvider;
} // namespace derivean::geomorphology

namespace derivean::terrain {

struct TerrainContext {
    const grid::IcoGrid& grid;
    const tectonics::CrustState& crust;
    const rheology::LidState& lid;
    const isostasy::TopographyState& topography;
    const ocean::OceanState& ocean;
    const hydrology::HydrologyState& hydrology;
    const weather::ClimateState& climate;
    const impacts::ImpactState& impacts;
    std::span<const float> mantleTemp;
    const landform::Landform* landform{};
    const channels::RiverWater* riverWater{};
    const volcanism::VolcanicDepositSnapshot* volcanicDeposits{};
    uint64_t seed{};
    double time{};
    double surfaceThermalResponse{};
    double mantlePotentialKelvin{};
    double surfacePressurePa{};
    double lithosphereM{};
    double primitiveSilicaMassFraction{0.45};
    const tectonics::StructuralFabric* structuralFabric{};
    const glaciology::IceState* ice{};
    const geomorphology::CascadeSampleProvider* cascade{nullptr};

    tectonics::ColumnLoadView columnLoadView() const {
        return {
            grid, crust, lid, ocean, topography.elevation,
            hydrology.freshwaterCellM3, hydrology.freshwaterLevel,
            mantleTemp, climate.surfaceKelvin, surfaceThermalResponse,
            mantlePotentialKelvin, surfacePressurePa, lithosphereM, time,
        };
    }
};

} // namespace derivean::terrain
