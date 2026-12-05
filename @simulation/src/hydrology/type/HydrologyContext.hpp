#pragma once

#include "grid/type/IcoGrid.hpp"
#include "hydrology/type/HydrologyState.hpp"
#include "isostasy/type/TopographyState.hpp"
#include "ocean/type/OceanState.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/StructuralFabric.hpp"

#include <span>

namespace derivean::hydrology {

struct HydrologyContext {
    const grid::IcoGrid& grid;
    tectonics::CrustState& crust;
    const isostasy::TopographyState& topography;
    ocean::OceanState& ocean;
    HydrologyState& hydrology;
    std::span<const float> temperature;
    std::span<const float> precipitation;
    double& boundWater;
    double& eroded;
    double& deposited;
    double waterInventory{};
    double riverWaterVolumeM3{};
    std::span<const float> iceThicknessM{};
    double lapseKelvinPerM{0.0065};
    double tropopauseKelvin{216.65};
    const tectonics::StructuralFabric* fabric{nullptr};
    std::span<const double> glacialMeltM3Yr{};
    std::span<const float> glacialBasalSlideMYr{}; // m/yr accepted basal sliding speed from StepGlaciology (optional)
    std::span<const float> glacialBasalMeltMYr{};  // m/yr accepted basal melt rate from StepGlaciology (optional)
};

} // namespace derivean::hydrology
