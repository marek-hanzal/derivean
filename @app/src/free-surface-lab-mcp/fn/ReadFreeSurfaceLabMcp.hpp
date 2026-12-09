#pragma once

#include <nlohmann/json_fwd.hpp>

namespace derivean::simulation::liveCoolingLid { struct LiveCoolingLidState; }
namespace derivean::simulation::layeredCoolingChannel { struct LayeredCoolingChannelState; }
namespace derivean::application::freeSurfaceLab { struct FreeSurfaceHydroelasticLab; }
namespace derivean::application::freeSurfaceThermalOnset { struct FreeSurfaceThermalOnsetHistory; }

namespace derivean::application {

nlohmann::json readFreeSurfaceLabMcp(const simulation::layeredCoolingChannel::LayeredCoolingChannelState& state,
    const freeSurfaceThermalOnset::FreeSurfaceThermalOnsetHistory& thermalOnset,
    const simulation::liveCoolingLid::LiveCoolingLidState& liveLid,
    double elapsedSeconds, double initialReliefMeters, double initialEnergyJoules,
    const freeSurfaceLab::FreeSurfaceHydroelasticLab* hydroelastic);

} // namespace derivean::application
