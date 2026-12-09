#pragma once

#include "free-surface-inspector/schema/FreeSurfaceLabReading.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "free-surface-thermal-onset/schema/FreeSurfaceThermalOnsetHistory.hpp"
#include "layered-cooling-channel/schema/LayeredCoolingChannelState.hpp"
#include "surface-voxel-mesh/schema/SurfaceVoxelFace.hpp"

#include <array>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::simulation::liveCoolingLid { struct LiveCoolingLidState; }
namespace derivean::application::ui { class DiagnosticHud; }

namespace derivean::application::freeSurfaceLab {

[[nodiscard]] bool publishFreeSurfaceLabFrame(ui::DiagnosticHud& inspector,
    const simulation::layeredCoolingChannel::LayeredCoolingChannelState& state, FreeSurfaceLabReading reading,
    const freeSurfaceThermalOnset::FreeSurfaceThermalOnsetHistory& thermalOnset,
    const simulation::liveCoolingLid::LiveCoolingLidState& liveLid,
    std::vector<render::world::SurfaceVoxelFace>& faces, std::array<glm::vec3, channelCellCount>& cellEmissions);

} // namespace derivean::application::freeSurfaceLab
