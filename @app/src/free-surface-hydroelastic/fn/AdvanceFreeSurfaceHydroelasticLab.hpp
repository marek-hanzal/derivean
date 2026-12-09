#pragma once

#include "free-surface-hydroelastic/schema/FreeSurfaceHydroelasticLab.hpp"
#include "layered-cooling-channel/schema/LayeredCoolingChannelState.hpp"

#include <optional>

namespace derivean::application::freeSurfaceLab {

[[nodiscard]] std::optional<FreeSurfaceHydroelasticLab> prepareFreeSurfaceHydroelasticLab(bool flatStart);
[[nodiscard]] bool advanceFreeSurfaceHydroelasticLab(FreeSurfaceHydroelasticLab& lab);
void projectFreeSurfaceHydroelasticLayers(const FreeSurfaceHydroelasticLab& lab,
    simulation::layeredCoolingChannel::LayeredCoolingChannelState& layerView);
[[nodiscard]] double measureHydroelasticMechanicalEnergyJoules(const FreeSurfaceHydroelasticLab& lab) noexcept;

} // namespace derivean::application::freeSurfaceLab
