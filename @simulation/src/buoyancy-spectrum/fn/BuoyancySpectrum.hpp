#pragma once

#include "buoyancy-spectrum/schema/BuoyancySpectrum.hpp"
#include "buoyancy-spectrum/schema/ShearWorkspace.hpp"
#include "mantle-flow/schema/MantleEdge.hpp"
#include "mantle-flow/schema/MantleResponse.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <memory>
#include <span>

namespace derivean::simulation::planet {

[[nodiscard]] std::shared_ptr<const BuoyancySpectrum> prepareBuoyancySpectrum(const world::WorldGrid& grid,
                                                                              std::span<const MantleEdge> edges);
[[nodiscard]] bool projectDeepShear(const world::WorldGrid& grid, const BuoyancySpectrum& spectrum,
                                    std::span<const MantleResponse> responses, ShearWorkspace& workspace);

} // namespace derivean::simulation::planet
