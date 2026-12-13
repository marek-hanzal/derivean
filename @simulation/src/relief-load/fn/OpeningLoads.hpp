#pragma once

#include "buoyancy-spectrum/schema/BuoyancySpectrum.hpp"
#include "isostasy/schema/IsostaticProfile.hpp"
#include "mantle-transport/schema/MantleWorkspace.hpp"
#include "thermal-evolution/schema/SilicateColumnState.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <span>

namespace derivean::simulation::planet {

[[nodiscard]] bool openingLoads(const world::WorldGrid& grid, const IsostaticProfile& reference,
                                const SilicateColumnState& columns, std::span<const MantleResponse> responses,
                                const BuoyancySpectrum& spectrum, MantleWorkspace& workspace);

} // namespace derivean::simulation::planet
