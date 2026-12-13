#pragma once

#include "world-underthrust/schema/Underthrust.hpp"

#include <optional>
#include <span>
#include <vector>

namespace derivean::simulation::planet {

struct MantleNetwork;

// Update only the coherent subsets of opening surface stocks. Use the complete
// signed face settlement before adding new entries. Discard bodies on failure.
[[nodiscard]] bool retainUnderthrusts(const MantleNetwork& network, std::span<const world::MaterialBalance> opening,
                                      std::span<const world::QuantityCount> faceMassCounts,
                                      std::vector<world::Underthrust>& bodies);

// Magnitude of the energy already carried by this part of a signed transfer.
[[nodiscard]] std::optional<world::QuantityCount> thrustEnergyCounts(const world::MaterialBalance& accepted,
                                                                     world::QuantityCount portionMassCounts);

} // namespace derivean::simulation::planet
