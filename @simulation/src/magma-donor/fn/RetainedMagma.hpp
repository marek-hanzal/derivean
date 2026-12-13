#pragma once

#include "magma-donor/schema/MagmaDonor.hpp"
#include "world-balance/schema/MaterialBalance.hpp"

#include <cstdint>
#include <optional>
#include <span>

namespace derivean::simulation::planet {

struct MantleNetwork;

// Use the accepted face balances after counterflow heat and before any magma withdrawal.
// All paths in the same column share this one remainder. Exhaustion is a valid result.
[[nodiscard]] std::optional<MagmaDonor> retainedMagma(const MantleNetwork& network,
                                                      std::span<const world::MaterialBalance> opening,
                                                      std::span<const world::MaterialBalance> transfers,
                                                      std::uint32_t cellIndex);

} // namespace derivean::simulation::planet
