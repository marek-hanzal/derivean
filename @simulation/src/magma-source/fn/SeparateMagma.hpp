#pragma once

#include "magma-source/schema/MagmaSource.hpp"
#include "silicate-thermal/schema/SilicateMeltingInterval.hpp"

#include <optional>

namespace derivean::simulation::planet {

// After accepted withdrawals, before receipts. An exhausted stock has no
// temperature sample and leaves both temperature and fraction at zero.
[[nodiscard]] std::optional<MagmaSource> separateMagma(world::MagmaAmount retained, double pressurePascals) noexcept;

// A previously separated batch can freeze over a shorter interval. Equal
// endpoints represent isothermal freezing with the same latent heat.
[[nodiscard]] std::optional<MagmaSource> separateMagma(world::MagmaAmount retained,
                                                       const SilicateMeltingInterval& interval) noexcept;

// A nonempty liquid share and its nonempty remainder each need positive energy.
// Use differences of cumulative shares to charge several paths to one liquid stock.
[[nodiscard]] std::optional<world::MagmaAmount> takeMagma(world::MagmaAmount liquid,
                                                          world::QuantityCount mass) noexcept;

} // namespace derivean::simulation::planet
