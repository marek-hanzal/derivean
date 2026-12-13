#pragma once
#include "insert-motion/fn/AdvanceInserts.hpp"
#include "insert-motion/schema/InsertSystem.hpp"

namespace derivean::simulation::magma::inserts {
[[nodiscard]] std::optional<InsertSystem> collect(const world::MaterialInventory& inventory, const MagmaOcean& ocean);
[[nodiscard]] bool compatible(const world::MaterialInventory& inventory, const InsertSystem& system);
[[nodiscard]] std::optional<double> clippedVolume(const world::MaterialInventory& inventory, const InsertBody& body,
                                                  const InsertPortion& portion, const InsertContact& contact);
void publish(world::MaterialInventory& inventory, const InsertSystem& system);
} // namespace derivean::simulation::magma::inserts
