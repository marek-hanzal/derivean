#pragma once
#include "insert-motion/fn/Geometry.hpp"
#include <map>

namespace derivean::simulation::magma::inserts {
using Outgoing = std::map<std::pair<std::size_t, std::size_t>, std::vector<world::FacePulse>>;

bool propagate(Outgoing& outgoing, InsertSystem& system, const world::MaterialInventory& inventory, double seconds);
bool emit(Outgoing& outgoing, const InsertSystem& midpoint, const InsertSystem& result, double seconds,
          double remaining);
bool settle(Outgoing& outgoing, InsertSystem& system, world::MaterialInventory& inventory);
const world::FacePulse* pulseAt(const world::MaterialInsert& insert, world::Vector3Double position,
                                world::Vector3Double& normal);
double kineticJoules(const world::MaterialInventory& inventory);
} // namespace derivean::simulation::magma::inserts
