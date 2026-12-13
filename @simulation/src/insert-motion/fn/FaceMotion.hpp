#pragma once
#include "insert-motion/fn/Geometry.hpp"
#include <map>

namespace derivean::simulation::magma::inserts {
enum class PulseStage { Emission, Continuation };
using Outgoing = std::map<std::pair<std::size_t, std::size_t>, std::vector<world::FacePulse>>;

bool propagate(Outgoing& outgoing, InsertSystem& system, const world::MaterialInventory& inventory, double seconds);
bool emit(Outgoing& outgoing, const InsertSystem& midpoint, const InsertSystem& result,
          const world::MaterialInventory& inventory, double seconds, double remaining);
bool settle(Outgoing& outgoing, InsertSystem& system, world::MaterialInventory& inventory, double& recoilWorkJoules);
bool travel(std::vector<world::FacePulse>& pulses, world::FacePulse pulse, double seconds, const InsertSystem& system,
            std::size_t host, PulseStage stage = PulseStage::Continuation);
double kineticJoules(const world::MaterialInventory& inventory);
} // namespace derivean::simulation::magma::inserts
