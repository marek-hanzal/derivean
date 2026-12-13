#pragma once

#include "mantle-flow/schema/MantleFlow.hpp"
#include "thermal-contact/schema/ThermalContact.hpp"
#include "world-material/schema/MaterialInventory.hpp"

#include <memory>
#include <vector>

namespace derivean::simulation::planet {

struct FaultSurvey;
struct HydrostaticProfile;
struct MantleNetwork;

struct PlanetMaterials {
    std::shared_ptr<const world::MaterialInventory> inventory;
    // The spherical reference predates lateral relief and net radial magma transport.
    std::shared_ptr<const HydrostaticProfile> hydrostaticProfile{};
    std::shared_ptr<const std::vector<ThermalContact>> contacts{};
    std::shared_ptr<const MantleFlow> mantleFlow{};
    std::shared_ptr<const MantleNetwork> network{};
    std::shared_ptr<const FaultSurvey> faultSurvey{};
};

} // namespace derivean::simulation::planet
