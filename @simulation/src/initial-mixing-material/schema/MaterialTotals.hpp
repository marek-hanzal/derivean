#pragma once
#include "matter/schema/CompensatedSum.hpp"

namespace derivean::simulation::initialMixing {
struct MaterialTotals {
    world::CompensatedSum ironKilograms;
    world::CompensatedSum silicateKilograms;
    world::CompensatedSum internalEnergyJoules;
    world::CompensatedSum absoluteEnergyJoules;
};
} // namespace derivean::simulation::initialMixing
