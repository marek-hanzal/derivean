#pragma once

#include "geometry/type/Vec3.hpp"
#include "hydrology/type/RiverWater.hpp"

namespace derivean::planet { struct Planet; }
namespace derivean::core { class Workers; }
namespace derivean::grid { struct TriangleSample; }

namespace derivean::hydrology {

// End the old steady interval at its downstream recipients before changing the bed.
void drainRivers(planet::Planet& planet);
// Solve banked reaches on the committed bed and reserve a finite part of the year's runoff.
void fillRivers(planet::Planet& planet, const RiverFunding& funding, double years, core::Workers* workers);

struct RiverWaterSample {
    double depthM{};
    geometry::Vec3 velocity;
};

RiverWaterSample sampleRiver(const planet::Planet& planet, const grid::TriangleSample& coarse,
                             geometry::Vec3 direction, double footprintM, int32_t coarseFace = -1);

} // namespace derivean::hydrology
