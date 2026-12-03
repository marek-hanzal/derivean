#pragma once

#include "geometry/type/Vec3.hpp"
#include "sphere/type/SphereRiverWater.hpp"

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }
namespace derivean::grid { struct TriangleSample; }

namespace derivean::sim {
// End the old steady interval at its downstream recipients before changing the bed.
void drainSphereRivers(planet::Planet& planet);
// Solve banked reaches on the committed bed and reserve a finite part of the year's runoff.
void fillSphereRivers(planet::Planet& planet, const SphereRiverFunding& funding, double years, core::Workers* workers);

struct RiverWaterSample {
    double depthM{};
    geometry::Vec3 velocity;
};

RiverWaterSample sampleSphereRiver(const planet::Planet& planet, const grid::TriangleSample& coarse,
                                  geometry::Vec3 direction, double footprintM, int32_t coarseFace = -1);

} // namespace derivean::sim
