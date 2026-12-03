#pragma once

#include "geometry/type/Vec3.hpp"
#include "sphere/type/SphereRiverWater.hpp"

namespace derivean::core { class Workers; }

namespace derivean::sim {

struct SpherePlanet;
struct TriangleSample;
// End the old steady interval at its downstream recipients before changing the bed.
void drainSphereRivers(SpherePlanet& planet);
// Solve banked reaches on the committed bed and reserve a finite part of the year's runoff.
void fillSphereRivers(SpherePlanet& planet, const SphereRiverFunding& funding, double years, core::Workers* workers);

struct RiverWaterSample {
    double depthM{};
    geometry::Vec3 velocity;
};

RiverWaterSample sampleSphereRiver(const SpherePlanet& planet, const TriangleSample& coarse,
                                  geometry::Vec3 direction, double footprintM, int32_t coarseFace = -1);

} // namespace derivean::sim
