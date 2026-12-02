#pragma once

#include "geometry/type/Vec3.hpp"
#include "sphere/type/SphereLandform.hpp"

namespace derivean::sim {

struct SpherePlanet;
struct TriangleSample;
class Workers;

void advanceSphereLandform(SpherePlanet& planet, Workers* workers = nullptr, double stepYears = 0.0,
                           bool runoffAvailable = true);
LandformLayers sampleSphereLandformLayers(const SphereLandform& landform, const TriangleSample& coarse,
                                          int32_t coarseFace = -1);

struct LandformSample {
    LandformLayers layers{};
    Vec3 gradient;
};

LandformSample sampleSphereLandform(const SphereLandform& landform, const TriangleSample& coarse,
                                   Vec3 direction, double footprintM, int32_t coarseFace = -1);

} // namespace derivean::sim
