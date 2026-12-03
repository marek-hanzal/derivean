#pragma once

#include "geometry/type/Vec3.hpp"
#include "sphere/type/SphereLandform.hpp"

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }
namespace derivean::grid { struct TriangleSample; }

namespace derivean::sim {
void advanceSphereLandform(planet::Planet& planet, core::Workers* workers = nullptr, double stepYears = 0.0,
                           bool runoffAvailable = true);
LandformLayers sampleSphereLandformLayers(const SphereLandform& landform, const grid::TriangleSample& coarse,
                                          int32_t coarseFace = -1);

struct LandformSample {
    LandformLayers layers{};
    geometry::Vec3 gradient;
};

LandformSample sampleSphereLandform(const SphereLandform& landform, const grid::TriangleSample& coarse,
                                   geometry::Vec3 direction, double footprintM, int32_t coarseFace = -1);

} // namespace derivean::sim
