#pragma once

#include "geometry/type/Vec3.hpp"
#include "geomorphology/type/Landform.hpp"

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }
namespace derivean::grid { struct TriangleSample; }

namespace derivean::geomorphology {

void advanceLandform(planet::Planet& planet, core::Workers* workers = nullptr, double stepYears = 0.0,
                     bool runoffAvailable = true);
LandformLayers sampleLandformLayers(const Landform& landform, const grid::TriangleSample& coarse,
                                    int32_t coarseFace = -1);

struct LandformSample {
    LandformLayers layers{};
    geometry::Vec3 gradient;
};

LandformSample sampleLandform(const Landform& landform, const grid::TriangleSample& coarse,
                              geometry::Vec3 direction, double footprintM, int32_t coarseFace = -1);

} // namespace derivean::geomorphology
