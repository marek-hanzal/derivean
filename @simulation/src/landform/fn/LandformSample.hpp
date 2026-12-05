#pragma once

#include "geometry/type/Vec3.hpp"
#include "landform/type/Landform.hpp"

#include <array>
#include <cstdint>

namespace derivean::grid {
struct DetailGrid;
struct TriangleSample;
} // namespace derivean::grid

namespace derivean::landform {

struct OwnerChannelAttenuation {
    std::array<double, 4> totalCutM3{};
    std::array<double, 4> attenuatedM3{};
};

struct OwnerExcessQuery {
    OwnerChannelAttenuation (*fn)(const void* ctx, int32_t owner, double footprintM){};
    const void* ctx{};
};

double broadReliefResolved(const grid::DetailGrid& grid, double footprintM);

LandformLayers sampleLandformLayers(const Landform& landform, const grid::TriangleSample& coarse,
                                    int32_t coarseFace = -1);

void addBroadLandformRelief(const Landform& landform, const grid::TriangleSample& coarse,
                            geometry::Vec3 direction, double footprintM, int32_t coarseFace,
                            LandformSample& sample, OwnerExcessQuery excessQuery = {});

} // namespace derivean::landform
