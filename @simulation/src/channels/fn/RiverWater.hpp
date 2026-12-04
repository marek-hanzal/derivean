#pragma once

#include "channels/type/ChannelsContext.hpp"
#include "channels/type/RiverWater.hpp"
#include "geometry/type/Vec3.hpp"
#include "hydrology/type/HydrologyState.hpp"

namespace derivean::core { class Workers; }
namespace derivean::grid { struct TriangleSample; }

namespace derivean::channels {

// End the old steady interval at its downstream recipients before changing the bed.
void drainRivers(RiverWaterContext& ctx);
// Solve banked reaches on the committed bed and reserve a finite part of the year's runoff.
void fillRivers(RiverWaterContext& ctx, const hydrology::RiverFunding& funding, double years, core::Workers* workers);

struct RiverWaterSample {
    double depthM{};
    geometry::Vec3 velocity;
};

RiverWaterSample sampleRiver(const RiverSampleContext& ctx, const grid::TriangleSample& coarse,
                             geometry::Vec3 direction, double footprintM, int32_t coarseFace = -1);

} // namespace derivean::channels
