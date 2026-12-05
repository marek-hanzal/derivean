#include "geomorphology/fn/Landform.hpp"

#include "channels/fn/ChannelMesh.hpp"
#include "grid/type/DetailGrid.hpp"
#include "landform/fn/LandformSample.hpp"

namespace derivean::geomorphology {
namespace {

landform::OwnerChannelAttenuation channelExcessForOwner(const void* ctx, int32_t owner, double footprintM) {
    return channels::attenuatedChannelBulkForOwner(*static_cast<const channels::Channels*>(ctx), owner, footprintM);
}

} // namespace

landform::LandformSample sampleLandform(const landform::Landform& landform, const grid::TriangleSample& coarse,
                                        geometry::Vec3 direction, double footprintM, int32_t coarseFace) {
    landform::LandformSample sample;
    const double broadResolved = landform::broadReliefResolved(*landform.grid, footprintM);
    landform::OwnerExcessQuery excessQuery{};
    if (landform.channels) {
        if (broadResolved > 0.0)
            sample = channels::sampleChannelTerrain(*landform.channels, *landform.grid->coarse, coarse,
                                                    direction, footprintM, coarseFace, broadResolved);
        excessQuery = {&channelExcessForOwner, landform.channels.get()};
    }
    landform::addBroadLandformRelief(landform, coarse, direction, footprintM, coarseFace, sample, excessQuery);
    return sample;
}

} // namespace derivean::geomorphology
