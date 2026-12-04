#include "geomorphology/fn/Landform.hpp"

#include "channels/fn/ChannelMesh.hpp"
#include "grid/type/DetailGrid.hpp"
#include "landform/fn/LandformSample.hpp"

namespace derivean::geomorphology {

landform::LandformSample sampleLandform(const landform::Landform& landform, const grid::TriangleSample& coarse,
                                        geometry::Vec3 direction, double footprintM, int32_t coarseFace) {
    landform::LandformSample sample;
    if (landform.channels)
        sample = channels::sampleChannelTerrain(*landform.channels, *landform.grid->coarse, coarse,
                                                direction, footprintM, coarseFace);
    landform::addBroadLandformRelief(landform, coarse, direction, footprintM, coarseFace, sample);
    return sample;
}

} // namespace derivean::geomorphology
