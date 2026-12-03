#pragma once

#include "sphere/fn/SphereLandform.hpp"
#include "sphere/type/SphereChannels.hpp"

namespace derivean::grid { struct IcoGrid; }

namespace derivean::sim {

struct ChannelWeights {
    std::array<double, 3> bary{};
    std::array<geometry::Vec3, 3> gradient{}; // tangent derivatives per metre in ECEF
    bool inside{};
};

// Each side has the same upstream to downstream vertex order. Direction is unit ECEF.
ChannelWeights sphereChannelWeights(const SphereChannel& channel, int side, geometry::Vec3 direction);

// Include coarse faces touching the footprint. A sample on a mesh seam
// may be assigned to either side by the primal triangle lookup.
void sphereChannelCoarseFaces(const grid::IcoGrid& grid, const SphereChannel& channel,
                              std::vector<int32_t>& out, int32_t hint = -1);
std::vector<int32_t> sphereChannelCoarseFaces(const grid::IcoGrid& grid, const SphereChannel& channel, int32_t hint = -1);
void indexSphereChannels(const grid::IcoGrid& grid, SphereChannels& channels);

// Both banks of the signed profile participate. A shared point or edge
// has no overlapping interior and does not prevent separate ownership.
bool sphereChannelsOverlap(const SphereChannel& a, const SphereChannel& b);

LandformSample sampleSphereChannelTerrain(const SphereChannels& channels, const grid::IcoGrid& grid,
                                         const grid::TriangleSample& coarse, geometry::Vec3 direction, double footprintM,
                                         int32_t coarseFace = -1);

} // namespace derivean::sim
