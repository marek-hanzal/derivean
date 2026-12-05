#pragma once

#include "landform/fn/LandformSample.hpp"
#include "channels/type/Channels.hpp"

namespace derivean::grid { struct IcoGrid; }

namespace derivean::channels {

struct ChannelWeights {
    std::array<double, 3> bary{};
    std::array<geometry::Vec3, 3> gradient{}; // tangent derivatives per metre in ECEF
    bool inside{};
};

// Each side has the same upstream to downstream vertex order. Direction is unit ECEF.
ChannelWeights channelWeights(const Channel& channel, int side, geometry::Vec3 direction);

// Include coarse faces touching the footprint. A sample on a mesh seam
// may be assigned to either side by the primal triangle lookup.
void channelCoarseFaces(const grid::IcoGrid& grid, const Channel& channel,
                        std::vector<int32_t>& out, int32_t hint = -1);
std::vector<int32_t> channelCoarseFaces(const grid::IcoGrid& grid, const Channel& channel, int32_t hint = -1);
void indexChannels(const grid::IcoGrid& grid, Channels& channels);

// Both banks of the signed profile participate. A shared point or edge
// has no overlapping interior and does not prevent separate ownership.
bool channelsOverlap(const Channel& a, const Channel& b);

landform::LandformSample sampleChannelTerrain(const Channels& channels, const grid::IcoGrid& grid,
                                              const grid::TriangleSample& coarse, geometry::Vec3 direction,
                                              double footprintM, int32_t coarseFace = -1,
                                              double broadResolved = 1.0);

// Read-only diagnostic exact-point sampler for live staged Channels before `indexChannels`
// populates `supported`/`faceOffsets`/`widthM` (zero allocation, zero state mutation).
landform::LandformSample sampleStagedChannelTerrain(const Channels& channels, geometry::Vec3 direction,
                                                    double footprintM = 0.0, double broadResolved = 1.0);

// Total and footprint-attenuated bulk rock volume (m^3 per layer) of analytical cuts owned by
// `owner`, so broad landform compensation attenuates identically with the cuts.
landform::OwnerChannelAttenuation attenuatedChannelBulkForOwner(const Channels& channels, int32_t owner, double footprintM);

} // namespace derivean::channels
