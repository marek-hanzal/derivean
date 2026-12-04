#include "channels/fn/RiverWaterInternal.hpp"

#include "channels/fn/ChannelMesh.hpp"
#include "channels/type/Channels.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "hydrology/fn/ChannelProfile.hpp"
#include "landform/type/Landform.hpp"

#include <algorithm>
#include <numeric>

namespace derivean::channels {

RiverWaterSample sampleRiver(const RiverSampleContext& ctx, const grid::TriangleSample& coarse,
                             geometry::Vec3 direction, double footprintM, int32_t coarseFace) {
    if (!ctx.riverWater || !ctx.landform) return {};
    const auto& storage = *ctx.riverWater;
    const auto& cuts = ctx.landform->channels;
    if (cuts && !cuts->supported.empty() && storage.channels.size() == cuts->cuts.size() &&
        cuts->supported[size_t(coarse.v[0])] && cuts->supported[size_t(coarse.v[1])] &&
        cuts->supported[size_t(coarse.v[2])]) {
        const int32_t cf = coarseFace >= 0 ? coarseFace : grid::coarseFaceOf(ctx.grid, coarse.v);
        for (uint32_t slot = cuts->faceOffsets[size_t(cf)]; slot < cuts->faceOffsets[size_t(cf) + 1]; ++slot) {
            const uint32_t i = cuts->faceIndices[slot];
            const auto& water = storage.channels[i];
            if (water.depthM <= 0.0 || footprintM > std::max(water.wettedRunM[0], water.wettedRunM[1])) continue;
            const auto& channel = cuts->cuts[i];
            const double incision = std::accumulate(channel.depthM.begin(), channel.depthM.end(), 0.0);
            for (int side = 0; side < 2; ++side) {
                if (footprintM > water.wettedRunM[size_t(side)]) continue;
                const auto point = channelWeights(channel, side, direction);
                if (!point.inside) continue;
                const double depth = hydrology::sampleChannelWaterDepth(point.bary, channel.fraction[size_t(side)], incision,
                                                             water.uncutRiseM[size_t(side)], water.depthM);
                if (depth > 0.0) return {depth, cross(water.flowAxis, direction)};
            }
        }
    }
    if (storage.supported.empty() || !storage.supported[size_t(coarse.v[0])] ||
        !storage.supported[size_t(coarse.v[1])] || !storage.supported[size_t(coarse.v[2])]) return {};
    const auto& detail = *ctx.landform->grid;
    if (footprintM > 0.5 * detail.meanSpacing) return {};
    int32_t face = -1;
    const auto fine = grid::locateDetailTriangle(detail, coarse, &face, coarseFace);
    const int32_t desc = detail.descendantsPerCoarseFace();
    const auto begin = storage.banks.begin() + storage.coarseFaces[size_t(face / desc)];
    const auto end = storage.banks.begin() + storage.coarseFaces[size_t(face / desc + 1)];
    const auto bank = std::lower_bound(begin, end, face,
        [](const RiverBank& candidate, int32_t id) { return candidate.face < id; });
    if (bank == end || bank->face != face) return {};
    const double fraction = bank->depthM / bank->riseM;
    if (footprintM > bank->runM * fraction) return {};
    const double depth = bank->depthM - bank->riseM * fine.w[bank->bankCorner];
    if (depth <= 0.0) return {};
    return {depth, cross(bank->flowAxis, direction)};
}

} // namespace derivean::channels
