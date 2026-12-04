#include "channels/fn/RiverWaterInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Metric.hpp"
#include "landform/fn/LandformFlow.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "channels/fn/ChannelFlow.hpp"
#include "channels/fn/ChannelMesh.hpp"
#include "channels/type/Channels.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>

namespace derivean::channels::detail {
namespace {

struct BankSlot {
    int32_t face{-1};
    uint8_t bankCorner{};
};

int32_t receivingCell(const RiverWaterContext& ctx, int32_t outlet, float head) {
    const auto anchor = grid::detailAnchorAt(*ctx.landform->grid, outlet);
    int32_t best = -1;
    double bestWeight = 0.0;
    for (size_t k = 0; k < anchor.v.size(); ++k) {
        const int32_t c = anchor.v[k];
        const double fresh = ctx.hydrology.freshwaterLevel.empty() ? ocean::DryWaterLevel : ctx.hydrology.freshwaterLevel[size_t(c)];
        const double water = std::max(ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, size_t(c)), fresh);
        if (float(water) != head || water <= ctx.topography.elevation[size_t(c)] || anchor.w[k] <= bestWeight) continue;
        best = c;
        bestWeight = anchor.w[k];
    }
    return best;
}

BankSide readBank(const grid::DetailGrid& detail, BankSlot slot, std::span<const float> z) {
    const auto v = grid::detailFaceAt(detail, slot.face);
    const int32_t a = v[(slot.bankCorner + 1) % 3], b = v[(slot.bankCorner + 2) % 3], c = v[slot.bankCorner];
    const geometry::Vec3 u = detail.centre[size_t(a)], w = detail.centre[size_t(b)], side = detail.centre[size_t(c)];
    const geometry::Vec3 chord = w - u;
    const double chordSq = dot(chord, chord);
    if (!(chordSq > 0.0)) return {};
    const double along = dot(side - u, chord) / chordSq;
    const double axisZ = std::fma(along, double(z[size_t(b)]) - double(z[size_t(a)]), double(z[size_t(a)]));
    const double rise = double(z[size_t(c)]) - axisZ;
    if (rise <= 0.0) return {};
    const double run = length(side - (u + chord * along)) * geometry::PlanetRadius;
    const double area = geometry::PlanetRadius * geometry::PlanetRadius * geometry::sphericalExcess(u, w, side);
    return {slot.face, slot.bankCorner, run, rise, area};
}

bool overlapsIncision(const Channels& cuts, const grid::DetailGrid& detail, const RiverReach& reach,
                      geometry::Vec3 from, geometry::Vec3 to) {
    if (cuts.faceOffsets.empty()) return false;
    const auto& left = reach.banks[0];
    const auto& right = reach.banks[1];
    const int32_t desc = detail.descendantsPerCoarseFace();
    const std::array faces{left.face / desc, right.face / desc};
    const auto occupied = [&](int32_t f) { return cuts.faceOffsets[size_t(f)] != cuts.faceOffsets[size_t(f) + 1]; };
    if (!occupied(faces[0]) && !occupied(faces[1])) return false;
    const Channel footprint{{from, to,
        detail.centre[size_t(grid::detailFaceAt(detail, left.face)[left.bankCorner])],
        detail.centre[size_t(grid::detailFaceAt(detail, right.face)[right.bankCorner])]}};
    for (const int32_t f : faces)
        for (uint32_t slot = cuts.faceOffsets[size_t(f)]; slot < cuts.faceOffsets[size_t(f) + 1]; ++slot)
            if (channelsOverlap(footprint, cuts.cuts[cuts.faceIndices[slot]])) return true;
    return false;
}

} // namespace

bool fitsReach(const RiverReach& reach, hydrology::RiverSectionFlow water, double volume, double seconds) {
    const auto& section = reach.section;
    const double width = water.depthM * (section.leftRun / section.leftRise + section.rightRun / section.rightRise);
    // The projected control volume is a one-dimensional reach. Wider overland
    // flow stays in the regional solve along with any prism that cannot fill
    // within the actual interval at its funded depth.
    return water.depthM > 0.0 && width < reach.lengthM && volume <= water.dischargeM3ps * seconds;
}

std::vector<RiverReach> resolveRiverReaches(const RiverWaterContext& ctx, double seconds, core::Workers* workers) {
    const auto& detail = *ctx.landform->grid;
    const auto columns = landform::readRiverTerrain({ctx.grid, ctx.crust, ctx.topography, ctx.ocean, ctx.hydrology, ctx.temperature, ctx.precipitation, ctx.landform}, workers);
    const auto drainage = landform::routeLandformChannels(detail, columns, ctx.landform->relief, workers);
    const auto& z = drainage.elevation;
    const auto& cuts = ctx.landform->channels;
    const int32_t faces = int32_t(detail.coarse->triangles.size()) * detail.descendantsPerCoarseFace();
    std::vector<std::array<BankSlot, 2>> slots(columns.size());
    const auto scan = [&](int begin, int end) {
        for (int32_t f = begin; f < end; ++f) {
            const auto v = grid::detailFaceAt(detail, f);
            if (std::any_of(v.begin(), v.end(), [&](int32_t i) {
                    return !columns[size_t(i)].stableBasin || columns[size_t(i)].submerged;
                })) continue;
            // Each orientation of the selected edge has exactly one face.
            // The scans of opposite faces write separate slots.
            for (int k = 0; k < 3; ++k) {
                const int32_t a = v[size_t(k)], b = v[size_t((k + 1) % 3)];
                const uint8_t bank = uint8_t((k + 2) % 3);
                if (drainage.reach[size_t(a)].downstream == b) slots[size_t(a)][0] = {f, bank};
                if (drainage.reach[size_t(b)].downstream == a) slots[size_t(b)][1] = {f, bank};
            }
        }
    };
    if (workers && faces >= 8192) workers->parallelFor(faces, scan, 4096);
    else scan(0, faces);

    std::vector<RiverReach> reaches;
    for (size_t i = 0; i < slots.size(); ++i) {
        const auto& [aSlot, bSlot] = slots[i];
        if (aSlot.face < 0 || bSlot.face < 0) continue;
        const BankSide left = readBank(detail, aSlot, z), right = readBank(detail, bSlot, z);
        if (left.face < 0 || right.face < 0) continue;
        const auto& drain = drainage.reach[i];
        if (drain.outlet < 0) continue;
        const int32_t outlet = receivingCell(ctx, drain.outlet, columns[size_t(drain.outlet)].head);
        if (outlet < 0) continue;
        const int32_t j = drain.downstream;
        const geometry::Vec3 a = detail.centre[i], b = detail.centre[size_t(j)];
        const double lengthM = length(a - b) * geometry::PlanetRadius;
        if (!(lengthM > 0.0)) continue;
        RiverReach reach{{left, right}, {left.runM, right.runM, left.riseM, right.riseM, (double(z[i]) - z[size_t(j)]) / lengthM},
                         {}, normalized(cross(a, b)), lengthM};
        for (const BankSide& bank : reach.banks) {
            reach.quadratic += bank.areaM2 / bank.riseM;
            reach.cubic -= bank.areaM2 / (3.0 * bank.riseM * bank.riseM);
        }
        reach.water = hydrology::solveRiverSection(reach.section, drain.dischargeM3Yr / astronomy::JulianYear);
        const double volume = reachVolume(reach, reach.water.depthM);
        if (fitsReach(reach, reach.water, volume, seconds) && (!cuts || !overlapsIncision(*cuts, detail, reach, a, b)))
            reaches.push_back(reach);
    }

    // At a bend or junction a face can border two candidate reaches. Assign
    // the face once; the weaker unresolved flow remains in the regional route.
    std::stable_sort(reaches.begin(), reaches.end(), [](const RiverReach& a, const RiverReach& b) {
        return a.water.dischargeM3ps > b.water.dischargeM3ps;
    });
    std::vector<uint8_t> claimed(static_cast<size_t>(faces), 0);
    size_t kept = 0;
    for (const RiverReach& reach : reaches) {
        const int32_t a = reach.banks[0].face, b = reach.banks[1].face;
        if (claimed[size_t(a)] || claimed[size_t(b)]) continue;
        claimed[size_t(a)] = claimed[size_t(b)] = 1;
        reaches[kept++] = reach;
    }
    reaches.resize(kept);
    if (cuts) {
        for (const auto& routed : routeChannelWater({ctx.grid, ctx.topography, ctx.landform}, columns, drainage)) {
            const int32_t outlet = receivingCell(ctx, routed.fineOutlet, columns[size_t(routed.fineOutlet)].head);
            if (outlet < 0) continue;
            const RiverReach reach{{}, routed.section, routed.water, routed.axis, routed.lengthM,
                                   routed.quadraticM, routed.cubic, int32_t(routed.channel), routed.uncutRiseM};
            if (fitsReach(reach, reach.water, reachVolume(reach, reach.water.depthM), seconds))
                reaches.push_back(reach);
        }
    }
    return reaches;
}

double riverDepthScale(std::span<const RiverReach> reaches, double inventory) {
    double quadratic = 0.0, cubic = 0.0;
    for (const RiverReach& reach : reaches) {
        const double depth = reach.water.depthM;
        quadratic += depth * depth * reach.quadratic;
        cubic += depth * depth * depth * reach.cubic;
    }
    if (inventory >= quadratic + cubic) return 1.0;
    double lo = 0.0, hi = 1.0;
    for (int i = 0; i < 53; ++i) {
        const double scale = std::midpoint(lo, hi);
        const double volume = scale * scale * (quadratic + scale * cubic);
        if (volume <= inventory) lo = scale;
        else hi = scale;
    }
    return lo;
}

} // namespace derivean::channels::detail
