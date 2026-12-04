#include "channels/fn/ChannelEvolutionInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Metric.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "hydrology/constant/Fluvial.hpp"
#include "channels/fn/ChannelMesh.hpp"
#include "hydrology/fn/ChannelProfile.hpp"
#include "hydrology/fn/RiverSection.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>

namespace derivean::channels {
namespace {

constexpr double LayerSampleGuard = 1.0 - 8.0 * std::numeric_limits<float>::epsilon();

double headAt(const ChannelEvolutionContext& ctx, int32_t i) {
    const double fresh = ctx.hydrology.freshwaterLevel.empty() ? ocean::DryWaterLevel : ctx.hydrology.freshwaterLevel[size_t(i)];
    return std::max(ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, size_t(i)), fresh);
}

geometry::Vec3 velocityAt(const ChannelEvolutionContext& ctx, geometry::Vec3 point, int32_t& hint) {
    const auto tri = grid::locateTriangleUnit(ctx.grid, point, hint);
    hint = tri.v[0];
    geometry::Vec3 velocity;
    for (size_t i = 0; i < tri.v.size(); ++i)
        velocity = velocity + ctx.lid.velocity[size_t(tri.v[i])] * tri.w[i];
    return velocity - point * dot(point, velocity);
}

geometry::Vec3 rotationRate(const ChannelEvolutionContext& ctx, const Channel& reach, int32_t& hint) {
    const geometry::Vec3 center = normalized(reach.rim[0] + reach.rim[1]);
    const geometry::Vec3 translation = cross(center, velocityAt(ctx, center, hint)) * (1.0 / geometry::PlanetRadius);
    // Fit the remaining spin to the material velocities at the two ends of
    // the centreline. A patch at a rotation pole can spin in place.
    double spin = 0.0, support = 0.0;
    for (const geometry::Vec3 point : {reach.rim[0], reach.rim[1]}) {
        const geometry::Vec3 tangent = cross(center, point);
        const geometry::Vec3 residual = velocityAt(ctx, point, hint) * (1.0 / geometry::PlanetRadius) - cross(translation, point);
        spin += dot(tangent, residual);
        support += dot(tangent, tangent);
    }
    return support > 0.0 ? translation + center * (spin / support) : translation;
}

void rotateChannel(Channel& reach, geometry::Vec3 rate, double years) {
    const double speed = length(rate);
    if (speed <= 0.0) return;
    const geometry::Vec3 axis = rate * (1.0 / speed);
    const double cosine = core::exact::cos(speed * years), sine = core::exact::sin(speed * years);
    // Rigid local rotation preserves the paired cut and restoration areas.
    for (geometry::Vec3& corner : reach.rim)
        corner = normalized(corner * cosine + cross(axis, corner) * sine +
                            axis * (dot(axis, corner) * (1.0 - cosine)));
}

} // namespace

namespace detail {

BedCapacity channelBedCapacity(const ChannelEvolutionContext& ctx, const landform::Landform& bed,
                               std::span<const int32_t> faces) {
    if (faces.empty()) return {};
    const auto& grid = ctx.grid;
    const double head = headAt(ctx, grid.triangles[size_t(faces.front())].v.front());
    const double inf = std::numeric_limits<double>::infinity();
    BedCapacity result{{inf, inf, inf, inf}, inf, inf, head, true};
    for (const int32_t face : faces) {
        std::array<double, 4> base{inf, inf, inf, inf}, relief{inf, inf, inf, inf};
        double low = inf, high = -inf, reliefLow = inf, reliefHigh = -inf;
        bool seaCanReach = ctx.ocean.oceanMask.empty();
        for (const int32_t i : grid.triangles[size_t(face)].v) {
            if (ctx.crust.magmaShare[size_t(i)] >= 0.35f || headAt(ctx, i) != head) return {};
            const double area = grid.area[size_t(i)];
            const double basaltCover = ctx.crust.basaltSediment.empty() ? 0.0 : ctx.crust.basaltSediment[size_t(i)];
            const std::array stocks{ctx.crust.felsic[size_t(i)], ctx.crust.basalt[size_t(i)],
                                    ctx.crust.sediment[size_t(i)], basaltCover};
            for (size_t layer = 0; layer < base.size(); ++layer) {
                const double thickness = stocks[layer] * ChannelBulk[layer] / area;
                base[layer] = std::min(base[layer], thickness);
            }
            high = std::max(high, double(ctx.topography.elevation[size_t(i)]));
            low = std::min(low, double(ctx.topography.elevation[size_t(i)]));
            seaCanReach |= !ctx.ocean.oceanMask.empty() && ctx.ocean.oceanMask[size_t(i)] > ocean::OceanMaskCutoff;
        }
        // Always scan all 15 detail vertices of this coarse triangle via splits[face]:
        // evolveChannels runs before placeRegionalExchange populates bed.active on
        // routing steps, so bed.active cannot guard bed.relief.
        const auto visit = [&](int32_t i) {
            const auto& r = bed.relief[size_t(i)];
            for (size_t layer = 0; layer < relief.size(); ++layer)
                relief[layer] = std::min(relief[layer], double(r[layer]));
            const double offset = double(r[0]) + double(r[1]) + double(r[2]) + double(r[3]);
            reliefLow = std::min(reliefLow, offset);
            reliefHigh = std::max(reliefHigh, offset);
        };
        for (const int32_t i : grid.triangles[size_t(face)].v) visit(i);
        if (bed.grid->subdivSteps >= 1 && size_t(face) < bed.grid->splits.size()) {
            const auto& split = bed.grid->splits[size_t(face)];
            for (const int32_t i : split.edgeMidpoints)
                if (i >= 0) visit(i);
            if (bed.grid->subdivSteps >= 2) {
                for (int child = 0; child < 3; ++child)
                    for (const int32_t i : split.childMidpoints[size_t(child)])
                        if (i >= 0) visit(i);
            }
        }
        for (size_t layer = 0; layer < base.size(); ++layer)
            result.layers[layer] = std::min(result.layers[layer], LayerSampleGuard * std::max(0.0, base[layer] + relief[layer]));
        if (head != ocean::DryWaterLevel) result.wetMargin = std::min(result.wetMargin, head - (high + reliefHigh));
        else if (seaCanReach && ctx.ocean.surfaceWater > 0.0 && ctx.ocean.seaLevel != ocean::DryWaterLevel)
            result.dryMargin = std::min(result.dryMargin, low + reliefLow - ctx.ocean.seaLevel);
    }
    if (result.dryMargin < 0.0 || result.wetMargin < 0.0) return {};
    // Sampled signed layer heights round to floats before addition. Keep
    // that rounding inside the partition at a bank exactly on its head.
    result.dryMargin *= LayerSampleGuard;
    result.wetMargin *= LayerSampleGuard;
    return result;
}

bool constrainChannel(Channel& reach, const BedCapacity& stock) {
    if (!stock.stable) return false;
    for (size_t i = 0; i < reach.depthM.size(); ++i)
        reach.depthM[i] = std::min(reach.depthM[i], stock.layers[i]);
    const double height = std::accumulate(reach.depthM.begin(), reach.depthM.end(), 0.0);
    if (height <= 0.0) return false;
    // Purely incised channels (profile <= 0 everywhere) never raise banks above a
    // standing head; only the dry still-water margin constrains downward incision.
    const double scale = std::min(1.0, stock.dryMargin / height);
    if (scale <= 0.0) return false;
    for (double& depth : reach.depthM) depth *= scale;
    return true;
}

void moveChannel(const ChannelEvolutionContext& ctx, Channel& reach, double years, int32_t& hint) {
    if (ctx.lid.velocity.empty() || years <= 0.0) return;
    Channel mid = reach;
    rotateChannel(mid, rotationRate(ctx, reach, hint), 0.5 * years);
    rotateChannel(reach, rotationRate(ctx, mid, hint), years);
}

ChannelCandidate makeChannelCandidate(const grid::DetailGrid& detail,
                                      const landform::LandformDrainage& drain, int32_t a) {
    const int32_t b = drain.reach[size_t(a)].downstream;
    const double discharge = drain.reach[size_t(a)].dischargeM3Yr / astronomy::JulianYear;
    const double halfWidth = 0.5 * channelWidth(discharge);
    const geometry::Vec3 from = detail.centre[size_t(a)], to = detail.centre[size_t(b)];
    const geometry::Vec3 axis = cross(from, to), chord = to - from;
    const double chordSq = dot(chord, chord);
    const double lengthM = std::sqrt(chordSq) * geometry::PlanetRadius;
    const double fall = double(drain.elevation[size_t(a)]) - drain.elevation[size_t(b)];
    if (halfWidth <= 0.0 || !(chordSq > 0.0) || lengthM <= 0.0 || fall <= 0.0) return {};
    std::array<int32_t, 2> banks{-1, -1};
    for (const int32_t peer : detail.neighbors[size_t(a)]) {
        if (peer < 0 || std::find(detail.neighbors[size_t(b)].begin(), detail.neighbors[size_t(b)].end(), peer) ==
                            detail.neighbors[size_t(b)].end())
            continue;
        const int side = dot(axis, detail.centre[size_t(peer)]) > 0.0 ? 0 : 1;
        if (banks[size_t(side)] >= 0) return {};
        banks[size_t(side)] = peer;
    }
    if (banks[0] < 0 || banks[1] < 0) return {};
    ChannelCandidate candidate;
    candidate.reach.rim = {from, to, detail.centre[size_t(banks[0])], detail.centre[size_t(banks[1])]};
    std::array<double, 2> rise;
    for (size_t side = 0; side < banks.size(); ++side) {
        const geometry::Vec3 opposite = detail.centre[size_t(banks[side])];
        const double t = dot(opposite - from, chord) / chordSq;
        const double run = length(opposite - (from + chord * t)) * geometry::PlanetRadius;
        if (!(run > 0.0)) return {};
        const double fraction = halfWidth / run;
        if (!(fraction > 0.0 && fraction <= hydrology::ChannelMaxBankShare)) return {};
        candidate.reach.fraction[side] = fraction;
        candidate.cutAreaM2 += geometry::PlanetRadius * geometry::PlanetRadius * geometry::sphericalExcess(from, to, opposite) * hydrology::channelCutShare(fraction);
        const double axisZ = std::fma(t, double(drain.elevation[size_t(b)]) - double(drain.elevation[size_t(a)]),
                                      double(drain.elevation[size_t(a)]));
        rise[side] = fraction * (double(drain.elevation[size_t(banks[side])]) - axisZ);
    }
    // The outlet ramp cannot rise above the longitudinal grade. Use as much
    // of this grade as needed to contain the incoming mean flow at the rim.
    const double limit = hydrology::ChannelEndRampShare * fall;
    double lo = 0.0, hi = limit;
    for (int i = 0; i < 24; ++i) {
        const double depth = std::midpoint(lo, hi);
        const hydrology::RiverSection bank{halfWidth, halfWidth, depth + rise[0], depth + rise[1], fall / lengthM};
        if (hydrology::riverSectionAtDepth(bank, depth).dischargeM3ps < discharge) lo = depth;
        else hi = depth;
    }
    candidate.maximumDepthM = hi;
    return candidate;
}

} // namespace detail

double channelWidth(double dischargeM3ps) {
    // Leopold & Maddock (1953), Eq. 1 with downstream exponent 0.5, unified with
    // RiverSettling.cpp (W_c = 4 * sqrt(Q_s)). See credits/hydrology.md and credits/landscape.md.
    return hydrology::FluvialChannelWidthCoeff * std::sqrt(std::max(0.0, dischargeM3ps));
}

std::vector<std::array<double, 4>> channelCutBulkByOwner(const grid::IcoGrid& grid, const Channels& channels) {
    std::vector<std::array<double, 4>> bulk(size_t(grid.cells));
    int32_t hint = -1;
    for (const Channel& cut : channels.cuts) {
        const geometry::Vec3 center = normalized(cut.rim[0] + cut.rim[1]);
        const int32_t owner = grid::locateCellUnit(grid, center, hint);
        hint = owner;
        double cutArea = 0.0;
        for (size_t side = 0; side < 2; ++side) {
            const double faceArea = geometry::PlanetRadius * geometry::PlanetRadius *
                geometry::sphericalExcess(cut.rim[0], cut.rim[1], cut.rim[2 + side]);
            cutArea += faceArea * hydrology::channelCutShare(cut.fraction[side]);
        }
        for (size_t layer = 0; layer < 4; ++layer)
            bulk[size_t(owner)][layer] += cut.depthM[layer] * cutArea;
    }
    return bulk;
}

void limitChannels(const ChannelEvolutionContext& ctx, const landform::Landform& bed, Channels& channels) {
    static thread_local std::vector<int32_t> faces;
    int32_t hint = -1;
    std::erase_if(channels.cuts, [&](Channel& reach) {
        channelCoarseFaces(ctx.grid, reach, faces, hint);
        if (!faces.empty()) hint = ctx.grid.triangles[size_t(faces.front())].v[0];
        return !detail::constrainChannel(reach, detail::channelBedCapacity(ctx, bed, faces));
    });
    indexChannels(ctx.grid, channels);
}

} // namespace derivean::channels
