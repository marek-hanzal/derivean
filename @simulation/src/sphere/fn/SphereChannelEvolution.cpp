// Material transport and allocation of persistent subgrid cuts (337 lines).
// Their profile and spatial lookup have their own owners.
#include "sphere/fn/SphereChannelEvolution.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Metric.hpp"
#include "petrology/constant/Crust.hpp"
#include "sphere/constant/Fluvial.hpp"
#include "sphere/fn/ChannelProfile.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "sphere/fn/RiverSection.hpp"
#include "sphere/fn/SphereChannelMesh.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "sphere/fn/SphereLandformFlow.hpp"
#include "ocean/fn/Marine.hpp"
#include "sphere/type/SphereChannels.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <utility>

namespace derivean::sim {
namespace {

constexpr std::array<double, 4> Bulk{1.0, 1.0, petrology::FelsicDensity / petrology::SedimentDensity, petrology::BasaltDensity / petrology::SedimentDensity};
constexpr double LayerSampleGuard = 1.0 - 8.0 * std::numeric_limits<float>::epsilon();

struct BedCapacity {
    std::array<double, 4> layers;
    double dryMargin, wetMargin;
    double head;
    bool stable{};
};

double headAt(const planet::Planet& planet, int32_t i) {
    const double fresh = planet.hydrology.freshwaterLevel.empty() ? ocean::DryWaterLevel : planet.hydrology.freshwaterLevel[size_t(i)];
    return std::max(ocean::marineLevelAt(planet, size_t(i)), fresh);
}

BedCapacity capacity(const planet::Planet& planet, const SphereLandform& bed, std::span<const int32_t> faces) {
    if (faces.empty()) return {};
    const auto& grid = *planet.grid;
    const double head = headAt(planet, grid.triangles[size_t(faces.front())].v.front());
    const double inf = std::numeric_limits<double>::infinity();
    BedCapacity result{{inf, inf, inf, inf}, inf, inf, head, true};
    for (const int32_t face : faces) {
        std::array<double, 4> base{inf, inf, inf, inf}, relief{inf, inf, inf, inf};
        double low = inf, high = -inf, reliefLow = inf, reliefHigh = -inf;
        bool seaCanReach = planet.ocean.oceanMask.empty();
        for (const int32_t i : grid.triangles[size_t(face)].v) {
            if (planet.crust.magmaShare[size_t(i)] >= 0.35f || headAt(planet, i) != head) return {};
            const double area = grid.area[size_t(i)];
            const double basaltCover = planet.crust.basaltSediment.empty() ? 0.0 : planet.crust.basaltSediment[size_t(i)];
            const std::array stocks{planet.crust.felsic[size_t(i)], planet.crust.basalt[size_t(i)],
                                    planet.crust.sediment[size_t(i)], basaltCover};
            for (size_t layer = 0; layer < base.size(); ++layer) {
                const double thickness = stocks[layer] * Bulk[layer] / area;
                base[layer] = std::min(base[layer], thickness);
            }
            high = std::max(high, double(planet.topography.elevation[size_t(i)]));
            low = std::min(low, double(planet.topography.elevation[size_t(i)]));
            seaCanReach |= !planet.ocean.oceanMask.empty() && planet.ocean.oceanMask[size_t(i)] > ocean::OceanMaskCutoff;
        }
        // Always scan all 15 detail vertices of this coarse triangle via splits[face]:
        // evolveSphereChannels runs before placeRegionalExchange populates bed.active on
        // routing steps, so bed.active cannot guard bed.relief.
        const auto visit = [&](int32_t i) {
            const auto& r = bed.relief[size_t(i)];
            for (size_t layer = 0; layer < relief.size(); ++layer)
                relief[layer] = std::min(relief[layer], double(r[layer]));
            const double offset = double(r[0]) + double(r[1]) + double(r[2]) + double(r[3]);
            reliefLow = std::min(reliefLow, offset);
            reliefHigh = std::max(reliefHigh, offset);
        };
        const auto& split = bed.grid->splits[size_t(face)];
        for (const int32_t i : grid.triangles[size_t(face)].v) visit(i);
        for (const int32_t i : split.edgeMidpoints) visit(i);
        for (int child = 0; child < 3; ++child)
            for (const int32_t i : split.childMidpoints[size_t(child)]) visit(i);
        for (size_t layer = 0; layer < base.size(); ++layer)
            result.layers[layer] = std::min(result.layers[layer], LayerSampleGuard * std::max(0.0, base[layer] + relief[layer]));
        if (head != ocean::DryWaterLevel) result.wetMargin = std::min(result.wetMargin, head - (high + reliefHigh));
        else if (seaCanReach && planet.ocean.surfaceWater > 0.0 && planet.ocean.seaLevel != ocean::DryWaterLevel)
            result.dryMargin = std::min(result.dryMargin, low + reliefLow - planet.ocean.seaLevel);
    }
    if (result.dryMargin < 0.0 || result.wetMargin < 0.0) return {};
    // Sampled signed layer heights round to floats before addition. Keep
    // that rounding inside the partition at a bank exactly on its head.
    result.dryMargin *= LayerSampleGuard;
    result.wetMargin *= LayerSampleGuard;
    return result;
}

bool constrain(SphereChannel& reach, const BedCapacity& stock) {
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

geometry::Vec3 velocityAt(const planet::Planet& planet, geometry::Vec3 point, int32_t& hint) {
    const auto tri = grid::locateTriangleUnit(*planet.grid, point, hint);
    hint = tri.v[0];
    geometry::Vec3 velocity;
    for (size_t i = 0; i < tri.v.size(); ++i)
        velocity = velocity + planet.lid.velocity[size_t(tri.v[i])] * tri.w[i];
    return velocity - point * dot(point, velocity);
}

geometry::Vec3 rotationRate(const planet::Planet& planet, const SphereChannel& reach, int32_t& hint) {
    const geometry::Vec3 center = normalized(reach.rim[0] + reach.rim[1]);
    const geometry::Vec3 translation = cross(center, velocityAt(planet, center, hint)) * (1.0 / geometry::PlanetRadius);
    // Fit the remaining spin to the material velocities at the two ends of
    // the centreline. A patch at a rotation pole can spin in place.
    double spin = 0.0, support = 0.0;
    for (const geometry::Vec3 point : {reach.rim[0], reach.rim[1]}) {
        const geometry::Vec3 tangent = cross(center, point);
        const geometry::Vec3 residual = velocityAt(planet, point, hint) * (1.0 / geometry::PlanetRadius) - cross(translation, point);
        spin += dot(tangent, residual);
        support += dot(tangent, tangent);
    }
    return support > 0.0 ? translation + center * (spin / support) : translation;
}

void rotateChannel(SphereChannel& reach, geometry::Vec3 rate, double years) {
    const double speed = length(rate);
    if (speed <= 0.0) return;
    const geometry::Vec3 axis = rate * (1.0 / speed);
    const double cosine = core::exact::cos(speed * years), sine = core::exact::sin(speed * years);
    // Rigid local rotation preserves the paired cut and restoration areas.
    for (geometry::Vec3& corner : reach.rim)
        corner = normalized(corner * cosine + cross(axis, corner) * sine +
                            axis * (dot(axis, corner) * (1.0 - cosine)));
}

void moveChannel(const planet::Planet& planet, SphereChannel& reach, double years, int32_t& hint) {
    if (planet.lid.velocity.empty() || years <= 0.0) return;
    SphereChannel mid = reach;
    rotateChannel(mid, rotationRate(planet, reach, hint), 0.5 * years);
    rotateChannel(reach, rotationRate(planet, mid, hint), years);
}

struct ChannelCandidate {
    SphereChannel reach;
    double cutAreaM2{};
    double maximumDepthM{};
};

ChannelCandidate makeCandidate(const grid::DetailGrid& detail, const LandformDrainage& drain, int32_t a) {
    const int32_t b = drain.reach[size_t(a)].downstream;
    const double discharge = drain.reach[size_t(a)].dischargeM3Yr / astronomy::JulianYear;
    const double halfWidth = 0.5 * sphereChannelWidth(discharge);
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
        if (!(fraction > 0.0 && fraction <= ChannelMaxBankShare)) return {};
        candidate.reach.fraction[side] = fraction;
        candidate.cutAreaM2 += geometry::PlanetRadius * geometry::PlanetRadius * geometry::sphericalExcess(from, to, opposite) * channelCutShare(fraction);
        const double axisZ = std::fma(t, double(drain.elevation[size_t(b)]) - double(drain.elevation[size_t(a)]),
                                      double(drain.elevation[size_t(a)]));
        rise[side] = fraction * (double(drain.elevation[size_t(banks[side])]) - axisZ);
    }
    // The outlet ramp cannot rise above the longitudinal grade. Use as much
    // of this grade as needed to contain the incoming mean flow at the rim.
    const double limit = ChannelEndRampShare * fall;
    double lo = 0.0, hi = limit;
    for (int i = 0; i < 24; ++i) {
        const double depth = std::midpoint(lo, hi);
        const RiverSection bank{halfWidth, halfWidth, depth + rise[0], depth + rise[1], fall / lengthM};
        if (riverSectionAtDepth(bank, depth).dischargeM3ps < discharge) lo = depth;
        else hi = depth;
    }
    candidate.maximumDepthM = hi;
    return candidate;
}

} // namespace

double sphereChannelWidth(double dischargeM3ps) {
    // Leopold & Maddock (1953), Eq. 1 with downstream exponent 0.5, unified with
    // SphereRivers.cpp (W_c = 4 * sqrt(Q_s)). See credits/hydrology.md and credits/landscape.md.
    return FluvialChannelWidthCoeff * std::sqrt(std::max(0.0, dischargeM3ps));
}

std::shared_ptr<SphereChannels> evolveSphereChannels(
    const planet::Planet& planet, const SphereLandform& bed, const SphereChannels* previous,
    std::span<hydrology::RiverExchange> exchange, const LandformDrainage* drainage, double years) {
    if (!previous && !drainage) return {};
    auto next = std::make_shared<SphereChannels>();
    const auto& grid = *planet.grid;
    // Flat generation-stamped face-occupancy list avoids O(faces) per-call vector allocations.
    struct ChannelScratch {
        struct Node {
            int32_t cut{};
            int32_t next{};
        };
        uint32_t gen{};
        std::vector<uint32_t> faceStamp;
        std::vector<int32_t> faceHead;
        std::vector<Node> nodes;
        std::vector<int32_t> faces;
        std::vector<std::pair<double, int32_t>> candidates;
    };
    static thread_local ChannelScratch tls;
    if (tls.faceStamp.size() < grid.triangles.size()) {
        tls.faceStamp.assign(grid.triangles.size(), 0);
        tls.faceHead.assign(grid.triangles.size(), -1);
    }
    if (++tls.gen == 0) {
        std::fill(tls.faceStamp.begin(), tls.faceStamp.end(), 0);
        tls.gen = 1;
    }
    const uint32_t gen = tls.gen;
    tls.nodes.clear();
    auto& faces = tls.faces;

    const auto available = [&](const SphereChannel& channel, std::span<const int32_t> faceList) {
        for (const int32_t f : faceList) {
            if (tls.faceStamp[size_t(f)] != gen) continue;
            for (int32_t node = tls.faceHead[size_t(f)]; node >= 0; node = tls.nodes[size_t(node)].next)
                if (sphereChannelsOverlap(channel, next->cuts[size_t(tls.nodes[size_t(node)].cut)])) return false;
        }
        return true;
    };
    const auto place = [&](SphereChannel channel, std::span<const int32_t> faceList) {
        const int32_t cutIndex = int32_t(next->cuts.size());
        for (const int32_t f : faceList) {
            const size_t fi = size_t(f);
            const int32_t prevHead = tls.faceStamp[fi] == gen ? tls.faceHead[fi] : -1;
            const int32_t nodeIdx = int32_t(tls.nodes.size());
            tls.nodes.push_back({cutIndex, prevHead});
            tls.faceStamp[fi] = gen;
            tls.faceHead[fi] = nodeIdx;
        }
        next->cuts.push_back(std::move(channel));
    };
    if (previous) {
        int32_t hint = -1;
        for (SphereChannel channel : previous->cuts) {
            hint = grid::locateCellUnit(grid, normalized(channel.rim[0] + channel.rim[1]), hint);
            moveChannel(planet, channel, years, hint);
            const int32_t owner = grid::locateCellUnit(grid, normalized(channel.rim[0] + channel.rim[1]), hint);
            hint = owner;
            sphereChannelCoarseFaces(grid, channel, faces, owner);
            if (constrain(channel, capacity(planet, bed, faces)) && available(channel, faces))
                place(std::move(channel), faces);
        }
    }

    if (drainage) {
        const auto& mesh = *bed.grid;
        auto& candidates = tls.candidates;
        for (int owner = 0; owner < grid.cells; ++owner) {
            auto& removed = exchange[size_t(owner)].removedM3;
            if (removed == std::array<double, 4>{}) continue;
            candidates.clear();
            for (int k = mesh.ownerOffsets[size_t(owner)]; k < mesh.ownerOffsets[size_t(owner + 1)]; ++k) {
                const int32_t a = mesh.ownedVertices[size_t(k)];
                const auto& r = drainage->reach[size_t(a)];
                if (r.downstream < 0 || r.downstream == r.outlet || r.dischargeM3Yr <= 0.0) continue;
                const double grade = double(drainage->elevation[size_t(a)]) - drainage->elevation[size_t(r.downstream)];
                if (grade > 0.0) candidates.emplace_back(r.dischargeM3Yr * grade, a);
            }
            std::sort(candidates.begin(), candidates.end(), std::greater<>());
            for (const auto& [power, vertex] : candidates) {
                if (removed == std::array<double, 4>{}) break;
                auto proposal = makeCandidate(mesh, *drainage, vertex);
                if (proposal.cutAreaM2 <= 0.0) continue;
                sphereChannelCoarseFaces(grid, proposal.reach, faces, owner);
                const auto stock = capacity(planet, bed, faces);
                if (!stock.stable || stock.head != ocean::DryWaterLevel || !available(proposal.reach, faces)) continue;
                double room = std::min(proposal.maximumDepthM, stock.dryMargin);
                const double depthLimit = room;
                // Only an accepted loss of the same constituent can pay for its local cut.
                for (const size_t layer : {2, 3, 0, 1}) {
                    const double depth = std::clamp(removed[layer] * Bulk[layer] / proposal.cutAreaM2,
                                                    0.0, std::min(room, stock.layers[layer]));
                    proposal.reach.depthM[layer] = depth;
                    room -= depth;
                }
                if (room >= depthLimit) continue;
                for (size_t layer = 0; layer < removed.size(); ++layer)
                    removed[layer] -= std::min(removed[layer], proposal.reach.depthM[layer] * proposal.cutAreaM2 / Bulk[layer]);
                place(std::move(proposal.reach), faces);
            }
        }
    }
    return next->cuts.empty() ? nullptr : next;
}

void limitSphereChannels(const planet::Planet& planet, const SphereLandform& bed, SphereChannels& channels) {
    static thread_local std::vector<int32_t> faces;
    int32_t hint = -1;
    std::erase_if(channels.cuts, [&](SphereChannel& reach) {
        sphereChannelCoarseFaces(*planet.grid, reach, faces, hint);
        if (!faces.empty()) hint = planet.grid->triangles[size_t(faces.front())].v[0];
        return !constrain(reach, capacity(planet, bed, faces));
    });
    indexSphereChannels(*planet.grid, channels);
}

} // namespace derivean::sim
