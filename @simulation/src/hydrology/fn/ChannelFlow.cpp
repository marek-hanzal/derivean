#include "hydrology/fn/ChannelFlow.hpp"

#include "astronomy/constant/Sky.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Metric.hpp"
#include "geomorphology/fn/Landform.hpp"
#include "geomorphology/fn/LandformFlow.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "hydrology/fn/ChannelProfile.hpp"
#include "hydrology/type/Channels.hpp"
#include "planet/type/Planet.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace derivean::hydrology {
namespace {

bool drySupport(const geomorphology::LandformColumn& column) {
    return column.solid && column.stableBasin && !column.submerged;
}

bool hasVertex(int32_t vertex, std::size_t count) {
    return vertex >= 0 && std::size_t(vertex) < count;
}

double uncutHeight(const planet::Planet& planet, geometry::Vec3 point, int32_t coarseHint) {
    int32_t coarseFace = -1;
    const auto tri = grid::locateTriangleUnit(*planet.grid, point, coarseHint, &coarseFace);
    const auto broad = geomorphology::sampleLandformLayers(*planet.landform, tri, coarseFace);
    return std::accumulate(broad.begin(), broad.end(), grid::sampleField(planet.topography.elevation, tri));
}

bool followsGrade(const planet::Planet& planet, geometry::Vec3 from, geometry::Vec3 to, double start, double incision, int32_t hint) {
    // Rays across the end ramps and interior catch moved cuts that now
    // cross a sill of the broad terrain. Hydraulic slope is still a reach mean.
    constexpr int Sections = 8;
    constexpr double Roundoff = 16.0 * std::numeric_limits<float>::epsilon();
    double previous = start;
    for (int i = 1; i <= Sections; ++i) {
        const double t = double(i) / Sections;
        const double taper = std::min({t / ChannelEndRampShare, (1.0 - t) / ChannelEndRampShare, 1.0});
        const double height = uncutHeight(planet, normalized(from * (1.0 - t) + to * t), hint) - taper * incision;
        if (height - previous > Roundoff * std::max(std::abs(height), std::abs(previous))) return false;
        previous = height;
    }
    return true;
}

struct BankGeometry {
    double runM{}, riseM{}, uncutRiseM{};
    ChannelWaterSection volume;
};

BankGeometry bankGeometry(const Channel& channel, std::size_t side,
                          const std::array<double, 4>& height, double depth) {
    const geometry::Vec3 from = channel.rim[0], to = channel.rim[1], opposite = channel.rim[side + 2];
    const geometry::Vec3 chord = to - from;
    const double chordSq = dot(chord, chord);
    if (!(chordSq > 0.0)) return {};
    const double along = dot(opposite - from, chord) / chordSq;
    if (!(along >= 0.0 && along <= 1.0)) return {};

    const double fraction = channel.fraction[side];
    const double rise = height[side + 2] - std::fma(along, height[1] - height[0], height[0]);
    const double run = length(opposite - (from + chord * along)) * geometry::PlanetRadius;
    const double area = geometry::PlanetRadius * geometry::PlanetRadius * geometry::sphericalExcess(from, to, opposite);
    return {fraction * run, std::fma(fraction, rise, depth), rise,
            channelWaterSection(area, fraction, depth, rise)};
}

} // namespace

std::vector<RoutedChannel> routeChannelWater(const planet::Planet& planet,
                                             std::span<const geomorphology::LandformColumn> columns,
                                             const geomorphology::LandformDrainage& drainage) {
    std::vector<RoutedChannel> result;
    if (!planet.grid || !planet.landform || !planet.landform->grid || !planet.landform->channels) return result;
    const auto& detail = *planet.landform->grid;
    if (columns.size() != detail.centre.size() || drainage.reach.size() != columns.size()) return result;
    const auto& channels = planet.landform->channels->cuts;
    result.reserve(channels.size());
    int32_t lastA = -1;
    for (std::size_t i = 0; i < channels.size(); ++i) {
        const auto& channel = channels[i];
        const double depth = std::accumulate(channel.depthM.begin(), channel.depthM.end(), 0.0);
        if (!(depth > 0.0) || !std::isfinite(depth)) continue;

        const auto& [from, to, leftRim, rightRim] = channel.rim;
        const int32_t a = grid::locateDetailVertex(detail, from, lastA);
        lastA = a;
        const auto& flow = drainage.reach[size_t(a)];
        if (!drySupport(columns[size_t(a)]) || !(flow.dischargeM3Yr > 0.0) || !std::isfinite(flow.dischargeM3Yr) ||
            !hasVertex(flow.outlet, columns.size())) continue;
        const int32_t b = grid::locateDetailVertex(detail, to, a);
        if (b == a || flow.downstream != b || !drySupport(columns[size_t(b)]) ||
            drainage.reach[size_t(b)].outlet != flow.outlet || !columns[size_t(flow.outlet)].submerged ||
            !std::isfinite(columns[size_t(flow.outlet)].head)) continue;

        const std::array nearest{a, b, grid::locateDetailVertex(detail, leftRim, a),
                                      grid::locateDetailVertex(detail, rightRim, a)};
        if (!drySupport(columns[size_t(nearest[2])]) || !drySupport(columns[size_t(nearest[3])])) continue;
        std::array<double, 4> height;
        double standingHead = columns[size_t(a)].head;
        for (std::size_t k = 0; k < nearest.size(); ++k) {
            standingHead = std::max(standingHead, double(columns[size_t(nearest[k])].head));
            height[k] = uncutHeight(planet, channel.rim[k], detail.anchors[size_t(nearest[k])].owner);
        }
        if (*std::min_element(height.begin(), height.end()) < standingHead) continue;

        const geometry::Vec3 chord = to - from, axis = normalized(cross(from, chord));
        const double lengthM = length(chord) * geometry::PlanetRadius;
        const double drop = height[0] - height[1];
        // The returning end ramp adds its full height over its share of the
        // longitudinal reach. Recheck the grade after the rim has moved.
        if (!(lengthM > 0.0 && dot(axis, axis) > 0.0 && drop >= depth / ChannelEndRampShare) ||
            !followsGrade(planet, from, to, height[0], depth, detail.anchors[size_t(a)].owner)) continue;

        const auto left = bankGeometry(channel, 0, height, depth);
        const auto right = bankGeometry(channel, 1, height, depth);
        if (!(left.volume.quadratic > 0.0 && right.volume.quadratic > 0.0)) continue;
        const RiverSection section{left.runM, right.runM, left.riseM, right.riseM, drop / lengthM};
        const auto solved = solveRiverSection(section, flow.dischargeM3Yr / astronomy::JulianYear);
        const auto water = riverSectionAtDepth(section, std::min(depth, solved.depthM));
        if (!(water.depthM > 0.0 && water.dischargeM3ps > 0.0)) continue;

        result.push_back({uint32_t(i), flow.outlet, section, water, axis, lengthM,
                          left.volume.quadratic + right.volume.quadratic,
                          left.volume.cubic + right.volume.cubic, {left.uncutRiseM, right.uncutRiseM}});
    }
    return result;
}

} // namespace derivean::hydrology
