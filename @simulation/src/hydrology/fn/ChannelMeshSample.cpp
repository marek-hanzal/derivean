#include "hydrology/fn/ChannelMesh.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "hydrology/fn/ChannelProfile.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>

namespace derivean::hydrology {
namespace {

constexpr double PlaneRoundoff = 64.0 * std::numeric_limits<double>::epsilon();

using Triangle = std::array<geometry::Vec3, 3>;

Triangle bankVertices(const Channel& channel, int side) {
    assert(side == 0 || side == 1);
    return {channel.rim[0], channel.rim[1], channel.rim[size_t(side) + 2]};
}

Triangle edgePlanes(const Triangle& triangle) {
    Triangle planes;
    for (size_t i = 0; i < planes.size(); ++i) {
        const geometry::Vec3 a = triangle[(i + 1) % 3];
        planes[i] = cross(a, triangle[(i + 2) % 3] - a);
    }
    return planes;
}

geometry::Vec3 faceNormal(const Triangle& triangle) {
    return cross(triangle[1] - triangle[0], triangle[2] - triangle[0]);
}

double channelRimWidth(const Channel& channel) {
    const geometry::Vec3 origin = channel.rim[0];
    const geometry::Vec3 axis = normalized(cross(origin, channel.rim[1] - origin));
    const geometry::Vec3 midpoint = (origin + channel.rim[1]) * 0.5;
    double width = 0.0;
    for (size_t side = 0; side < channel.fraction.size(); ++side) {
        const double fraction = channel.fraction[side];
        const geometry::Vec3 bank = midpoint * (1.0 - fraction) + channel.rim[side + 2] * fraction;
        const double across = dot(axis, bank);
        width += geometry::PlanetRadius * core::exact::atan2(std::abs(across), length(bank - axis * across));
    }
    return width;
}

} // namespace

ChannelWeights channelWeights(const Channel& channel, int side, geometry::Vec3 direction) {
    const Triangle vertices = bankVertices(channel, side);
    const geometry::Vec3 normal = faceNormal(vertices);
    const double orientation = dot(normal, vertices[0]);
    const double denominator = dot(normal, direction);
    if (orientation == 0.0 || denominator * std::copysign(1.0, orientation) <= 0.0) return {};

    const auto edges = edgePlanes(vertices);
    ChannelWeights result;
    for (size_t i = 0; i < edges.size(); ++i) {
        const double coordinate = dot(edges[i], direction - vertices[(i + 1) % 3]);
        const double weight = coordinate / denominator;
        const double margin = PlaneRoundoff * length(edges[i]);
        if (coordinate * std::copysign(1.0, denominator) < -margin) return {};
        result.bary[i] = std::max(0.0, weight);
        const geometry::Vec3 derivative = edges[i] - normal * weight;
        result.gradient[i] = (derivative - direction * dot(derivative, direction))
            * (1.0 / (geometry::PlanetRadius * denominator));
    }
    const double sum = std::accumulate(result.bary.begin(), result.bary.end(), 0.0);
    if (!(sum > 0.0)) return {};
    for (double& weight : result.bary) weight /= sum;
    result.inside = true;
    return result;
}

void indexChannels(const grid::IcoGrid& grid, Channels& channels) {
    channels.faceOffsets.assign(channels.cuts.empty() ? 0 : grid.triangles.size() + 1, 0);
    channels.supported.assign(channels.cuts.empty() ? 0 : size_t(grid.cells), 0);
    channels.widthM.resize(channels.cuts.size());
    std::vector<std::pair<int32_t, uint32_t>> incidence;
    std::vector<int32_t> faces;
    int32_t hint = -1;
    for (uint32_t i = 0; i < channels.cuts.size(); ++i) {
        const auto& cut = channels.cuts[i];
        channels.widthM[i] = channelRimWidth(cut);
        channelCoarseFaces(grid, cut, faces, hint);
        if (!faces.empty()) hint = grid.triangles[size_t(faces.front())].v[0];
        for (int32_t face : faces) {
            incidence.emplace_back(face, i);
            ++channels.faceOffsets[size_t(face) + 1];
            for (int32_t corner : grid.triangles[size_t(face)].v) channels.supported[size_t(corner)] = 1;
        }
    }
    std::partial_sum(channels.faceOffsets.begin(), channels.faceOffsets.end(), channels.faceOffsets.begin());
    auto write = channels.faceOffsets;
    channels.faceIndices.resize(incidence.size());
    for (const auto& [face, cut] : incidence) channels.faceIndices[write[size_t(face)]++] = cut;
}

geomorphology::LandformSample sampleChannelTerrain(const Channels& channels, const grid::IcoGrid& grid,
                                                   const grid::TriangleSample& coarse, geometry::Vec3 direction,
                                                   double footprintM, int32_t coarseFace) {
    geomorphology::LandformSample result;
    if (channels.supported.empty() || !channels.supported[size_t(coarse.v[0])] ||
        !channels.supported[size_t(coarse.v[1])] || !channels.supported[size_t(coarse.v[2])]) return result;
    const int32_t face = coarseFace >= 0 ? coarseFace : grid::coarseFaceOf(grid, coarse.v);
    for (uint32_t i = channels.faceOffsets[size_t(face)]; i < channels.faceOffsets[size_t(face) + 1]; ++i) {
        const uint32_t index = channels.faceIndices[i];
        const auto& cut = channels.cuts[index];
        const double width = channels.widthM[index];
        if (!(width > 0.0) || footprintM >= 2.0 * width) continue;
        // The narrow cut and its broad compensation represent zero net rock.
        // Fade both toward the regional average when the cross section is unresolved.
        const double resolved = std::clamp(2.0 - footprintM / width, 0.0, 1.0);
        for (int side = 0; side < 2; ++side) {
            const auto local = channelWeights(cut, side, direction);
            if (!local.inside) continue;
            const auto profile = sampleChannelProfile(local.bary, cut.fraction[size_t(side)]);
            double depthSum = 0.0;
            for (size_t layer = 0; layer < cut.depthM.size(); ++layer) {
                result.layers[layer] += float(cut.depthM[layer] * resolved * profile.value);
                depthSum += cut.depthM[layer];
            }
            for (size_t k = 0; k < local.gradient.size(); ++k)
                result.gradient = result.gradient + local.gradient[k] * (depthSum * resolved * profile.gradient[k]);
            break;
        }
    }
    return result;
}

} // namespace derivean::hydrology
