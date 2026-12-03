// Cohesive spherical footprint geometry, coarse-face indexing and terrain sampling
// for persistent subgrid fluvial channels (263 lines).
#include "sphere/fn/SphereChannelMesh.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "sphere/fn/ChannelProfile.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "grid/fn/DetailGrid.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>

namespace derivean::sim {
namespace {

// Margin for roundoff on unit great-circle plane normals.
constexpr double PlaneRoundoff = 64.0 * std::numeric_limits<double>::epsilon();

using Triangle = std::array<geometry::Vec3, 3>;

Triangle bankVertices(const SphereChannel& channel, int side) {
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

struct TriangleFootprint {
    Triangle vertices;
    Triangle inward{};
    bool valid{};
};

TriangleFootprint footprint(const Triangle& triangle) {
    TriangleFootprint result{triangle};
    const double orientation = dot(faceNormal(triangle), triangle[0]);
    if (orientation == 0.0 || !std::isfinite(orientation)) return result;
    result.inward = edgePlanes(triangle);
    const double sign = std::copysign(1.0, orientation);
    for (geometry::Vec3& plane : result.inward) {
        const double norm = length(plane);
        if (!(norm > 0.0)) return result;
        plane = plane * (sign / norm);
    }
    result.valid = true;
    return result;
}

double minPlaneDistance(const TriangleFootprint& triangle, geometry::Vec3 direction) {
    return std::min({dot(triangle.inward[0], direction), dot(triangle.inward[1], direction),
                     dot(triangle.inward[2], direction)});
}

bool outsideEdge(const TriangleFootprint& a, const TriangleFootprint& b, double threshold) {
    for (geometry::Vec3 plane : a.inward) {
        const auto& v = b.vertices;
        if (std::max({dot(plane, v[0]), dot(plane, v[1]), dot(plane, v[2])}) < threshold) return true;
    }
    return false;
}

bool mayIntersect(const TriangleFootprint& a, const TriangleFootprint& b, double threshold) {
    return a.valid && b.valid && !outsideEdge(a, b, threshold) && !outsideEdge(b, a, threshold);
}

bool interiorsIntersect(const TriangleFootprint& a, const TriangleFootprint& b) {
    if (!mayIntersect(a, b, PlaneRoundoff)) return false;
    geometry::Vec3 interior{};
    for (geometry::Vec3 vertex : a.vertices) {
        const double margin = minPlaneDistance(b, vertex);
        if (margin > PlaneRoundoff) return true;
        if (margin >= -PlaneRoundoff) interior = interior + vertex;
    }
    for (geometry::Vec3 vertex : b.vertices) {
        const double margin = minPlaneDistance(a, vertex);
        if (margin > PlaneRoundoff) return true;
        if (margin >= -PlaneRoundoff) interior = interior + vertex;
    }
    // The closed intersection's vertices are admitted corners and edge
    // crossings. Their sum is strictly inside both cones iff they have area.
    for (geometry::Vec3 edgeA : a.inward) {
        for (geometry::Vec3 edgeB : b.inward) {
            const geometry::Vec3 direction = cross(edgeA, edgeB);
            const double norm = length(direction);
            if (norm <= PlaneRoundoff) continue;
            const geometry::Vec3 vertex = direction * (1.0 / norm);
            for (geometry::Vec3 candidate : {vertex, -vertex})
                if (minPlaneDistance(a, candidate) >= -PlaneRoundoff &&
                    minPlaneDistance(b, candidate) >= -PlaneRoundoff)
                    interior = interior + candidate;
        }
    }
    const geometry::Vec3 witness = normalized(interior);
    return minPlaneDistance(a, witness) > PlaneRoundoff && minPlaneDistance(b, witness) > PlaneRoundoff;
}

double channelWidth(const SphereChannel& channel) {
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

ChannelWeights sphereChannelWeights(const SphereChannel& channel, int side, geometry::Vec3 direction) {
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

void sphereChannelCoarseFaces(const grid::IcoGrid& grid, const SphereChannel& channel,
                              std::vector<int32_t>& found, int32_t hint) {
    const std::array banks{footprint(bankVertices(channel, 0)), footprint(bankVertices(channel, 1))};
    found.clear();
    for (const auto& bank : banks) {
        if (!bank.valid) continue;
        const geometry::Vec3 centre = bank.vertices[0] + bank.vertices[1] + bank.vertices[2];
        int32_t seed = -1;
        const auto sample = grid::locateTriangle(grid, centre, hint, &seed);
        hint = sample.v[0];
        if (seed < 0) seed = grid::coarseFaceOf(grid, sample.v);
        if (found.empty() || found.front() != seed) found.push_back(seed);
    }
    // Walk the connected covering faces. Closed-set half-space tests can
    // admit an extra face but cannot drop a footprint crossing an edge.
    for (size_t i = 0; i < found.size(); ++i) {
        const int32_t face = found[i];
        const auto& v = grid.triangles[size_t(face)].v;
        for (size_t side = 0; side < v.size(); ++side) {
            const int32_t a = v[side], b = v[(side + 1) % 3];
            const auto& neighbors = grid.neighbors[size_t(a)];
            const auto slot = std::find(neighbors.begin(), neighbors.end(), b);
            assert(slot != neighbors.end());
            const auto& edge = grid.edges[size_t(grid.cellEdges[size_t(a)][size_t(slot - neighbors.begin())])];
            const int32_t next = edge.triA == face ? edge.triB : edge.triA;
            if (std::find(found.begin(), found.end(), next) != found.end()) continue;
            const auto& corners = grid.triangles[size_t(next)].v;
            const auto candidate = footprint({grid.centre[size_t(corners[0])],
                                              grid.centre[size_t(corners[1])],
                                              grid.centre[size_t(corners[2])]});
            if (mayIntersect(banks[0], candidate, -PlaneRoundoff) || mayIntersect(banks[1], candidate, -PlaneRoundoff))
                found.push_back(next);
        }
    }
    std::sort(found.begin(), found.end());
}

std::vector<int32_t> sphereChannelCoarseFaces(const grid::IcoGrid& grid, const SphereChannel& channel, int32_t hint) {
    std::vector<int32_t> found;
    sphereChannelCoarseFaces(grid, channel, found, hint);
    return found;
}

void indexSphereChannels(const grid::IcoGrid& grid, SphereChannels& channels) {
    channels.faceOffsets.assign(channels.cuts.empty() ? 0 : grid.triangles.size() + 1, 0);
    channels.supported.assign(channels.cuts.empty() ? 0 : size_t(grid.cells), 0);
    channels.widthM.resize(channels.cuts.size());
    std::vector<std::pair<int32_t, uint32_t>> incidence;
    std::vector<int32_t> faces;
    int32_t hint = -1;
    for (uint32_t i = 0; i < channels.cuts.size(); ++i) {
        const auto& cut = channels.cuts[i];
        channels.widthM[i] = channelWidth(cut);
        sphereChannelCoarseFaces(grid, cut, faces, hint);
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

bool sphereChannelsOverlap(const SphereChannel& a, const SphereChannel& b) {
    const std::array first{footprint(bankVertices(a, 0)), footprint(bankVertices(a, 1))};
    const std::array second{footprint(bankVertices(b, 0)), footprint(bankVertices(b, 1))};
    for (const auto& left : first)
        for (const auto& right : second)
            if (interiorsIntersect(left, right)) return true;
    return false;
}

LandformSample sampleSphereChannelTerrain(const SphereChannels& channels, const grid::IcoGrid& grid,
                                         const grid::TriangleSample& coarse, geometry::Vec3 direction, double footprintM,
                                         int32_t coarseFace) {
    LandformSample result;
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
            const auto local = sphereChannelWeights(cut, side, direction);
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

} // namespace derivean::sim
