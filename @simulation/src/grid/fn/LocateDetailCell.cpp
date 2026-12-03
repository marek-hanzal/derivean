#include "grid/fn/DetailGrid.hpp"

#include "grid/fn/IcoGrid.hpp"

#include <algorithm>
#include <cassert>
#include <span>

namespace derivean::grid {
namespace {

using Vertices = std::array<int32_t, 3>;
using Weights = std::array<double, 3>;
constexpr int32_t Children = 4;
constexpr int32_t Descendants = Children * Children;

Weights anchorWeights(const DetailAnchor& anchor) {
    return {std::max(0.0, 1.0 - (anchor.weightB + anchor.weightC)), anchor.weightB, anchor.weightC};
}

Vertices childFace(const Vertices& face, const Vertices& midpoint, int32_t child) {
    if (child == 3) return midpoint;
    return {face[child], midpoint[child], midpoint[(child + 2) % 3]};
}

int32_t nearestVertex(std::span<const geometry::Vec3> centres, std::span<const std::array<int32_t, 6>> neighbors,
                      geometry::Vec3 direction, int32_t hint) {
    double bestDot = dot(direction, centres[hint]);
    for (;;) {
        int32_t best = hint;
        for (int32_t neighbor : neighbors[hint]) {
            if (neighbor < 0) break;
            const double value = dot(direction, centres[neighbor]);
            if (value > bestDot || (value == bestDot && neighbor < best)) {
                bestDot = value;
                best = neighbor;
            }
        }
        if (best == hint) return best;
        hint = best;
    }
}

int32_t containingChild(const Weights& weights) {
    for (int32_t i = 0; i < 3; ++i)
        if (weights[i] >= weights[(i + 1) % 3] + weights[(i + 2) % 3]) return i;
    return 3;
}

Weights childWeights(const DetailGrid& grid, const Vertices& midpoints, int32_t child, const Weights& weights) {
    const auto scale = [&](int32_t edge) { return grid.chordLengths[midpoints[edge] - grid.coarse->cells]; };
    if (child < 3) {
        const int32_t b = (child + 1) % 3, c = (child + 2) % 3;
        return {std::max(0.0, weights[child] - (weights[b] + weights[c])), weights[b] * scale(child), weights[c] * scale(c)};
    }
    Weights result;
    for (int32_t k = 0; k < 3; ++k)
        result[k] = 0.5 * (weights[k] + weights[(k + 1) % 3] - weights[(k + 2) % 3]) * scale(k);
    return result;
}

} // namespace

TriangleSample detailAnchorAt(const DetailGrid& grid, int32_t vertex) {
    const auto& anchor = grid.anchors[vertex];
    return {grid.coarse->triangles[anchor.triangle].v, anchorWeights(anchor)};
}

int32_t coarseFaceOf(const IcoGrid& grid, const std::array<int32_t, 3>& vertices) {
    const auto [a, b, c] = vertices;
    const auto& neighbors = grid.neighbors[size_t(a)];
    const auto slot = std::find(neighbors.begin(), neighbors.end(), b);
    assert(slot != neighbors.end());
    const auto& edge = grid.edges[size_t(grid.cellEdges[size_t(a)][size_t(slot - neighbors.begin())])];
    const auto& left = grid.triangles[size_t(edge.triA)].v;
    return std::find(left.begin(), left.end(), c) != left.end() ? edge.triA : edge.triB;
}

std::array<int32_t, 3> detailFaceAt(const DetailGrid& grid, int32_t face) {
    const int32_t root = face / Descendants, first = (face / Children) % Children, second = face % Children;
    const auto& split = grid.splits[root];
    const auto parent = childFace(grid.coarse->triangles[root].v, split.edgeMidpoints, first);
    return childFace(parent, split.childMidpoints[first], second);
}

TriangleSample locateDetailTriangle(const DetailGrid& grid, const TriangleSample& coarseSample,
                                    int32_t* faceOut, int32_t coarseFace) {
    const auto& coarse = *grid.coarse;
    const int32_t root = coarseFace >= 0 ? coarseFace : coarseFaceOf(coarse, coarseSample.v);
    const auto& face = coarse.triangles[root].v;
    const auto& split = grid.splits[root];
    Weights weights;
    for (int k = 0; k < 3; ++k) {
        const int32_t fk = face[k];
        weights[k] = (coarseSample.v[0] == fk) ? coarseSample.w[0]
                   : (coarseSample.v[1] == fk) ? coarseSample.w[1]
                                               : coarseSample.w[2];
    }

    // In homogeneous barycentrics a corner child contains weights whose corner exceeds the other
    // two together. Chord-length factors convert the midpoint basis before repeating in the next child.
    const int32_t first = containingChild(weights);
    const auto inside = childWeights(grid, split.edgeMidpoints, first, weights);
    const int32_t second = containingChild(inside);
    weights = childWeights(grid, split.childMidpoints[first], second, inside);
    const double invSum = 1.0 / (weights[0] + weights[1] + weights[2]);
    weights[0] *= invSum;
    weights[1] *= invSum;
    weights[2] *= invSum;
    if (faceOut) *faceOut = Descendants * root + Children * first + second;
    const auto parent = childFace(face, split.edgeMidpoints, first);
    return {childFace(parent, split.childMidpoints[first], second), weights};
}

int32_t locateDetailVertex(const DetailGrid& grid, geometry::Vec3 direction, int32_t hint) {
    if (hint < 0 || hint >= int32_t(grid.centre.size())) hint = locateCell(*grid.coarse, direction);
    return nearestVertex(grid.centre, grid.neighbors, normalized(direction), hint);
}

} // namespace derivean::grid
