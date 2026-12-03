// Midpoint topology, lumped areas and spherical lookup use the same nested mesh (288 lines).
#include "sphere/fn/SphereDetailGrid.hpp"

#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Metric.hpp"
#include "sphere/fn/IcoGrid.hpp"

#include <algorithm>
#include <cassert>
#include <numbers>
#include <numeric>
#include <span>
#include <unordered_map>
#include <utility>

namespace derivean::sim {
namespace {

using Vertices = std::array<int32_t, 3>;
using Weights = std::array<double, 3>;
using Midpoints = std::unordered_map<uint64_t, int32_t>;
constexpr int32_t Children = 4;
constexpr int32_t Descendants = Children * Children;

Weights anchorWeights(const SphereDetailAnchor& anchor) {
    return {std::max(0.0, 1.0 - (anchor.weightB + anchor.weightC)), anchor.weightB, anchor.weightC};
}

Vertices childFace(const Vertices& face, const Vertices& midpoint, int32_t child) {
    if (child == 3) return midpoint;
    return {face[child], midpoint[child], midpoint[(child + 2) % 3]};
}

uint64_t edgeKey(int32_t a, int32_t b) {
    return (uint64_t(std::min(a, b)) << 32) | uint32_t(std::max(a, b));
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

void addAnchor(const SphereDetailGrid& grid, int32_t vertex, const Vertices& face,
               double coefficientSum, Weights& coefficients) {
    const auto& anchor = grid.anchors[vertex];
    const auto& original = grid.coarse->triangles[anchor.triangle].v;
    const auto weights = anchorWeights(anchor);
    for (int k = 0; k < 3; ++k) {
        if (weights[k] == 0.0) continue;
        const auto corner = std::find(face.begin(), face.end(), original[k]);
        assert(corner != face.end());
        coefficients[corner - face.begin()] += weights[k] * coefficientSum;
    }
}

Vertices splitFace(SphereDetailGrid& grid, std::vector<double>& coefficientSum, Midpoints& known,
                   const Vertices& face, int32_t coarseFace) {
    Vertices midpoints;
    const auto& coarse = *grid.coarse;
    const auto& original = coarse.triangles[coarseFace].v;
    for (int k = 0; k < 3; ++k) {
        const int32_t a = face[k], b = face[(k + 1) % 3];
        const auto [entry, inserted] = known.try_emplace(edgeKey(a, b), int32_t(grid.centre.size()));
        if (inserted) {
            const geometry::Vec3 chord = grid.centre[a] + grid.centre[b];
            const double norm = length(chord);
            const geometry::Vec3 direction = chord * (1.0 / norm);
            grid.centre.push_back(direction);
            grid.chordLengths.push_back(norm);

            // Keep the homogeneous coefficients of each unit vector when
            // adding the endpoints. Interpolation weights alone are affine
            // in the chord plane and need this scale on the sphere.
            Weights coefficients{};
            addAnchor(grid, a, original, coefficientSum[a], coefficients);
            addAnchor(grid, b, original, coefficientSum[b], coefficients);
            const double sum = coefficients[0] + coefficients[1] + coefficients[2];
            coefficientSum.push_back(sum / norm);
            const double weightB = coefficients[1] / sum;
            const double weightC = coefficients[0] == 0.0 ? 1.0 - weightB : coefficients[2] / sum;
            const int32_t owner = nearestVertex(coarse.centre, coarse.neighbors, direction, original[0]);
            grid.anchors.push_back({owner, coarseFace, weightB, weightC});
            grid.acrossSeam.push_back(-1);
        } else {
            const int32_t vertex = entry->second;
            const int32_t first = grid.anchors[vertex].triangle;
            if (first != coarseFace) {
                const auto& from = coarse.triangles[first].v;
                for (int32_t corner : original)
                    if (std::find(from.begin(), from.end(), corner) == from.end()) grid.acrossSeam[vertex] = corner;
            }
        }
        midpoints[k] = entry->second;
    }
    return midpoints;
}

void buildSplits(SphereDetailGrid& grid) {
    const auto& coarse = *grid.coarse;
    const int32_t faces = int32_t(coarse.triangles.size());
    const size_t newVertices = size_t(faces) * 15 / 2;
    grid.centre = coarse.centre;
    grid.centre.reserve(coarse.cells + newVertices);
    grid.anchors.resize(coarse.cells);
    grid.anchors.reserve(coarse.cells + newVertices);
    grid.acrossSeam.assign(coarse.cells, -1);
    grid.acrossSeam.reserve(coarse.cells + newVertices);
    grid.chordLengths.reserve(newVertices);
    grid.splits.resize(faces);

    std::vector<double> coefficientSum(coarse.cells, 1.0);
    coefficientSum.reserve(coarse.cells + newVertices);
    for (int32_t i = 0; i < faces; ++i) {
        const auto& face = coarse.triangles[i].v;
        for (int k = 0; k < 3; ++k)
            if (grid.anchors[face[k]].triangle < 0)
                grid.anchors[face[k]] = {face[k], i, double(k == 1), double(k == 2)};
    }

    Midpoints known;
    known.reserve(coarse.edges.size());
    for (int32_t i = 0; i < faces; ++i)
        grid.splits[i].edgeMidpoints = splitFace(grid, coefficientSum, known, coarse.triangles[i].v, i);
    known.clear();
    known.reserve(coarse.edges.size() * Children);
    for (int32_t i = 0; i < faces; ++i) {
        auto& split = grid.splits[i];
        for (int32_t j = 0; j < Children; ++j) {
            const auto child = childFace(coarse.triangles[i].v, split.edgeMidpoints, j);
            split.childMidpoints[j] = splitFace(grid, coefficientSum, known, child, i);
        }
    }
}

void buildGeometry(SphereDetailGrid& grid) {
    const size_t vertices = grid.centre.size();
    constexpr double areaFactor = geometry::PlanetRadius * geometry::PlanetRadius / 3.0;
    grid.area.resize(vertices);
    grid.neighbors.assign(vertices, {-1, -1, -1, -1, -1, -1});
    grid.inverseDistance.resize(vertices);
    std::vector<uint8_t> degree(vertices);
    for (int32_t i = 0; i < int32_t(grid.splits.size()) * Descendants; ++i) {
        const auto face = sphereDetailFaceAt(grid, i);
        const double area = areaFactor * geometry::sphericalExcess(grid.centre[face[0]], grid.centre[face[1]], grid.centre[face[2]]);
        // A consistently oriented closed mesh visits each directed edge once.
        for (int j = 0; j < 3; ++j) {
            const int32_t v = face[j];
            assert(degree[v] < grid.neighbors[v].size());
            grid.neighbors[v][degree[v]++] = face[(j + 1) % 3];
            grid.area[v] += area;
        }
    }
    for (int32_t i = 0; i < int32_t(vertices); ++i) {
        for (uint8_t k = 0; k < degree[i]; ++k) {
            const int32_t j = grid.neighbors[i][k];
            if (j <= i) continue;
            const float inverse = float(1.0 / geometry::distanceBetween(grid.centre[i], grid.centre[j]));
            const auto& other = grid.neighbors[j];
            const auto slot = std::find(other.begin(), other.end(), i);
            assert(slot != other.end());
            grid.inverseDistance[i][k] = grid.inverseDistance[j][slot - other.begin()] = inverse;
        }
    }
    grid.meanSpacing = geometry::PlanetRadius * std::sqrt(4.0 * std::numbers::pi / double(vertices));
}

void groupOwners(SphereDetailGrid& grid) {
    grid.ownerOffsets.resize(size_t(grid.coarse->cells) + 1);
    for (const auto& anchor : grid.anchors) ++grid.ownerOffsets[anchor.owner + 1];
    std::partial_sum(grid.ownerOffsets.begin(), grid.ownerOffsets.end(), grid.ownerOffsets.begin());
    auto cursor = grid.ownerOffsets;
    grid.ownedVertices.resize(grid.anchors.size());
    grid.runoffAreaScale.resize(grid.coarse->cells);
    for (int32_t i = 0; i < int32_t(grid.anchors.size()); ++i) {
        const int32_t owner = grid.anchors[i].owner;
        grid.ownedVertices[cursor[owner]++] = i;
        grid.runoffAreaScale[owner] += grid.area[i];
    }
    for (int32_t i = 0; i < grid.coarse->cells; ++i)
        grid.runoffAreaScale[i] = grid.coarse->area[i] / grid.runoffAreaScale[i];
}

int32_t containingChild(const Weights& weights) {
    for (int32_t i = 0; i < 3; ++i)
        if (weights[i] >= weights[(i + 1) % 3] + weights[(i + 2) % 3]) return i;
    return 3;
}

Weights childWeights(const SphereDetailGrid& grid, const Vertices& midpoints, int32_t child, const Weights& weights) {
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

std::shared_ptr<const SphereDetailGrid> makeSphereDetailGrid(std::shared_ptr<const IcoGrid> coarse) {
    auto grid = std::make_shared<SphereDetailGrid>();
    grid->coarse = std::move(coarse);
    double minimumDot = 1.0;
    for (const auto& edge : grid->coarse->edges)
        minimumDot = std::min(minimumDot, dot(grid->coarse->centre[edge.left], grid->coarse->centre[edge.right]));
    // For a normalized convex combination of coarse vertices the norm
    // of the unnormalized point is at least sqrt(minimumDot).
    grid->layerGuard = std::sqrt(minimumDot) * (1.0 - 1.0e-6);
    buildSplits(*grid);
    buildGeometry(*grid);
    groupOwners(*grid);
    return grid;
}

TriangleSample sphereDetailAnchorAt(const SphereDetailGrid& grid, int32_t vertex) {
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

std::array<int32_t, 3> sphereDetailFaceAt(const SphereDetailGrid& grid, int32_t face) {
    const int32_t root = face / Descendants, first = (face / Children) % Children, second = face % Children;
    const auto& split = grid.splits[root];
    const auto parent = childFace(grid.coarse->triangles[root].v, split.edgeMidpoints, first);
    return childFace(parent, split.childMidpoints[first], second);
}

TriangleSample locateSphereDetailTriangle(const SphereDetailGrid& grid, const TriangleSample& coarseSample,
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

    // In homogeneous barycentrics a corner child contains weights whose
    // corner exceeds the other two together. Chord-length factors convert
    // the midpoint basis before repeating the test in the next child.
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

int32_t locateSphereDetailVertex(const SphereDetailGrid& grid, geometry::Vec3 direction, int32_t hint) {
    if (hint < 0 || hint >= int32_t(grid.centre.size())) hint = locateCell(*grid.coarse, direction);
    return nearestVertex(grid.centre, grid.neighbors, normalized(direction), hint);
}

} // namespace derivean::sim
