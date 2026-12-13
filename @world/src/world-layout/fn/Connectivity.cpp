#include "world-layout/fn/Connectivity.hpp"
#include "world-contact/fn/SurfaceIntegral.hpp"
#include "world-layout/fn/MaterialWindow.hpp"

namespace derivean::world {
namespace {
using namespace intersection;

// An exterior point of a ball can reach an exterior vertex of its convex
// clipping window by ascending along its radius, then along a face and edge.
// Two corners can meet along a chord only if the whole open chord clears the cut.
std::optional<Vector3Double> obstruction(const RadialCut& cut, Vector3Double first, Vector3Double last) {
    const auto delta = subtractVectors(last, first);
    if (cut.planeMeters == 0.) {
        const double closest = -(computeDotProduct(cut.center, delta) + computeDotProduct(first, delta)) /
                               computeVectorLengthSquared(delta);
        if (closest > 0. && closest < 1.) {
            const auto point = along(first, last, closest);
            if (sphereResidual(cut, point) <= 0.) {
                return point;
            }
        }
        return {};
    }
    std::vector<double> breaks;
    edgeBreaks(breaks, cut, first, last, 0., 1.);
    if (breaks.size() >= 2) {
        return along(first, last, std::midpoint(breaks.front(), breaks.back()));
    }
    return {};
}

std::optional<CutPlane> separator(const ContactWindow& window, const MetricCube& cube) {
    const auto& cut = *window.lower;
    const double squaredEdge = cube.edgeMeters * cube.edgeMeters;
    const double tolerance = projectionRoundoff * projectionRoundoff * squaredEdge;
    std::vector<Vector3Double> vertices;
    for (const auto& plane : window.planes) {
        const auto polygon = section(window, cube, plane);
        for (std::size_t index = 0; index < polygon.count; ++index) {
            const auto point = vertexAt(polygon, index);
            const double level = levelValue(cut, point);
            // The secant error is bounded by H/2 * length² * t * (1-t).
            // A vertex this far out has a clear chord to every exterior vertex.
            if (level > 3. * squaredEdge * cut.halfCurvatureBound) {
                return {};
            }
            if (level > 0. && std::ranges::none_of(vertices, [&](auto other) {
                    return computeVectorLengthSquared(subtractVectors(other, point)) <= tolerance;
                })) {
                vertices.push_back(point);
            }
        }
    }
    if (vertices.size() < 2) {
        return {};
    }
    // Flood visible vertices. If disconnected, split along the shortest blocked
    // chord across the two sets. Recheck both children, including new vertices.
    std::size_t reached = 1;
    for (std::size_t index = 0; index < reached; ++index) {
        for (std::size_t other = reached; other < vertices.size(); ++other) {
            if (!obstruction(cut, vertices[index], vertices[other])) {
                std::swap(vertices[reached++], vertices[other]);
            }
        }
    }
    std::optional<CutPlane> result;
    double shortest = std::numeric_limits<double>::infinity();
    for (std::size_t first = 0; first < reached; ++first) {
        for (std::size_t last = reached; last < vertices.size(); ++last) {
            const auto delta = subtractVectors(vertices[last], vertices[first]);
            const double length = computeVectorLengthSquared(delta);
            if (length < shortest) {
                const auto point = obstruction(cut, vertices[first], vertices[last]);
                if (point) {
                    shortest = length;
                    const auto normal = normalizeVector(delta);
                    result = {normal, computeDotProduct(normal, *point)};
                }
            }
        }
    }
    return result;
}
} // namespace

bool appendConnected(std::vector<SpatialPiece>& output, const MaterialInventory& inventory, const MetricCube& cube,
                     const SpatialPiece& piece) {
    if (piece.root.block != centerBlock) {
        auto window = materialWindow(inventory, cube, piece.root);
        if (window.lower && window.lower->sphereMeters > 0.) {
            clipPiece(window, inventory, cube, piece);
            if (const auto plane = separator(window, cube)) {
                if (piece.separators.size() == 8) {
                    return false;
                }
                for (double sign : {-1., 1.}) {
                    auto child = piece;
                    child.separators.push_back({scaleVector(plane->normal, sign), plane->distanceMeters * sign});
                    if (!appendConnected(output, inventory, cube, child)) {
                        return false;
                    }
                }
                return true;
            }
        }
    }
    output.push_back(piece);
    return true;
}
} // namespace derivean::world
