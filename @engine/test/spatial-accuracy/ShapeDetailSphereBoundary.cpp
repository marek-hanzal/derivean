#include "ShapeDetailSphereBoundary.hpp"
#include "ShapeDetailAssertions.hpp"

#include "material-geometry/fn/ExactVector.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <map>
#include <tuple>
#include <utility>

namespace derivean::engine::test::spatialAccuracy {
namespace {
using VertexKey = std::tuple<double, double, double>;
using EdgeKey = std::pair<VertexKey, VertexKey>;

struct EdgeIncidence {
    unsigned forward = 0;
    unsigned backward = 0;
};

VertexKey vertexKey(world::Vector3Double position) {
    return {position.coordinateX, position.coordinateY, position.coordinateZ};
}

void addEdge(std::map<EdgeKey, EdgeIncidence>& edges, VertexKey first, VertexKey second) {
    requireShapeCondition(first != second, "sphere exterior has a collapsed edge");
    if (first < second) {
        ++edges[{first, second}].forward;
    } else {
        ++edges[{second, first}].backward;
    }
}

bool certifyFaceRadii(const ShapeDetailTriangle& face) {
    // Use exact scaled integers (docs/credits.md, Boost.Multiprecision and IEEE 754). All positions use one
    // power-of-two scale. The squared plane distance is (normal · vertex)^2 / (normal · normal).
    // Every face point is at least that far from the origin. Convexity of the norm bounds the whole face
    // above by its largest vertex radius. Both tests compare squared quantities without rounding.
    constexpr world::Vector3Double inner{shapeDetailInnerRadiusMeters, 0, 0};
    constexpr world::Vector3Double outer{shapeDetailOuterRadiusMeters, 0, 0};
    const int exponent = world::commonExponent({face[0], face[1], face[2], inner, outer});
    const auto first = world::relativePosition(face[0], {}, exponent);
    const auto second = world::relativePosition(face[1], {}, exponent);
    const auto third = world::relativePosition(face[2], {}, exponent);
    const auto normal = world::exactNormal(world::relativePosition(face[1], face[0], exponent),
                                           world::relativePosition(face[2], face[0], exponent));
    const world::Integer planeOffset = world::projection(normal, first);
    const world::Integer innerRadius = world::relativePosition(inner, {}, exponent).front();
    const world::Integer outerRadius = world::relativePosition(outer, {}, exponent).front();
    const world::Integer outerSquared = outerRadius * outerRadius;
    return planeOffset > 0 &&
           planeOffset * planeOffset >= innerRadius * innerRadius * world::projection(normal, normal) &&
           world::projection(first, first) <= outerSquared && world::projection(second, second) <= outerSquared &&
           world::projection(third, third) <= outerSquared;
}
} // namespace

ShapeDetailSphereBoundary certifyShapeDetailSphere(const world::MatterView& view) {
    ShapeDetailSphereBoundary boundary{{}, std::numeric_limits<double>::infinity(), 0, {}};
    requireShapeCondition(!view->fields->extents.empty(), "sphere commit has no tetrahedra");
    boundary.faces.reserve(view->fields->extents.size());
    std::map<EdgeKey, EdgeIncidence> edges;
    for (const auto& extent : view->fields->extents) {
        const auto& corners = extent.cornersMeters;
        requireShapeCondition(vertexKey(corners.front()) == VertexKey{}, "sphere tetrahedron misses the common apex");
        ShapeDetailTriangle face{corners[1], corners[2], corners[3]};
        auto normal = world::computeCrossProduct(world::subtractVectors(face[1], face[0]),
                                                 world::subtractVectors(face[2], face[0]));
        double offset = world::computeDotProduct(normal, face[0]);
        if (offset < 0) {
            std::swap(face[1], face[2]);
            normal = world::scaleVector(normal, -1);
            offset = -offset;
        }
        const double normalLength = world::computeVectorLength(normal);
        const double planeMeters = offset / normalLength;
        requireShapeCondition(certifyFaceRadii(face),
                              std::format("sphere face {} plane distance {:.17g} m violates [{:.17g}, {:.17g}] m "
                                          "radial enclosure or exterior orientation",
                                          boundary.faces.size(), planeMeters, shapeDetailInnerRadiusMeters,
                                          shapeDetailOuterRadiusMeters));
        if (planeMeters < boundary.nearestPlaneMeters) {
            boundary.nearestPlaneMeters = planeMeters;
            boundary.nearestPlaneUnitNormal = world::scaleVector(normal, 1 / normalLength);
        }
        for (std::size_t corner = 0; corner < face.size(); ++corner) {
            boundary.farthestVertexMeters =
                std::max(boundary.farthestVertexMeters, world::computeVectorLength(face[corner]));
            addEdge(edges, vertexKey(face[corner]), vertexKey(face[(corner + 1) % face.size()]));
        }
        boundary.faces.push_back(face);
    }
    // Positive oriented faces project to spherical triangles. S01 rejects overlapping cone interiors.
    // Every open edge meets an oppositely oriented mate, so the union can have no boundary except possibly
    // at finitely many projected vertices. The sphere minus those vertices is connected, and the union is
    // closed, hence the radial triangles cover every direction. Coincident edges give the same radius.
    for (const auto& [edge, incidence] : edges) {
        requireShapeCondition(incidence.forward == 1 && incidence.backward == 1,
                              "sphere exterior edge lacks exactly two opposite incident faces");
    }
    return boundary;
}
} // namespace derivean::engine::test::spatialAccuracy
