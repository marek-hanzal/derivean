#include "matter-contact/fn/ContactPolygon.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "matter-section/fn/ClipExactPolygon.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include <cstddef>
#include <utility>

namespace derivean::world {
ContactPolygon cropContactPolygon(const ContactTriangle& triangle, SpaceBox box) {
    ContactPolygon polygon(triangle.begin(), triangle.end());
    for (std::size_t axis = 0; axis < coordinateAxes.size(); ++axis) {
        const auto coordinate = coordinateAxes[axis];
        const auto lower = rationalCoordinate(box.lowerMeters.*coordinate);
        const auto upper = rationalCoordinate(box.upperMeters.*coordinate);
        polygon = clipExactPolygon(polygon, [&](const ExactPosition& vertex) {
            return vertex[axis] - lower;
        });
        polygon = clipExactPolygon(polygon, [&](const ExactPosition& vertex) {
            return upper - vertex[axis];
        });
    }
    return polygon;
}

namespace {
ExactPosition twiceTriangleArea(const ExactPosition& anchor, const ExactPosition& second, const ExactPosition& third) {
    return faceCrossProduct(faceDifference(second, anchor), faceDifference(third, anchor));
}
} // namespace

ExactPosition twiceContactAreaVector(const ContactPolygon& polygon) {
    ExactPosition area{};
    for (std::size_t index = 2; index < polygon.size(); ++index) {
        const auto triangleArea = twiceTriangleArea(polygon.front(), polygon[index - 1], polygon[index]);
        for (std::size_t axis = 0; axis < area.size(); ++axis) {
            area[axis] += triangleArea[axis];
        }
    }
    return area;
}

ExactPosition contactCentroid(const ContactPolygon& polygon, const ExactPosition& twiceAreaVector) {
    std::size_t projection = 0;
    while (twiceAreaVector[projection] == 0) {
        ++projection;
    }
    ExactPosition centroid{};
    const auto& anchor = polygon.front();
    for (std::size_t index = 2; index < polygon.size(); ++index) {
        const auto& second = polygon[index - 1];
        const auto& third = polygon[index];
        const FaceRational weight = twiceTriangleArea(anchor, second, third)[projection];
        for (std::size_t axis = 0; axis < centroid.size(); ++axis) {
            centroid[axis] += weight * (anchor[axis] + second[axis] + third[axis]);
        }
    }
    for (auto& coordinate : centroid) {
        coordinate /= 3 * twiceAreaVector[projection];
    }
    return centroid;
}

namespace {
std::array<ExactPosition, 3> inwardContactEdges(const ContactTriangle& triangle) {
    const auto normal = twiceTriangleArea(triangle[0], triangle[1], triangle[2]);
    std::array<ExactPosition, 3> inward;
    for (std::size_t edge = 0; edge < inward.size(); ++edge) {
        inward[edge] = faceCrossProduct(normal, faceDifference(triangle[(edge + 1) % triangle.size()], triangle[edge]));
    }
    return inward;
}
} // namespace

ContactPolygon intersectContactPolygon(const ContactPolygon& source, const ContactTriangle& cover) {
    const auto inward = inwardContactEdges(cover);
    auto overlap = source;
    for (std::size_t edge = 0; edge < inward.size(); ++edge) {
        overlap = clipExactPolygon(overlap, [&](const ExactPosition& vertex) {
            return faceDotProduct(inward[edge], faceDifference(vertex, cover[edge]));
        });
    }
    return overlap;
}

void subtractContactPolygon(const ContactPolygon& source, const ContactTriangle& cover,
                            std::vector<ContactPolygon>& exposed) {
    const auto inward = inwardContactEdges(cover);
    auto remainder = source;
    std::vector<ContactPolygon> outside;
    for (std::size_t edge = 0; edge < inward.size(); ++edge) {
        const auto evaluate = [&](const ExactPosition& vertex) {
            return faceDotProduct(inward[edge], faceDifference(vertex, cover[edge]));
        };
        auto exterior = clipExactPolygon(remainder, evaluate, false);
        if (twiceContactAreaVector(exterior) != ExactPosition{}) {
            outside.push_back(std::move(exterior));
        }
        remainder = clipExactPolygon(remainder, evaluate);
        if (twiceContactAreaVector(remainder) == ExactPosition{}) {
            // A mere edge or point touch must not fragment the exposed patch.
            exposed.push_back(source);
            return;
        }
    }
    for (auto& piece : outside) {
        exposed.push_back(std::move(piece));
    }
}
} // namespace derivean::world
