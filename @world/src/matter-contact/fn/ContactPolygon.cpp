#include "matter-contact/fn/ContactPolygon.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "matter-contact/fn/RoundFaceRoot.hpp"
#include <cstddef>
#include <utility>

namespace derivean::world {
FacePosition exactFacePosition(Vector3Double position) {
    return {rationalCoordinate(position.coordinateX), rationalCoordinate(position.coordinateY),
            rationalCoordinate(position.coordinateZ)};
}

Vector3Double roundFacePosition(const FacePosition& position) {
    return {roundRationalToBinary64(position[0]), roundRationalToBinary64(position[1]),
            roundRationalToBinary64(position[2])};
}

FacePosition faceDifference(const FacePosition& first, const FacePosition& second) {
    return {first[0] - second[0], first[1] - second[1], first[2] - second[2]};
}

FacePosition faceCrossProduct(const FacePosition& first, const FacePosition& second) {
    return {first[1] * second[2] - first[2] * second[1], first[2] * second[0] - first[0] * second[2],
            first[0] * second[1] - first[1] * second[0]};
}

FaceRational faceDotProduct(const FacePosition& first, const FacePosition& second) {
    return first[0] * second[0] + first[1] * second[1] + first[2] * second[2];
}

ContactPolygon cropContactPolygon(const ContactTriangle& triangle, SpaceBox box) {
    ContactPolygon polygon(triangle.begin(), triangle.end());
    for (std::size_t axis = 0; axis < coordinateAxes.size(); ++axis) {
        const auto coordinate = coordinateAxes[axis];
        const auto lower = rationalCoordinate(box.lowerMeters.*coordinate);
        const auto upper = rationalCoordinate(box.upperMeters.*coordinate);
        polygon = clipExactPolygon(polygon, [&](const FacePosition& vertex) {
            return vertex[axis] - lower;
        });
        polygon = clipExactPolygon(polygon, [&](const FacePosition& vertex) {
            return upper - vertex[axis];
        });
    }
    return polygon;
}

namespace {
FacePosition twiceTriangleArea(const FacePosition& anchor, const FacePosition& second, const FacePosition& third) {
    return faceCrossProduct(faceDifference(second, anchor), faceDifference(third, anchor));
}
} // namespace

FacePosition twiceContactAreaVector(const ContactPolygon& polygon) {
    FacePosition area{};
    for (std::size_t index = 2; index < polygon.size(); ++index) {
        const auto triangleArea = twiceTriangleArea(polygon.front(), polygon[index - 1], polygon[index]);
        for (std::size_t axis = 0; axis < area.size(); ++axis) {
            area[axis] += triangleArea[axis];
        }
    }
    return area;
}

FacePosition contactCentroid(const ContactPolygon& polygon, const FacePosition& twiceAreaVector) {
    std::size_t projection = 0;
    while (twiceAreaVector[projection] == 0) {
        ++projection;
    }
    FacePosition centroid{};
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

Vector3Double unitFaceNormal(const FacePosition& normal) {
    const FaceRational squaredLength = faceDotProduct(normal, normal);
    const auto component = [&](const FaceRational& value) {
        return value.sign() * roundFaceRoot(value * value / squaredLength);
    };
    return {component(normal[0]), component(normal[1]), component(normal[2])};
}

namespace {
std::array<FacePosition, 3> inwardContactEdges(const ContactTriangle& triangle) {
    const auto normal = twiceTriangleArea(triangle[0], triangle[1], triangle[2]);
    std::array<FacePosition, 3> inward;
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
        overlap = clipExactPolygon(overlap, [&](const FacePosition& vertex) {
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
        const auto evaluate = [&](const FacePosition& vertex) {
            return faceDotProduct(inward[edge], faceDifference(vertex, cover[edge]));
        };
        auto exterior = clipExactPolygon(remainder, evaluate, false);
        if (twiceContactAreaVector(exterior) != FacePosition{}) {
            outside.push_back(std::move(exterior));
        }
        remainder = clipExactPolygon(remainder, evaluate);
        if (twiceContactAreaVector(remainder) == FacePosition{}) {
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
