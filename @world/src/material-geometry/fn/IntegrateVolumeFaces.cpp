#include "material-geometry/fn/IntegrateVolumeFaces.hpp"
#include "material-geometry/schema/ExactIntersectionVertex.hpp"
#include "material-geometry/schema/ExactPosition.hpp"
#include "material-geometry/schema/ExactVolumeMoments.hpp"
#include <algorithm>
#include <array>
#include <boost/multiprecision/cpp_int.hpp>
#include <cstddef>
#include <span>
#include <tuple>
#include <vector>

namespace derivean::world {
namespace {
using Rational = boost::multiprecision::cpp_rational;

ExactPosition offsetFrom(const ExactPosition& point, const ExactPosition& origin) {
    return {point[0] - origin[0], point[1] - origin[1], point[2] - origin[2]};
}

// Powell and Abel, equations 3.2 and 3.3 (credits.md). Barycentric first moments
// are V/4; second moments are V/10 on the diagonal and V/20 off it.
void accumulateTetrahedron(ExactVolumeMoments& moments, const ExactPosition& origin, const ExactPosition& first,
                           const ExactPosition& second, const ExactPosition& third) {
    const auto firstEdge = offsetFrom(first, origin);
    const auto secondEdge = offsetFrom(second, origin);
    const auto thirdEdge = offsetFrom(third, origin);
    const Rational determinant = firstEdge[0] * (secondEdge[1] * thirdEdge[2] - secondEdge[2] * thirdEdge[1]) +
                                 firstEdge[1] * (secondEdge[2] * thirdEdge[0] - secondEdge[0] * thirdEdge[2]) +
                                 firstEdge[2] * (secondEdge[0] * thirdEdge[1] - secondEdge[1] * thirdEdge[0]);
    if (determinant == 0) {
        return;
    }
    const Rational volume = abs(determinant) / 6;
    moments.volumeCubicMeters += volume;
    ExactPosition sum;
    for (std::size_t axis = 0; axis < sum.size(); ++axis) {
        sum[axis] = origin[axis] + first[axis] + second[axis] + third[axis];
        moments.firstMomentMetersToFourth[axis] += volume * sum[axis] / 4;
    }
    const Rational secondWeight = volume / 20;
    for (std::size_t row = 0; row < sum.size(); ++row) {
        for (std::size_t column = row; column < sum.size(); ++column) {
            moments.secondMomentMetersToFifth[row][column] +=
                secondWeight * (sum[row] * sum[column] + origin[row] * origin[column] + first[row] * first[column] +
                                second[row] * second[column] + third[row] * third[column]);
        }
    }
}

void sortFace(std::span<const ExactPosition*> face, std::size_t droppedAxis) {
    const std::size_t horizontal = (droppedAxis + 1) % 3;
    const std::size_t vertical = (droppedAxis + 2) % 3;
    const auto coordinateOrder = [&](const ExactPosition* left, const ExactPosition* right) {
        return std::tie((*left)[horizontal], (*left)[vertical]) < std::tie((*right)[horizontal], (*right)[vertical]);
    };
    // From the lexicographic minimum, all rays lie within one half-turn. The
    // cross product orders the other extreme vertices around this pivot.
    const auto pivot = std::ranges::min_element(face, coordinateOrder);
    std::swap(face.front(), *pivot);
    const auto& origin = *face.front();
    std::ranges::sort(face.subspan(1), [&](const ExactPosition* left, const ExactPosition* right) {
        return ((*left)[horizontal] - origin[horizontal]) * ((*right)[vertical] - origin[vertical]) >
               ((*left)[vertical] - origin[vertical]) * ((*right)[horizontal] - origin[horizontal]);
    });
}
} // namespace

ExactVolumeMoments integrateVolumeFaces(std::span<const ExactIntersectionVertex> vertices,
                                        std::span<const std::size_t> droppedAxes) {
    ExactVolumeMoments moments{};
    if (vertices.size() < 4) {
        return moments;
    }
    const auto& apex = vertices.front();
    std::vector<const ExactPosition*> face;
    face.reserve(vertices.size());
    for (std::size_t plane = 0; plane < droppedAxes.size(); ++plane) {
        // Faces through the apex have zero volume. All other triangular fans
        // form a partition into tetrahedra with disjoint interiors.
        if (apex.planes[plane]) {
            continue;
        }
        face.clear();
        for (const auto& vertex : vertices) {
            if (vertex.planes[plane]) {
                face.push_back(&vertex.position);
            }
        }
        if (face.size() < 3) {
            continue;
        }
        if (face.size() > 3) {
            sortFace(face, droppedAxes[plane]);
        }
        for (std::size_t index = 2; index < face.size(); ++index) {
            accumulateTetrahedron(moments, apex.position, *face[0], *face[index - 1], *face[index]);
        }
    }
    for (std::size_t row = 1; row < moments.secondMomentMetersToFifth.size(); ++row) {
        for (std::size_t column = 0; column < row; ++column) {
            moments.secondMomentMetersToFifth[row][column] = moments.secondMomentMetersToFifth[column][row];
        }
    }
    return moments;
}
} // namespace derivean::world
