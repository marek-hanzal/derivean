#pragma once
#include "calculation-acceptance/Expect.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <boost/multiprecision/cpp_int.hpp>
#include <cmath>

namespace derivean::engine::test::interaction {
// Differentiate the cube volume cut off by a plane. The independent integral and roundoff budget
// are derived in docs/motion-view.md. No contact polygon, clipper or solver normal is reused.
inline double interfaceArea(const world::MaterialVolume& owner, const world::MaterialVolume& neighbor,
                            world::Vector3Double center, double halfWidthMeters) {
    using Number = boost::multiprecision::cpp_rational;
    const auto relative = [&](world::Vector3Double position) {
        return std::array<Number, 3>{Number{position.coordinateX} - center.coordinateX,
                                     Number{position.coordinateY} - center.coordinateY,
                                     Number{position.coordinateZ} - center.coordinateZ};
    };
    std::array<std::array<Number, 3>, 3> face{};
    std::size_t count = 0;
    for (const auto corner : owner.cornersMeters) {
        if (std::ranges::contains(neighbor.cornersMeters, corner)) {
            face.at(count++) = relative(corner);
        }
    }
    require(count == 3, "the interface must be a complete shared face");
    const Number edge = 2 * halfWidthMeters;
    Number offset = 0;
    Number squaredLength = 0;
    Number scale = edge * edge * edge;
    std::array<Number, 3> weights{};
    unsigned dimensions = 0;
    const auto& [first, second, third] = face;
    for (unsigned axis = 0; axis < 3; ++axis) {
        const auto next = (axis + 1) % 3;
        const auto last = (axis + 2) % 3;
        const Number normal = (second[next] - first[next]) * (third[last] - first[last]) -
                              (second[last] - first[last]) * (third[next] - first[next]);
        if (normal != 0) {
            squaredLength += normal * normal;
            const Number weight = edge * abs(normal);
            offset += normal * first[axis] + weight / 2;
            scale /= weight;
            weights[dimensions++] = weight;
        }
    }
    require(dimensions > 0, "the shared face has no area");
    Number derivative = 0;
    for (unsigned mask = 0; mask < (1u << dimensions); ++mask) {
        Number reach = offset;
        for (unsigned axis = 0; axis < dimensions; ++axis) {
            if (mask & (1u << axis)) {
                reach -= weights[axis];
            }
        }
        if (reach > 0) {
            Number term = std::popcount(mask) % 2 == 0 ? 1 : -1;
            for (unsigned order = 1; order < dimensions; ++order) {
                term *= reach / order;
            }
            derivative += term;
        }
    }
    require(derivative > 0, "plane misses the expected cross-section of the cube");
    const Number squaredArea = squaredLength * scale * scale * derivative * derivative;
    return std::sqrt(squaredArea.convert_to<double>());
}
} // namespace derivean::engine::test::interaction
