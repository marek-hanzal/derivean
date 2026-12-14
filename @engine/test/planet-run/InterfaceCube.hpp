#pragma once
#include "calculation-acceptance/Expect.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <boost/multiprecision/cpp_int.hpp>
#include <cmath>

namespace derivean::engine::test::planetChecks {
struct InterfaceCube {
    double areaSquareMeters;
    double occupiedCubicMeters;
    world::Vector3Double centroidMeters;
};

// Integrate a cube cut by one plane. The independent integral and roundoff budget
// are derived in docs/motion-view.md. No contact polygon, clipper or solver normal is reused.
inline InterfaceCube interfaceCube(const world::MaterialVolume& owner, const world::MaterialVolume& neighbor,
                                   world::Vector3Double center, double halfWidthMeters) {
    using Number = boost::multiprecision::cpp_rational;
    using world::rationalCoordinate;
    const auto relative = [&](world::Vector3Double position) {
        return std::array<Number, 3>{rationalCoordinate(position.coordinateX) - rationalCoordinate(center.coordinateX),
                                     rationalCoordinate(position.coordinateY) - rationalCoordinate(center.coordinateY),
                                     rationalCoordinate(position.coordinateZ) - rationalCoordinate(center.coordinateZ)};
    };
    std::array<std::array<Number, 3>, 3> face{};
    std::array<Number, 3> opposite{};
    std::size_t count = 0;
    for (const auto corner : owner.cornersMeters) {
        if (std::ranges::contains(neighbor.cornersMeters, corner)) {
            face.at(count++) = relative(corner);
        } else {
            opposite = relative(corner);
        }
    }
    require(count == 3, "the interface must be a complete shared face");
    const Number edge = 2 * rationalCoordinate(halfWidthMeters);
    Number offset = 0;
    Number ownerSide = 0;
    Number squaredLength = 0;
    Number scale = edge * edge * edge;
    std::array<Number, 3> weights{};
    std::array<unsigned, 3> axes{};
    std::array<int, 3> direction{};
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
            ownerSide += normal * (opposite[axis] - first[axis]);
            direction[dimensions] = normal > 0 ? 1 : -1;
            axes[dimensions] = axis;
            weights[dimensions++] = weight;
        }
    }
    require(dimensions > 0 && ownerSide != 0, "the shared face or its owner is degenerate");
    Number volume = 0;
    std::array<Number, 3> moments{};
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
            const Number contribution = scale * term * reach / dimensions;
            volume += contribution;
            // Each translated simplex has its vertex mean at 1/(d+1) of each intercept.
            for (unsigned axis = 0; axis < dimensions; ++axis) {
                const Number shift = (mask & (1u << axis)) ? 1 : 0;
                const Number centroid = shift + reach / (weights[axis] * (dimensions + 1));
                moments[axes[axis]] += contribution * direction[axis] * edge * (centroid - Number{1} / 2);
            }
        }
    }
    require(derivative > 0, "plane misses the expected cross-section of the cube");
    const Number squaredArea = squaredLength * scale * scale * derivative * derivative;
    // The full cube has zero first moment about its center.
    if (ownerSide > 0) {
        volume = edge * edge * edge - volume;
        for (auto& moment : moments) {
            moment = -moment;
        }
    }
    require(volume > 0 && volume < edge * edge * edge, "the plane must separate two positive volumes");
    const auto coordinate = [&](double origin, unsigned axis) {
        const Number position = rationalCoordinate(origin) + moments[axis] / volume;
        return position.convert_to<double>();
    };
    return {std::sqrt(squaredArea.convert_to<double>()),
            volume.convert_to<double>(),
            {coordinate(center.coordinateX, 0), coordinate(center.coordinateY, 1), coordinate(center.coordinateZ, 2)}};
}
} // namespace derivean::engine::test::planetChecks
