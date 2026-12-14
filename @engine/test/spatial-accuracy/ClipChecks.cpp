// This 266-line file keeps the focused clipping controls together in their one engine suite entry.
#include "ClipChecks.hpp"
#include "material-geometry/fn/IntersectVolumeMoments.hpp"
#include "material-geometry/fn/IntersectVolumeMomentsExact.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "material-geometry/schema/VolumeIntersection.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <boost/multiprecision/cpp_int.hpp>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <format>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace derivean::engine::test::spatialAccuracy {
namespace {
using world::MaterialVolume;
using world::SpaceBox;
using world::Vector3Double;
using world::VolumeIntersection;

constexpr std::array coordinates{&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ};
constexpr MaterialVolume unitTetrahedron{{Vector3Double{}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
constexpr SpaceBox unitBox{{}, {1, 1, 1}};
// For a metre-scale fixture, each contribution is rounded once; allow roughly
// 32 binary64 epsilons for summing the up to 100 independently rounded pieces.
constexpr double partitionTolerance = 32 * std::numeric_limits<double>::epsilon();

void require(bool condition, std::string_view message) {
    if (!condition) {
        throw std::runtime_error(std::string(message));
    }
}

VolumeIntersection read(MaterialVolume volume, SpaceBox box, Vector3Double origin = {}) {
    auto result = world::intersectVolumeMoments(volume, box, origin);
    require(result.has_value(), "valid clipping inputs returned unavailable");
    return std::move(result.value());
}

void compare(double actual, double expected, double tolerance, std::string_view label, std::string_view units) {
    if (!(std::abs(actual - expected) <= tolerance)) {
        throw std::runtime_error(std::format("{} returned {:.17g} {}, expected {:.17g} {} within {:.17g} {}", label,
                                             actual, units, expected, units, tolerance, units));
    }
}

void compareVector(Vector3Double actual, Vector3Double expected, double tolerance, std::string_view label,
                   std::string_view units) {
    for (std::size_t axis = 0; axis < coordinates.size(); ++axis) {
        const auto coordinate = coordinates[axis];
        compare(actual.*coordinate, expected.*coordinate, tolerance, std::format("{} axis {}", label, axis), units);
    }
}

void compareMoments(const VolumeIntersection& actual, const VolumeIntersection& expected, std::string_view label,
                    double tolerance = 0.0) {
    compare(actual.volumeCubicMeters, expected.volumeCubicMeters, tolerance, std::format("{} volume", label), "m^3");
    compareVector(actual.firstMomentMetersToFourth, expected.firstMomentMetersToFourth, tolerance,
                  std::format("{} first moment", label), "m^4");
    for (std::size_t row = 0; row < coordinates.size(); ++row) {
        compareVector(actual.secondMomentMetersToFifth[row], expected.secondMomentMetersToFifth[row], tolerance,
                      std::format("{} second moment row {}", label, row), "m^5");
    }
}

void checkAnalyticMoments() {
    // Independent iterated Cartesian integrals over 0 <= x <= 1, 0 <= y <= 1-x, 0 <= z <= 1-x-y.
    constexpr double first = 1.0 / 24;
    constexpr double diagonal = 1.0 / 60;
    constexpr double offDiagonal = 1.0 / 120;
    const VolumeIntersection unit{1.0 / 6,
                                  {first, first, first},
                                  {Vector3Double{diagonal, offDiagonal, offDiagonal},
                                   {offDiagonal, diagonal, offDiagonal},
                                   {offDiagonal, offDiagonal, diagonal}},
                                  {}};
    const auto full = read(unitTetrahedron, unitBox);
    require(full.vertices.size() == 4, "unit tetrahedron must keep its four corners");
    compareMoments(full, unit, "unit tetrahedron");

    // Unit cube with the upper corner tetrahedron removed. Reflect each coordinate
    // of the removed unit tetrahedron through 1/2 and subtract its integrals.
    constexpr MaterialVolume larger{{Vector3Double{}, {2, 0, 0}, {0, 2, 0}, {0, 0, 2}}};
    constexpr double cornerDiagonal = 7.0 / 30;
    constexpr double cornerOffDiagonal = 19.0 / 120;
    const VolumeIntersection reference{5.0 / 6,
                                       {3.0 / 8, 3.0 / 8, 3.0 / 8},
                                       {Vector3Double{cornerDiagonal, cornerOffDiagonal, cornerOffDiagonal},
                                        {cornerOffDiagonal, cornerDiagonal, cornerOffDiagonal},
                                        {cornerOffDiagonal, cornerOffDiagonal, cornerDiagonal}},
                                       {}};
    const auto clipped = read(larger, unitBox);
    require(clipped.vertices.size() == 7, "the cube cut by x+y+z<=2 must have seven vertices");
    compareMoments(clipped, reference, "cube minus corner tetrahedron");
    compare(world::intersectVolume(larger, unitBox), reference.volumeCubicMeters, 2e-16, "S01 scalar cube cut", "m^3");

    constexpr Vector3Double translation{6371000, -4189200, 2393100};
    MaterialVolume translated = larger;
    for (auto& corner : translated.cornersMeters) {
        corner = world::addVectors(corner, translation);
    }
    const SpaceBox translatedBox{translation, world::addVectors(translation, unitBox.upperMeters)};
    const auto moved = read(translated, translatedBox, translation);
    compareMoments(moved, reference, "translated cube minus corner tetrahedron");
    require(moved.vertices.size() == clipped.vertices.size(), "planetary translation changed the vertex count");
    for (std::size_t vertex = 0; vertex < moved.vertices.size(); ++vertex) {
        require(moved.vertices[vertex].positionMeters == clipped.vertices[vertex].positionMeters,
                "planetary translation changed a local vertex");
    }
    std::swap(translated.cornersMeters[0], translated.cornersMeters[1]);
    compareMoments(read(translated, translatedBox, translation), reference, "reordered planetary tetrahedron");

    // Move the origin from (0,0,0) to (1,0,0) without moving the unit tetrahedron.
    auto shiftedReference = unit;
    shiftedReference.firstMomentMetersToFourth.coordinateX = -1.0 / 8;
    shiftedReference.secondMomentMetersToFifth[0] = {1.0 / 10, -1.0 / 30, -1.0 / 30};
    shiftedReference.secondMomentMetersToFifth[1].coordinateX = -1.0 / 30;
    shiftedReference.secondMomentMetersToFifth[2].coordinateX = -1.0 / 30;
    compareMoments(read(unitTetrahedron, unitBox, {1, 0, 0}), shiftedReference, "offset moment origin");
}

void checkPartitions() {
    const auto full = read(unitTetrahedron, unitBox);
    VolumeIntersection total;
    constexpr std::size_t partitions = 100;
    for (std::size_t index = 0; index < partitions; ++index) {
        const double lower = static_cast<double>(index) / partitions;
        const double upper = static_cast<double>(index + 1) / partitions;
        const auto piece = read(unitTetrahedron, {{lower, 0, 0}, {upper, 1, 1}});
        total.volumeCubicMeters += piece.volumeCubicMeters;
        total.firstMomentMetersToFourth =
            world::addVectors(total.firstMomentMetersToFourth, piece.firstMomentMetersToFourth);
        for (std::size_t row = 0; row < total.secondMomentMetersToFifth.size(); ++row) {
            total.secondMomentMetersToFifth[row] =
                world::addVectors(total.secondMomentMetersToFifth[row], piece.secondMomentMetersToFifth[row]);
        }
    }
    compareMoments(total, full, "unit tetrahedron, 100 consecutive box slices", partitionTolerance);
}

void checkClosedSupport() {
    constexpr std::array boxes{SpaceBox{{-1, 0, 0}, {0, 1, 1}}, SpaceBox{{-1, -1, 0}, {0, 0, 1}},
                               SpaceBox{{0.25, 0.25, 0.5}, {1, 1, 1}}, SpaceBox{{0.25, 0, 0}, {0.25, 1, 1}}};
    constexpr std::array<std::size_t, boxes.size()> vertexCounts{3, 2, 1, 3};
    for (std::size_t index = 0; index < boxes.size(); ++index) {
        const auto touch = read(unitTetrahedron, boxes[index]);
        if (touch.vertices.size() != vertexCounts[index]) {
            throw std::runtime_error(std::format("closed control {} returned {} vertices, expected {}", index,
                                                 touch.vertices.size(), vertexCounts[index]));
        }
        compareMoments(touch, {}, std::format("closed control {}", index));
    }
    constexpr SpaceBox interiorPoint{{0.25, 0.25, 0.25}, {0.25, 0.25, 0.25}};
    const auto point = read(unitTetrahedron, interiorPoint);
    require(point.vertices.size() == 1 && point.vertices.front().positionMeters == interiorPoint.lowerMeters,
            "an interior point box must retain that point once");
    compareMoments(point, {}, "interior point box");
    SpaceBox nearMiss = boxes[2];
    nearMiss.lowerMeters.coordinateZ = std::nextafter(0.5, 1.0);
    const auto empty = read(unitTetrahedron, nearMiss);
    require(empty.vertices.empty(), "one binary64 step beyond oblique point contact must be empty");
    compareMoments(empty, {}, "just beyond oblique contact");

    constexpr double worldEdge = 0x1p23;
    constexpr double thickness = 0x1p-32;
    constexpr MaterialVolume distant{{Vector3Double{-worldEdge, 0, 0}, {0, 0, 0}, {0, 4, 0}, {0, 0, 4}}};
    constexpr SpaceBox sliver{{-thickness, 0, 0}, {0, 1, 1}};
    const auto narrow = read(distant, sliver);
    require(narrow.vertices.size() == 8, "thin box inside a planetary tetrahedron must retain all eight corners");
    compare(narrow.volumeCubicMeters, thickness, 0, "thin box volume", "m^3");
    compare(narrow.firstMomentMetersToFourth.coordinateX, -thickness * thickness / 2, 0, "thin box X first moment",
            "m^4");
    compare(narrow.secondMomentMetersToFifth[0].coordinateX, thickness * thickness * thickness / 3, 0,
            "thin box XX second moment", "m^5");
}

void checkInvalidInput() {
    // All four corners lie in z=x+y. The edges are large enough for a
    // binary64 determinant to encounter overflowing intermediate products.
    constexpr double edge = 0x1p342;
    constexpr MaterialVolume coplanar{{Vector3Double{}, {edge, 0, edge}, {0, edge, edge}, {edge, edge, 2 * edge}}};
    require(!world::intersectVolumeMomentsExact(coplanar, unitBox, {}).has_value(),
            "a coplanar tetrahedron must be rejected even when determinant products overflow binary64");
    require(!world::intersectVolumeMomentsExact(MaterialVolume{}, unitBox, {}).has_value(),
            "four coincident zero corners must be rejected");
    constexpr SpaceBox inverted{{1, 0, 0}, {0, 1, 1}};
    require(!world::intersectVolumeMomentsExact(unitTetrahedron, inverted, {}).has_value(),
            "a box with an inverted axis must be rejected");
}

void checkUnderflow() {
    // Each axis is finite and nonzero. Their product underflows in binary64.
    constexpr double width = 0x1p-400;
    constexpr SpaceBox tiny{{}, {width, width, width}};
    const auto exact = world::intersectVolumeMomentsExact(unitTetrahedron, tiny, {});
    require(exact.has_value() && exact->vertices.size() == 8 && exact->moments.volumeCubicMeters > 0,
            "positive 2^-1200 m^3 support must survive the exact path");
    require(!world::intersectVolumeMoments(unitTetrahedron, tiny, {}).has_value(),
            "a positive volume that rounds to zero must be unavailable in the rounded result");

    // V = 2^-364 m^3 is representable, but Qxx = 2^-1084/3 m^5 rounds to zero.
    constexpr SpaceBox thin{{}, {0x1p-360, 0.25, 0.25}};
    const auto thinExact = world::intersectVolumeMomentsExact(unitTetrahedron, thin, {});
    const auto expectedThinVolume = world::rationalCoordinate(0x1p-364);
    require(thinExact.has_value() && thinExact->moments.volumeCubicMeters == expectedThinVolume &&
                thinExact->moments.secondMomentMetersToFifth[0][0] > 0,
            "a thin box with representable volume must retain a positive exact XX moment");
    if (const auto rounded = world::intersectVolumeMoments(unitTetrahedron, thin, {})) {
        throw std::runtime_error(std::format("thin box returned volume {:.17g} m^3 and XX moment {:.17g} m^5, "
                                             "expected unavailable for Qxx = 2^-1084/3 m^5",
                                             rounded->volumeCubicMeters,
                                             rounded->secondMomentMetersToFifth[0].coordinateX));
    }
}

void checkRationalVertices() {
    constexpr MaterialVolume volume{{Vector3Double{}, {3, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    constexpr SpaceBox box{{1, 0, 0}, {3, 1, 1}};
    using Rational = boost::multiprecision::cpp_rational;
    const auto exact = world::intersectVolumeMomentsExact(volume, box, {});
    require(exact.has_value(), "valid rational cut returned unavailable");
    require(exact->moments.volumeCubicMeters == Rational(4, 27), "rational cut volume must equal 4/27 m^3");
    require(std::ranges::any_of(exact->vertices,
                                [](const auto& vertex) {
                                    return vertex[0] == 1 && vertex[1] == Rational(2, 3);
                                }),
            "rational lower X face must include (1, 2/3, 0) m");
    constexpr double closest = 2.0 / 3;
    const auto rounded = read(volume, box);
    require(std::ranges::any_of(rounded.vertices,
                                [](const auto& vertex) {
                                    return vertex.positionMeters == Vector3Double{1, closest, 0} &&
                                           vertex.lowerMeters == vertex.positionMeters &&
                                           vertex.upperMeters == Vector3Double{1, std::nextafter(closest, 1.0), 0};
                                }),
            "vertex (1, 2/3, 0) m must have a tight outward binary64 enclosure");
}
} // namespace

bool checkSpatialClipping() try {
    checkAnalyticMoments();
    checkPartitions();
    checkClosedSupport();
    checkRationalVertices();
    checkUnderflow();
    checkInvalidInput();
    std::puts("clipping: analytic moments, 100 slices, planetary frame, closed support, rational bounds and underflow "
              "passed");
    return true;
} catch (const std::exception& error) {
    std::fprintf(stderr, "clipping control: %s\n", error.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
