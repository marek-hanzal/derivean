#include "SphereChecks.hpp"

#include "../spatial-accuracy/SpatialReadingFixtures.hpp"
#include "../spatial-accuracy/ThinContactChecks.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-section/fn/ReadExactSection.hpp"
#include "matter-sphere/fn/ReadMatterSphere.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <format>
#include <limits>
#include <optional>
#include <string_view>

namespace derivean::engine::test::interaction {
namespace {
using spatialAccuracy::fixtures::appendBox;
using spatialAccuracy::fixtures::checked;
using spatialAccuracy::fixtures::compare;
using spatialAccuracy::fixtures::require;
using world::Vector3Double;

world::MatterSphereReading readSphere(const world::MatterView& view, Vector3Double center, double radius,
                                      std::string_view description) {
    auto reading = checked(world::readMatterSphere(view, center, radius), description);
    require(std::ranges::is_sorted(reading.candidates) &&
                std::ranges::adjacent_find(reading.candidates) == reading.candidates.end(),
            std::format("{}: candidate indices are unordered or repeated", description));
    require(std::ranges::is_sorted(reading.hits, {}, &world::MatterSphereHit::point) &&
                std::ranges::adjacent_find(reading.hits, {}, &world::MatterSphereHit::point) == reading.hits.end(),
            std::format("{}: hit indices are unordered or repeated", description));
    for (const auto& hit : reading.hits) {
        require(std::ranges::binary_search(reading.candidates, hit.point),
                std::format("{}: hit {} lacked a candidate", description, hit.point));
    }
    return reading;
}

world::MaterialPointInput pointInput(const world::MaterialVolume& volume, std::uint32_t component = 1) {
    return {volume, {{component, world::materialVolumeCubicMeters(volume)}}, 0, {}};
}

world::MatterView makeSingleVolume(world::MaterialVolume tetrahedron, Vector3Double origin, double spacing) {
    for (auto& corner : tetrahedron.cornersMeters) {
        corner = world::addVectors(origin, corner);
    }
    const auto coverage = world::planetBox({{-6, -6, -6}, {36, 6, 6}}, origin);
    const auto inputs = std::array{pointInput(tetrahedron)};
    return checked(world::makeMatterView(inputs, 41, {coverage, spacing, 100000}), "build a tetrahedron");
}

void checkSingleHit(const world::MatterView& view, Vector3Double center, double radius, std::optional<bool> expected,
                    std::string_view feature) {
    const auto description = std::format("{} at ({:.17g}, {:.17g}, {:.17g}) m, radius {:.17g} m", feature,
                                         center.coordinateX, center.coordinateY, center.coordinateZ, radius);
    const auto reading = readSphere(view, center, radius, description);
    const auto classification = [](std::optional<bool> hit) {
        return !hit ? "separate" : *hit ? "positive volume" : "tangent";
    };
    const auto actual = reading.hits.empty() ? std::nullopt : std::optional{reading.hits.front().positiveVolume};
    require(actual == expected && (reading.hits.empty() || reading.hits.front().point == 0),
            std::format("{}: expected {}, observed {} with {} candidates", description, classification(expected),
                        classification(actual), reading.candidates.size()));
}

void checkTangent(const world::MatterView& view, Vector3Double center, double tangentRadius, std::string_view feature) {
    checkSingleHit(view, center, std::nextafter(tangentRadius, 0), std::nullopt, feature);
    checkSingleHit(view, center, tangentRadius, false, feature);
    checkSingleHit(view, center, std::nextafter(tangentRadius, std::numeric_limits<double>::infinity()), true, feature);
}

void checkFeatures() {
    constexpr world::MaterialVolume right{{Vector3Double{}, {4, 0, 0}, {0, 4, 0}, {0, 0, 4}}};
    constexpr world::MaterialVolume reflected{{Vector3Double{}, {0, 4, 0}, {4, 0, 0}, {0, 0, -4}}};
    constexpr world::MaterialVolume oblique{{Vector3Double{}, {4, -3, 0}, {0, 0, 4}, {-4, 0, 0}}};
    constexpr world::MaterialVolume thin{{Vector3Double{}, {32, 0, 0}, {0, 0.125, 0}, {0, 0, 0.03125}}};
    for (const auto origin : {Vector3Double{}, spatialAccuracy::thinContactOriginMeters}) {
        const auto place = [origin](Vector3Double local) {
            return world::addVectors(origin, local);
        };
        const auto matter = makeSingleVolume(right, origin, 1);
        // The distances are normal offsets to the face, or the 3-4-5 distance to the edge or vertex.
        checkTangent(matter, place({1, 1, -1}), 1, "lower face at an index seam");
        checkTangent(matter, place({2, -0.375, -0.5}), 0.625, "edge interior");
        checkTangent(matter, place({-0.375, -0.5, 0}), 0.625, "vertex");
        checkSingleHit(matter, place({1, 1, 1}), std::numeric_limits<double>::denorm_min(), true,
                       "inside with subnormal radius");
        checkSingleHit(matter, place({1, 1, 0}), std::numeric_limits<double>::denorm_min(), true,
                       "boundary center with subnormal radius");
        require(readSphere(matter, place({3, 3, 3}), 0.25, "box corner outside the tetrahedron").candidates.size() == 1,
                "the box corner missed its broad-phase candidate");
        checkSingleHit(matter, place({3, 3, 3}), 0.25, std::nullopt, "box corner outside the tetrahedron");
        require(readSphere(matter, place({40, 0, 0}), 1, "vacuum outside index coverage").candidates.empty(),
                "vacuum outside index coverage returned a candidate");
        const auto center = place({1, 1, 0});
        for (const auto side : {-1.0, 1.0}) {
            auto shifted = center;
            shifted.coordinateZ = std::nextafter(center.coordinateZ, center.coordinateZ + side);
            checkSingleHit(matter, shifted, std::numeric_limits<double>::denorm_min(),
                           side > 0                  ? std::optional{true}
                           : center.coordinateZ == 0 ? std::optional{false}
                                                     : std::nullopt,
                           "center one binary64 coordinate from the face");
        }

        checkTangent(makeSingleVolume(reflected, origin, 0.1), place({1, 1, 1}), 1,
                     "upper face at an index seam with inexact spacing");
        // Project backward along (3, 4, 0) to (2, -1.5, 1) on the face 3X + 4Y = 0.
        checkTangent(makeSingleVolume(oblique, origin, 1), place({2.375, -1, 1}), 0.625, "interior of an oblique face");
        const Vector3Double thinCenter = place({1, 0.03125, -0.015625});
        const auto thinMatter = makeSingleVolume(thin, origin, 1);
        require(world::volumeCentroid(thinMatter->fields->extents.front()).coordinateX - thinCenter.coordinateX == 7,
                "thin tetrahedron centroid should be seven metres away in X");
        checkTangent(thinMatter, thinCenter, 0.015625, "thin body with distant centroid");
    }
}

void checkThinBanks(double gapMeters) {
    using namespace spatialAccuracy;
    const auto lower = world::planetBox({{}, {0.125, 0.125, lowerThicknessMeters}}, thinContactOriginMeters);
    const double upperStart = lowerThicknessMeters + gapMeters;
    const auto upper = world::planetBox(
        {{0.015625, 0, upperStart}, {0.015625 + thinWidthMeters, 0.125, upperStart + thinThicknessMeters}},
        thinContactOriginMeters);
    std::vector<world::MaterialPointInput> volumes;
    appendBox(volumes, lower, [](const auto& volume) {
        return pointInput(volume, lowerLayerComponent);
    });
    appendBox(volumes, upper, [](const auto& volume) {
        return pointInput(volume, upperLayerComponent);
    });
    const auto coverage = world::planetBox({{-0.125, -0.125, -0.125}, {0.25, 0.25, 0.25}}, thinContactOriginMeters);
    const auto begin = std::chrono::steady_clock::now();
    const auto matter = checked(world::makeMatterView(volumes, 41, {coverage, 0.0625, 4096}), "index the thin banks");
    const auto buildMicroseconds = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - begin);
    const auto center =
        world::addVectors(thinContactOriginMeters, {0.0625, 0.037109375, lowerThicknessMeters + gapMeters / 2});
    const auto centerReading = checked(world::readPosition(matter, center), "read the center of the thin banks");
    require(centerReading.material.has_value() == (gapMeters == 0), "point disagrees with known thin-bank geometry");
    auto interface = lower;
    interface.lowerMeters.coordinateZ = lower.upperMeters.coordinateZ;
    double contactSquareMeters = 0;
    for (std::uint32_t point = 0; point < 6; ++point) {
        const auto contacts = checked(world::readMatterContacts(matter, point, interface), "read the thin-bank face");
        for (const auto& patch : contacts.patches) {
            if (patch.oppositePoint && *patch.oppositePoint >= 6) {
                contactSquareMeters += patch.areaSquareMeters;
            }
        }
    }
    const double expectedContact =
        gapMeters > 0 ? 0 : (upper.upperMeters.coordinateX - upper.lowerMeters.coordinateX) * 0.125;
    compare(contactSquareMeters, expectedContact, 1e-16, "thin-bank shared contact (m²)");
    const auto exactSection = checked(world::readExactSection(matter, {center, {0.0625, 0, 0}, {0, 0, 0.125}}),
                                      "cut the thin banks from the sphere center");
    double sectionSquareMeters = 0;
    for (const auto& patch : exactSection.patches) {
        require(patch.point >= 6, "exact section showed lower matter above the sphere center");
        sectionSquareMeters += patch.areaSquareMeters;
    }
    const double upperSectionSquareMeters = (upper.upperMeters.coordinateX - center.coordinateX) *
                                            (upper.upperMeters.coordinateZ - upper.lowerMeters.coordinateZ);
    compare(sectionSquareMeters, upperSectionSquareMeters, 1e-16, "thin-bank section above the sphere center (m²)");

    const Vector3Double centerInLowerBank{center.coordinateX, center.coordinateY,
                                          lower.lowerMeters.coordinateZ + lowerThicknessMeters / 2};
    const auto inside = readSphere(matter, centerInLowerBank, 0.0078125, "small sphere in the lower bank");
    require(!inside.hits.empty() && inside.hits.back().point < 6 &&
                std::ranges::all_of(inside.hits, &world::MatterSphereHit::positiveVolume),
            "small sphere in the lower bank escaped its occupied layer");
    if (gapMeters > 0) {
        const double halfGap = gapMeters / 2;
        require(readSphere(matter, center, std::nextafter(halfGap, 0), "sphere within the thin gap").hits.empty(),
                "sphere within the gap hit a bank below the tangent radius");
        const auto tangent = readSphere(matter, center, halfGap, "thin gap with both banks tangent");
        // Each projection is strictly inside one of the two triangular faces on its bank.
        require(tangent.hits.size() == 2 &&
                    std::ranges::none_of(tangent.hits, &world::MatterSphereHit::positiveVolume) &&
                    tangent.hits.front().point < 6 && tangent.hits.back().point >= 6,
                "sphere at the tangent radius failed to touch both banks with zero volume");
    }
    constexpr double radius = 0.03125;
    const auto search = std::chrono::steady_clock::now();
    const auto measured = checked(world::readMatterSphere(matter, center, radius), "measure thin-bank sphere");
    const auto queryMicroseconds = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - search);
    const auto wide = readSphere(matter, center, radius, "thin gap with both banks in range");
    require(std::ranges::any_of(wide.hits,
                                [](const auto& hit) {
                                    return hit.point < 6 && hit.positiveVolume;
                                }) &&
                std::ranges::any_of(wide.hits,
                                    [](const auto& hit) {
                                        return hit.point >= 6 && hit.positiveVolume;
                                    }),
            "sphere crossing the seam failed to include positive volume on both banks");
    const auto enclosing = readSphere(matter, center, 0.25, "sphere enclosing every corner of both banks");
    require(enclosing.hits.size() == volumes.size() &&
                std::ranges::all_of(enclosing.hits, &world::MatterSphereHit::positiveVolume),
            "sphere enclosing both banks missed an occupied tetrahedron");
    std::printf("matter sphere | gap %.9f m, radius %.9f m, %zu candidates, %zu hits, contact %.12g m², "
                "index %zu bytes built in %.2f µs, query %.2f µs\n",
                gapMeters, radius, measured.candidates.size(), measured.hits.size(), contactSquareMeters,
                world::indexStorageBytes(*matter), buildMicroseconds.count(), queryMicroseconds.count());
}

void checkInvalidAndEmpty() {
    const auto matter =
        checked(world::makeMatterView({}, 41, {{{-1, -1, -1}, {1, 1, 1}}, 1, 16}), "build empty matter");
    constexpr double infinity = std::numeric_limits<double>::infinity();
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double maximum = std::numeric_limits<double>::max();
    for (const double radius : {0.0, -1.0, infinity, nan}) {
        require(!world::readMatterSphere(matter, {}, radius), std::format("invalid radius {:.17g} m accepted", radius));
    }
    require(!world::readMatterSphere({}, {}, 1), "missing matter accepted");
    require(!world::readMatterSphere(matter, {0, infinity, 0}, 1), "infinite center accepted");
    require(!world::readMatterSphere(matter, {0, 0, nan}, 1), "NaN center accepted");
    for (double sign : {-1, 1}) {
        require(!world::readMatterSphere(matter, {sign * maximum, 0, 0}, 1),
                "accepted a rounded finite coordinate bound beyond the exact finite range");
    }
    require(!world::readMatterSphere(matter, {maximum, 0, 0}, maximum), "accepted an overflowing coordinate bound");
    require(readSphere(matter, {}, maximum, "finite endpoints at the limit").hits.empty(),
            "empty snapshot returned a hit");
}

} // namespace

bool checkSphere() try {
    checkFeatures();
    checkThinBanks(0);
    checkThinBanks(0.015625);
    checkInvalidAndEmpty();
    std::puts("matter sphere | exact face, edge, vertex, thin extent, vacuum, seams, translated coordinates, and range "
              "verified");
    return true;
} catch (const std::exception& exception) {
    std::fprintf(stderr, "matter sphere: %s\n", exception.what());
    return false;
}
} // namespace derivean::engine::test::interaction
