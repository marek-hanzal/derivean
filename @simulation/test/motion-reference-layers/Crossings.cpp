// 299 lines. Keep the regular sweeps and exact first-contact checks together for all competing roots.
#include "LayerChecks.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "moving-contact/fn/ContactLocation.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include <algorithm>

namespace derivean::simulation::test::motionReference::layers {
namespace {
using Fraction = boost::multiprecision::cpp_rational;
constexpr double spacing = 0x1p-53;

auto regularPaths(const world::MaterialVolume& first, const world::MaterialVolume& firstEnd,
                  const world::MaterialVolume& second, const world::MaterialVolume& secondEnd) {
    using world::moving::preservesOrientation;
    require(preservesOrientation(first, firstEnd) && preservesOrientation(second, secondEnd), "singular sweep");
    world::moving::CornerPaths paths;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        paths[corner] = {first.cornersMeters[corner], firstEnd.cornersMeters[corner]};
        paths[corner + 4] = {second.cornersMeters[corner], secondEnd.cornersMeters[corner]};
    }
    return paths;
}

auto exactCrossing(const world::moving::CornerPaths& paths, const Fraction& expected,
                   const world::ContactPolygon& support, bool connected = false) {
    auto hit = checked(world::moving::sweptContact(paths, connected), "sweep contact");
    require(hit.has_value(), std::format("missed crossing at {}", expected.str()));
    const double bound = expected == world::rationalCoordinate(0.5 + spacing) ? 0.5 + spacing : 0.5;
    compare(hit->timeFraction, bound, 0, "lower crossing fraction");
    require(hit->sampleFraction == expected && hit->secondOffsetMeters == world::ExactPosition{} &&
                std::ranges::is_permutation(hit->polygonMeters, support),
            std::format("expected {} sites at {}, got {} at {}", support.size(), expected.str(),
                        hit->polygonMeters.size(), hit->sampleFraction.str()));
    require(support.size() != 1 || hit->positionMeters == support.front(), "point contact moved off its tip");
    return *hit;
}

auto checkCrossing(const world::MaterialVolume& initial, const world::MaterialVolume& final, double riseMeters,
                   const world::ContactPolygon& support, Vector3Double center) {
    constexpr world::MaterialVolume lower{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}}}};
    const auto paths = regularPaths(lower, lower, initial, final);
    // The first closing height is 1 - (2 - rise) s metres.
    const auto event = exactCrossing(paths, 1 / (2 - world::rationalCoordinate(riseMeters)), support);
    compare(world::roundExactPosition(event.positionMeters), center, 0, "first support centroid (m)");
    return world::moving::projectedContactSites(paths, event);
}

void checkHorizontalFace(const world::moving::CornerPaths& paths, const Fraction& expected,
                         const world::ContactPolygon& support) {
    for (bool connected : {false, true}) {
        const auto hit = exactCrossing(paths, expected, support, connected);
        compare(hit.unitNormalFromFirst, {0, 0, 1}, 0, "closing face normal");
    }
}

void checkTangentialGap(bool faceInterior) {
    // At the Z crossing the tip lies strictly inside either the edge [0,2] or the face |Y| < X < 1.
    const world::MaterialVolume lower =
        faceInterior ? world::MaterialVolume{{{{1, 1, 0}, {1, -1, 0}, {0.5, 0, -0.25}, {0, 0, 0}}}}
                     : world::MaterialVolume{{{{1, 1, -0.5}, {1, -1, -0.5}, {0, 0, 0}, {2, 0, 0}}}};
    const auto upper = [faceInterior](double coordinateX, double height) -> world::MaterialVolume {
        return {{{{coordinateX, 0, height},
                  {coordinateX - 0.5, 0.125, height + 2},
                  {coordinateX - 2, -3, height + 1},
                  {coordinateX - 0.125, 1, height + (faceInterior ? 0.5 : 0)}}}};
    };
    const auto paths = regularPaths(lower, lower, upper(-50, 1), upper(50 - 0x1p-47, -1 + 0x1p-52));
    const Fraction expected = 1 / (2 - world::rationalCoordinate(0x1p-52));
    const world::ExactPosition tip{Fraction{18, world::powerOfTwo(53) - 1}, 0, 0};
    checkHorizontalFace(paths, expected, {tip});
}

void checkOpeningRoot(double initialCoordinateY, bool disjoint = false) {
    // With u = s - 1/2, the tip's gap is 64 u (1/2 + spacing - Y(s)).
    constexpr world::MaterialVolume first{{{{0, 0, 0}, {1, 0, 0}, {0, 1, -32}, {0, 0, -1}}}};
    auto firstEnd = first;
    firstEnd.cornersMeters[2].coordinateZ = 32;
    world::MaterialVolume second{{{{-1, initialCoordinateY, -16 - 0x1p-48}, {0, 0, 0}, {-1, 0, 1}, {-1, 1, 40}}}};
    if (initialCoordinateY < 0) {
        const double shift = disjoint ? -0.125 : 0;
        const double height = disjoint ? 1 : 0;
        second.cornersMeters[1] = {shift, 0, height};
        second.cornersMeters[2] = {-1 + shift, -0.75, 64 + height};
        second.cornersMeters[3] = {-2 + shift, -1.5, 64 + height};
    }
    const double finalCoordinateY = initialCoordinateY < 0 ? 1.5 : 1;
    auto secondEnd = second;
    secondEnd.cornersMeters[0] = {disjoint ? 1 - spacing : 1, finalCoordinateY, 16 + 0x1p-48};
    const auto paths = regularPaths(first, firstEnd, second, secondEnd);
    const auto start = world::rationalCoordinate(initialCoordinateY);
    const auto ordinate = world::rationalCoordinate(0.5 + spacing);
    const Fraction expected = (ordinate - start) / (world::rationalCoordinate(finalCoordinateY) - start);
    const Fraction delta = expected - Fraction{1, 2};
    const Fraction abscissa = 2 * delta - (disjoint ? world::rationalCoordinate(spacing) * expected : 0);
    const world::ExactPosition tip{abscissa, ordinate, 64 * delta * ordinate};
    const auto support = disjoint ? world::ContactPolygon{tip} : world::ContactPolygon{{}, tip};
    exactCrossing(paths, expected, support);
}

world::MaterialVolume rotatingFace(double time) {
    return {{{{0, 0, 0}, {1, time, 0}, {0, 1, time}, {0, 0, -1}}}};
}

void checkCubicOpening(bool doubleRoot) {
    // For u = s - 1/2 and h = spacing the gaps are u²(h - 2u) and u(h - u)(h - 3u).
    const auto upper = [doubleRoot](double time) -> world::MaterialVolume {
        if (doubleRoot) {
            return {{{{0.25 - 2 * time, 0.25 + (0.25 - spacing) * time, 0.25 * time}, {}, {-1, 0, 2}, {-2, 0, 2}}}};
        }
        const Vector3Double tip{0.25 + 3 * time, (0.25 + 4 * spacing) * time, spacing * spacing * time};
        return {{{tip, {}, {-12, -1, 16}, {-24, -2, 16}}}};
    };
    const auto paths = regularPaths(rotatingFace(-0.5), rotatingFace(0.5), upper(-0.5), upper(0.5));
    const Fraction expected = Fraction{1, 2} + world::rationalCoordinate(spacing) / (doubleRoot ? 2 : 3);
    const auto tip = world::moving::contactGeometry::position(paths[4], expected);
    exactCrossing(paths, expected, {{}, tip}, true);
}

void checkCubicReopening(bool disjoint) {
    // With u = (s - 1/2) / spacing, the gap is height * (1 + scale*u) * (1-u) * (1-2u).
    constexpr double scale = spacing * 0x1p-10, height = scale * scale / 4;
    const auto upper = [disjoint](double time) -> world::MaterialVolume {
        const Vector3Double tip{0.5 * (1 + time), 0.75 * scale * (1 + time), height * (1 + time)};
        return {{{tip, {0, 0, disjoint ? height : 0}, {-12, -1, 16}, {-24, -2, 16}}}};
    };
    constexpr double half = 0x1p-11;
    const auto paths = regularPaths(rotatingFace(-half), rotatingFace(half), upper(-half), upper(half));
    const Fraction expected = Fraction{1, 2} + world::rationalCoordinate(spacing) / 2;
    const auto tip = world::moving::contactGeometry::position(paths[4], expected);
    exactCrossing(paths, expected, disjoint ? world::ContactPolygon{tip} : world::ContactPolygon{{}, tip});
}

void checkChangingSeparator(double delay) {
    // X stops separating at or just after 1/2, while Z still separates.
    constexpr world::MaterialVolume lower{{{{0, 0, 0}, {0, 1, 0}, {0, 0, -1}, {1, 0, 0}}}};
    constexpr world::MaterialVolume upper{{{{-1, 0, 2}, {-1, 1, 1}, {0, 1, 0}, {-1, 0.1, 1}}}};
    auto target = upper;
    target.cornersMeters[3] = {1 - delay, 0.1, -1 + 2 * spacing + delay};
    const auto paths = regularPaths(lower, lower, upper, target);
    const Fraction expected = 1 / (2 - world::rationalCoordinate(2 * spacing + delay));
    const world::ExactPosition tip{2 * expected * world::rationalCoordinate(spacing), world::rationalCoordinate(0.1),
                                   0};
    checkHorizontalFace(paths, expected, {{0, 1, 0}, tip});
}

void checkRotatingSeparator(bool disjoint) {
    // The rotating plane Z = (1 + 8s) X loses separation before Z = 0.
    const auto lower = [](double depth) -> world::MaterialVolume {
        return {{{{0, 0, 0}, {0, 1, 0}, {-1, 0, -depth}, {1, 0, 0}}}};
    };
    const Vector3Double corner = disjoint ? Vector3Double{-1, 1, 1} : Vector3Double{0, 1, 0};
    const world::MaterialVolume upper{{{{-0.5, 0.25, 0x1p-56}, {-2, 0, 2}, corner, {-4, 0.5, 2.5}}}};
    auto target = upper;
    target.cornersMeters[0] = {0.5 - spacing, 0.25, -0x1p-56 + 3 * 0x1p-109};
    const auto paths = regularPaths(lower(1), lower(9), upper, target);
    const Fraction expected = 1 / (2 - 3 * world::rationalCoordinate(spacing));
    const world::ExactPosition tip{(2 * expected - 1) / 6, Fraction{1, 4}, 0};
    checkHorizontalFace(paths, expected, disjoint ? world::ContactPolygon{tip} : world::ContactPolygon{{0, 1, 0}, tip});
}

void checkSecantOvershoot() {
    // The rotating face loses separation at u ≈ 0.298, but its secant reaches u ≈ 0.8, after the Z hit.
    constexpr world::MaterialVolume lower{{{{0, 0, 0}, {0, 1, 0}, {-0.0625, 0, -1}, {1, 0, 0}}}};
    auto final = lower;
    final.cornersMeters[2].coordinateX = 0.0625;
    constexpr world::MaterialVolume upper{
        {{{-9 * 0x1p-61 - 0x1p-110, 0.25, 0.375}, {-0.25, 0.25, 0.625}, {-0.25, 0.5, 0.625}, {-0.25, 0.25, 0.875}}}};
    auto target = upper;
    for (auto& corner : target.cornersMeters) {
        corner.coordinateZ -= 0.75;
    }
    target.cornersMeters[0] = {9 * 0x1p-61, 0.25, -0.375 + spacing};
    const auto paths = regularPaths(lower, final, upper, target);
    const Fraction expected = 3 / (6 - 8 * world::rationalCoordinate(spacing));
    const auto tip = world::moving::contactGeometry::position(paths[4], expected);
    require(tip[0] > 0 && tip[0] + tip[1] < 1 && tip[2] == 0, "tip outside horizontal triangle");
    checkHorizontalFace(paths, expected, {tip});
}

void checkCoincidentCorners() {
    // Stretch both bases. The separating triple product is proportional to (1+s)^2 (1-3s).
    world::moving::CornerPaths paths;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        const double coordinateX = corner == 1 ? 1 : 0;
        const double coordinateY = corner == 2 ? 1 : 0;
        const double height = corner == 0 ? 0 : 1;
        paths[corner] = {Vector3Double{coordinateX, coordinateY, -height},
                         Vector3Double{2 * coordinateX, 2 * coordinateY, -height}};
        paths[corner + 4] = {Vector3Double{coordinateX, coordinateY, 1 + height},
                             Vector3Double{2 * coordinateX, 2 * coordinateY, height - 2}};
    }
    const auto hit = checked(world::moving::sweptContact(paths, false), "sweep stretching tetrahedra");
    require(hit && hit->sampleFraction == Fraction{1, 3} && hit->positionMeters == world::ExactPosition{} &&
                hit->secondOffsetMeters == world::ExactPosition{},
            "expected coincident corners at the origin at 1/3");

    // A later coincidence must not mask an earlier face hit inside the same binary64 bracket.
    paths[1] = {Vector3Double{1, 0, 0}, Vector3Double{2, 0, 0}};
    paths[2] = {Vector3Double{0, 1, 0}, Vector3Double{0, 2, 0}};
    paths[4] = {Vector3Double{0, 0, 1}, Vector3Double{0, 0, -1 + 3 * spacing}};
    paths[5] = {Vector3Double{0.25, 0.25, 1}, Vector3Double{0.25, 0.25, -1 + spacing}};
    paths[6].fill({0, 0.5, 1.25});
    paths[7].fill({0, 0, 2});
    const auto earlier = checked(world::moving::sweptContact(paths, false), "sweep before coincident corners");
    require(earlier && earlier->sampleFraction < 1 / (2 - 3 * world::rationalCoordinate(spacing)) &&
                earlier->positionMeters == world::exactPlanePosition({0.25, 0.25, 0}),
            "later coincidence masked an earlier face hit");
}

void checkClosureAfterGraze(double finalWidthMeters, double finalCoordinateX) {
    // The origin persists. Against Z = -5 s X, corner 5 has gap (5 s - 2)^2 and only grazes at 2/5.
    world::moving::CornerPaths paths{};
    paths[1] = {Vector3Double{4, 0, 0}, Vector3Double{4, 0, -20}};
    paths[2] = {Vector3Double{0, 1, 0}, Vector3Double{0, finalWidthMeters, 0}};
    paths[3].fill({0, 0, -1});
    paths[5] = {Vector3Double{0, 0.25, 4}, Vector3Double{5, 0.25, -16}};
    paths[6] = {Vector3Double{0.125, 1, 1}, Vector3Double{finalCoordinateX, 1, -1.125}};
    paths[7].fill({-1, 0, 8});
    const auto hit = checked(world::moving::sweptContact(paths, false), "sweep beyond persistent corner");
    require(hit.has_value(), "missed closure after a graze");
    if (finalCoordinateX == 0.125) {
        // The determinant 4 (1+s) (1-3s/2) vanishes exactly when corner 6 joins the origin.
        const world::ExactPosition tip{Fraction{1, 8}, 1, Fraction{-5, 12}};
        const world::ExactPosition center{Fraction{1, 16}, Fraction{1, 2}, Fraction{-5, 24}};
        require(hit->sampleFraction == Fraction{2, 3} && hit->positionMeters == center &&
                    hit->secondOffsetMeters == world::ExactPosition{} &&
                    std::ranges::is_permutation(hit->polygonMeters, world::ContactPolygon{{}, tip}),
                std::format("expected the whole closing segment at 2/3, got {} sites at {}", hit->polygonMeters.size(),
                            hit->sampleFraction.str()));
        return;
    }
    // With X = 1/8 - s/16 the gap has an irrational root. Verify the bracket and both actual features.
    const auto gap = [](double fraction) -> Fraction {
        const auto time = world::rationalCoordinate(fraction);
        return 16 - 24 * time - 5 * time * time;
    };
    require(gap(hit->timeFraction) > 0 && gap(std::nextafter(hit->timeFraction, 1.)) < 0,
            std::format("wrong bracket for the curved gap at {}", hit->timeFraction));
    const auto& time = hit->sampleFraction;
    const auto& first = hit->positionMeters;
    const auto& offset = hit->secondOffsetMeters;
    const Fraction along = first[1] + offset[1];
    require(first[2] == -5 * time * first[0] && along > 0 && along <= 1 &&
                16 * (first[0] + offset[0]) == along * (2 - time) &&
                8 * (first[2] + offset[2]) == along * (8 - 17 * time) &&
                (finalWidthMeters == 1 ? first[0] + 4 * first[1] == 4 : along == 1),
            "lost the incoming tip or clipped edge at an irrational root");
}
} // namespace

void checkContactCrossings() {
    checkTangentialGap(false);
    checkTangentialGap(true);
    checkOpeningRoot(0);
    checkOpeningRoot(spacing);
    checkOpeningRoot(-0.5);
    checkOpeningRoot(-0.5, true);
    checkCubicOpening(false);
    checkCubicOpening(true);
    checkChangingSeparator(0);
    checkChangingSeparator(spacing);
    for (bool disjoint : {false, true}) {
        checkRotatingSeparator(disjoint);
        checkCubicReopening(disjoint);
    }
    checkSecantOvershoot();
    checkCoincidentCorners();
    checkClosureAfterGraze(2, 0.125);
    checkClosureAfterGraze(2, 0.0625);
    checkClosureAfterGraze(1, 0.0625);
    world::MaterialVolume upper{{{{0.125, 0.125, 1}, {0.5, 0.125, 1}, {0.125, 0.5, 1.25}, {0.125, 0.125, 2}}}};
    auto target = upper;
    target.cornersMeters[0].coordinateZ = -1 + spacing;
    target.cornersMeters[1].coordinateZ = -1 + 3 * spacing;
    constexpr Vector3Double first{0.125, 0.125, 0};
    const auto point = world::exactPlanePosition(first);
    const auto sites = checkCrossing(upper, target, spacing, {point}, first);
    // The second corner still has a gap of 2 / (2^54 - 1) m. Each site must stay on its own surface.
    const auto foot = world::exactPlanePosition({0.5, 0.125, 0});
    auto raised = foot;
    raised[2] = Fraction{2, world::powerOfTwo(54) - 1};
    require(std::ranges::contains(sites, std::pair{point, point}) &&
                std::ranges::contains(sites, std::pair{foot, raised}),
            "projected sites lost the distinct gap at the second corner");
    std::swap(upper.cornersMeters[0], upper.cornersMeters[1]);
    std::swap(target.cornersMeters[0], target.cornersMeters[1]);
    checkCrossing(upper, target, spacing, {point}, first);
    target.cornersMeters[0].coordinateZ = -1 + spacing;
    checkCrossing(upper, target, spacing, {point, foot}, {0.3125, 0.125, 0});

    // The origin persists. Corner 1 leaves the plane at 1/2, just before corner 2 closes the edge.
    upper = {{{{0, 0, 0}, {-0.5, 0.5, -spacing / 2}, {0.5, 0, 1}, {0, 0, 2}}}};
    target = upper;
    target.cornersMeters[1] = {0.5, 0.5, spacing / 2};
    target.cornersMeters[2].coordinateZ = -1 + 2 * spacing;
    checkCrossing(upper, target, 2 * spacing, {{}, world::exactPlanePosition({0.5, 0, 0})}, {0.25, 0, 0});
}
} // namespace derivean::simulation::test::motionReference::layers
