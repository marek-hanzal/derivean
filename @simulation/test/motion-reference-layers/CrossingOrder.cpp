#include "CrossingChecks.hpp"

namespace derivean::simulation::test::motionReference::layers::crossing {
namespace {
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
    world::MaterialVolume upper{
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

    // A second tip meets the rotating plane exactly at u ≈ 3/4, after the horizontal impact.
    upper.cornersMeters[1] = {-0.5, 0.5, 0.5};
    target.cornersMeters[1] = {0.5 - 1.5 * spacing, 0.5, -0.5 + 1.5 * spacing};
    upper.cornersMeters[2].coordinateY = 0.25;
    target.cornersMeters[2].coordinateY = 0.25;
    auto twoTips = regularPaths(lower, final, upper, target);
    checkHorizontalFace(twoTips, expected, {tip});
    // Reverse the order of the horizontal and rotating faces while preserving orientation.
    std::swap(twoTips[0], twoTips[1]);
    std::swap(twoTips[2], twoTips[3]);
    checkHorizontalFace(twoTips, expected, {tip});
}

void checkThreeRoots() {
    // At u = (s - 1/2) / spacing the gap is 16 spacing³ (1/4-u)(3/4-u)(13/16-u).
    const auto upper = [](double time) -> world::MaterialVolume {
        const Vector3Double tip{32 * spacing - 16 * time, spacing * (3 * time + 16 * spacing),
                                39 * spacing * spacing * spacing / 16};
        return {{{tip, {-2, -2, 2}, {4, -2, 3}, {-2, 4, 4}}}};
    };
    const auto paths = regularPaths(rotatingFace(-0.5), rotatingFace(0.5), upper(-0.5), upper(0.5));
    const Fraction expected = Fraction{1, 2} + world::rationalCoordinate(spacing) / 4;
    exactCrossing(paths, expected, {world::moving::contactGeometry::position(paths[4], expected)});

    // One binary64 step in height (2⁻²¹⁰ m) breaks the exact secant. Only the first zero lies before u = 1/2.
    for (double toward : {0., 1.}) {
        auto initial = upper(-0.5), final = upper(0.5);
        const double height = std::nextafter(initial.cornersMeters[0].coordinateZ, toward);
        initial.cornersMeters[0].coordinateZ = height;
        final.cornersMeters[0].coordinateZ = height;
        const auto perturbed = regularPaths(rotatingFace(-0.5), rotatingFace(0.5), initial, final);
        const auto event = world::moving::sweptContact(perturbed, false);
        if (!event) {
            require(event.error().contains("chronology unresolved"), event.error());
            continue;
        }
        require(*event && (*event)->timeFraction == 0.5 &&
                    (*event)->sampleFraction < Fraction{1, 2} + world::rationalCoordinate(spacing) / 2,
                std::format("lost the first cubic crossing at tip height {} m", height));
    }
}

void checkReversedSecants() {
    const auto lower = [](double width) -> world::MaterialVolume {
        return {{{{0, 0, 0}, {0, 1, 0}, {width, 0, -1}, {1, 0, 0}}}};
    };
    constexpr double shift = spacing * spacing / 8;
    constexpr world::MaterialVolume upper{{{{-3 * spacing / 32 - shift, 0.25, 0.3125},
                                            {-spacing / 16 - shift, 0.5, 0.0625},
                                            {-0.25, 0.25, 0.25},
                                            {-0.25, 0.25, 0.5}}}};
    auto target = upper;
    target.cornersMeters[0] = {3 * spacing / 32, 0.25, -0.3125 - spacing / 2};
    target.cornersMeters[1] = {spacing / 16, 0.5, -0.0625 - 0.375 * spacing};
    const auto paths = regularPaths(lower(-0.0625), lower(0.0625), upper, target);
    const auto hit = checked(world::moving::sweptContact(paths, false), "sweep reversed secants");
    require(hit.has_value(), "missed the earlier of two rotating-face crossings");
    compare(hit->timeFraction, 0.5, 0, "lower fraction for reversed secants");
    // The Y=1/4 corner hits first although its secant is later. The other corner still has positive gap.
    const auto gap = [&](const world::ExactPosition& point) -> Fraction {
        return -point[0] - (hit->sampleFraction - Fraction{1, 2}) * point[2] / 8;
    };
    const auto first = world::moving::contactGeometry::position(paths[4], hit->sampleFraction);
    const auto second = world::moving::contactGeometry::position(paths[5], hit->sampleFraction);
    const auto tip = world::moving::contactGeometry::advance(hit->positionMeters, hit->secondOffsetMeters, 1);
    const auto faceGap = gap(hit->positionMeters);
    require(faceGap == 0, std::format("expected zero gap on the rotating face, got {} m", faceGap.str()));
    require(tip == first && gap(first) <= 0 && gap(second) > 0,
            std::format("expected Y=1/4 m before Y=1/2 m, got {} m at {}", tip[1].str(), hit->sampleFraction.str()));
}
} // namespace

void checkOrder() {
    for (bool disjoint : {false, true}) {
        checkRotatingSeparator(disjoint);
        checkCubicReopening(disjoint);
    }
    checkCubicOpening(false);
    checkCubicOpening(true);
    checkSecantOvershoot();
    checkThreeRoots();
    checkReversedSecants();
}
} // namespace derivean::simulation::test::motionReference::layers::crossing
