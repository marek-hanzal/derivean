#pragma once
#include "LayerChecks.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "moving-contact/fn/ContactLocation.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include <algorithm>

namespace derivean::simulation::test::motionReference::layers::crossing {
using Fraction = boost::multiprecision::cpp_rational;
inline constexpr double spacing = 0x1p-53;

inline auto regularPaths(const world::MaterialVolume& first, const world::MaterialVolume& firstEnd,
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

inline auto exactCrossing(const world::moving::CornerPaths& paths, const Fraction& expected,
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

inline void checkHorizontalFace(const world::moving::CornerPaths& paths, const Fraction& expected,
                                const world::ContactPolygon& support) {
    for (bool connected : {false, true}) {
        const auto hit = exactCrossing(paths, expected, support, connected);
        compare(hit.unitNormalFromFirst, {0, 0, 1}, 0, "closing face normal");
    }
}

void checkOrder();
} // namespace derivean::simulation::test::motionReference::layers::crossing
