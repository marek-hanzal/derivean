#include "LayerChecks.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "motion-contact/fn/ContactLoad.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include <algorithm>

namespace derivean::simulation::test::motionReference::layers {
namespace {
void checkEarlyImpact(double heightMeters) {
    world::moving::CornerPaths paths;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        const double coordinateX = corner == 1 ? 1 : 0;
        const double coordinateY = corner == 2 ? 1 : 0;
        paths[corner].fill({coordinateX, coordinateY, corner == 3 ? -1. : 0.});
        paths[corner + 4] = {Vector3Double{coordinateX, coordinateY, corner == 3 ? 1. : heightMeters},
                             Vector3Double{coordinateX, coordinateY, corner == 3 ? 0. : -1.}};
    }
    const auto event = world::moving::sweptContact(paths, false);
    const auto label = std::format("early impact at initial gap {} m", heightMeters);
    if (heightMeters == std::numeric_limits<double>::denorm_min()) {
        require(!event && event.error().find("below binary64 range") != std::string::npos,
                "a positive contact time smaller than one subnormal must not become an initial contact");
        return;
    }
    const auto hit = checked(event, label);
    require(hit.has_value(), label);
    // h - (1+h)s = 0. For the powers of two below, h² is less than one spacing below h.
    const auto height = world::rationalCoordinate(heightMeters);
    require(hit->sampleFraction == height / (1 + height) && hit->secondOffsetMeters == world::ExactPosition{},
            std::format("{} has incorrect secant {} or nonzero residual", label, hit->sampleFraction.str()));
    compare(hit->timeFraction, std::nextafter(heightMeters, 0.), 0, label);
}

void checkPersistentVertex(double initialHeightMeters) {
    // The origin is shared. The moving face has z = -5 s x and its area acquires a factor (1+s).
    // For height 4 m the other vertex touches its interior at s = 2/5, then recedes.
    world::moving::CornerPaths paths{};
    paths[1] = {Vector3Double{4, 0, 0}, Vector3Double{4, 0, -20}};
    paths[2] = {Vector3Double{0, 1, 0}, Vector3Double{0, 2, 0}};
    paths[3].fill({0, 0, -1});
    paths[5] = {Vector3Double{0, 0.25, initialHeightMeters}, Vector3Double{5, 0.25, -16}};
    paths[6].fill({0, 1, 1});
    paths[7].fill({-1, 0, 8});
    for (bool connected : {false, true}) {
        const auto label =
            std::format("persistent vertex at initial height {} m, connected {}", initialHeightMeters, connected);
        const auto hit = checked(world::moving::sweptContact(paths, connected), label);
        if (initialHeightMeters >= 4) {
            require(!hit, label);
            continue;
        }
        require(hit.has_value(), label);
        const auto gapSign = [&](double fraction) {
            const auto time = world::rationalCoordinate(fraction);
            const boost::multiprecision::cpp_rational offset = 5 * time - 2;
            const boost::multiprecision::cpp_rational height =
                offset * offset + (1 - time) * (world::rationalCoordinate(initialHeightMeters) - 4);
            return height.sign();
        };
        require(hit->timeFraction < 0.4 && gapSign(hit->timeFraction) > 0 &&
                    gapSign(std::nextafter(hit->timeFraction, 1.)) < 0,
                std::format("{} did not bracket the first crossing at {}", label, hit->timeFraction));
    }
    if (initialHeightMeters == 4) {
        // The extra corner has gap 1.5 - 2s. A harmless graze in the first half must not hide this impact.
        paths[6] = {Vector3Double{0.125, 1, 1.5}, Vector3Double{0.125, 1, -1.125}};
        const auto later = checked(world::moving::sweptContact(paths, true), "search beyond persistent graze");
        require(later.has_value(), "missed closing vertex after a persistent graze");
        compare(later->timeFraction, 0.75, 0, "later crossing fraction");
        compare(world::roundExactPosition(later->positionMeters), {0.0625, 0.5, -0.234375}, 0,
                "closing edge midpoint (m)");
    }
}

void checkSteepPair(double slope) {
    world::moving::CornerPaths paths, separated;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        const double coordinateX = corner == 1 ? 1 : 0;
        const double coordinateY = corner == 2 ? 1 : 0;
        const double height = corner == 3 ? 1 : slope * (coordinateX + coordinateY);
        paths[corner].fill({coordinateX, coordinateY, -height});
        paths[corner + 4] = {Vector3Double{coordinateX, coordinateY, height + 0.125},
                             Vector3Double{coordinateX, coordinateY, height - 0.125}};
        separated[corner] = paths[corner];
        separated[corner + 4] = {paths[corner + 4].front(), Vector3Double{coordinateX, coordinateY, height + 0.0625}};
    }
    require(!checked(world::moving::sweptContact(separated, false), "closing to a positive gap"),
            "opposing tips retained a gap of 1/16 m");
    for (double direction : {1., -1.}) {
        const auto label = std::format("vertical approach, slope {}, direction {}", slope, direction);
        const auto hit = checked(world::moving::sweptContact(paths, false), label);
        require(hit && hit->timeFraction == 0.5, label + " expected opposing tips at midpoint");
        const auto pair = world::moving::cornerContactCandidate(paths, *hit);
        require(pair && pair->sampleFraction == hit->sampleFraction &&
                    pair->secondOffsetMeters == world::ExactPosition{},
                label + " no common support at the tips");
        compare(pair->unitNormalFromFirst,
                world::scaleVector({slope, slope, 1}, direction / std::sqrt(1 + 2 * slope * slope)), rounding,
                label + " supporting normal");
        std::ranges::rotate(paths, paths.begin() + 4);
    }
}

void checkCornerPair(double shiftX, double shiftY, bool resolvedAsPair) {
    constexpr world::MaterialVolume lower{{{{0, 0, 1.5}, {1, 0, 1.25}, {0, 1, 1.25}, {0, 0, 0.5}}}};
    const world::MaterialVolume upper{
        {{{shiftX, shiftY, 1.5}, {1, shiftY, 1.75}, {shiftX, 1, 1.75}, {shiftX, shiftY, 2.5}}}};
    const std::array start{lower, upper};
    auto end = start;
    world::moving::CornerPaths paths;
    for (std::size_t corner = 0; corner < 4; ++corner) {
        paths[corner].fill(lower.cornersMeters[corner]);
        end[1].cornersMeters[corner].coordinateZ -= 0.25;
        paths[corner + 4] = {upper.cornersMeters[corner], end[1].cornersMeters[corner]};
    }
    const auto label = std::format("tips shifted by ({}, {}) m", shiftX, shiftY);
    const auto hit = checked(world::moving::sweptContact(paths, false), label);
    require(hit && hit->unitNormalFromFirst.coordinateX * shiftX > 0 &&
                hit->unitNormalFromFirst.coordinateY * shiftY > 0,
            label + " expected separating axis");
    const auto pair = world::moving::cornerContactCandidate(paths, *hit);
    require(pair && pair->sampleFraction == hit->sampleFraction && pair->timeFraction == hit->timeFraction,
            label + " lost the witnessed event");
    const world::ExactPosition offset{world::rationalCoordinate(shiftX), world::rationalCoordinate(shiftY),
                                      -pair->sampleFraction / 4};
    require(pair->positionMeters == world::exactPlanePosition(lower.cornersMeters[0]) &&
                pair->secondOffsetMeters == offset,
            label + " corner sites differ from the actual trajectories");
    compare(pair->unitNormalFromFirst, world::scaleVector({1, 1, 4}, 1 / std::sqrt(18.)), rounding,
            label + " supporting normal");
    const motion::MotionContact contact{hit->timeFraction, 0, 1, world::roundExactPosition(hit->positionMeters),
                                        hit->unitNormalFromFirst};
    const auto valid = [&](const world::moving::ContactInstant& instant) {
        return checked(motion::contactLoads(start, end, contact, instant.positionMeters, instant), label).has_value();
    };
    require(valid(*hit), label + " original contact outside resolution");
    require(valid(*pair) == resolvedAsPair, label + " unexpected corner residual acceptance");

    std::ranges::rotate(paths, paths.begin() + 4);
    const auto reversed = checked(world::moving::sweptContact(paths, false), label);
    require(reversed.has_value(), label + " missed contact with exchanged owners");
    const auto exchanged = world::moving::cornerContactCandidate(paths, *reversed);
    require(exchanged && exchanged->sampleFraction == pair->sampleFraction &&
                world::faceDifference(exchanged->positionMeters, pair->positionMeters) == pair->secondOffsetMeters &&
                world::faceDifference(pair->positionMeters, exchanged->positionMeters) == exchanged->secondOffsetMeters,
            label + " exchanging owners changed the contact sites");
    compare(exchanged->unitNormalFromFirst, world::scaleVector(pair->unitNormalFromFirst, -1), 0,
            label + " supporting normal with exchanged owners");
}
} // namespace

void checkBoostContact() {
    for (double gap : {0x1p-75, 0x1p-76, 0x1p-1073, 0x1p-1074}) {
        checkEarlyImpact(gap);
    }
    for (double height : {std::nextafter(4., 3.), 4., std::nextafter(4., 5.)}) {
        checkPersistentVertex(height);
    }
    checkSteepPair(0.875);
    checkSteepPair(2.);
    for (double signX : {-1., 1.}) {
        for (double signY : {-1., 1.}) {
            checkCornerPair(signX * 0x1p-66, signY * 0x1p-66, true);
            checkCornerPair(signX * 0x1.8p-52, signY * 0x1.8p-52, false);
        }
    }
}
} // namespace derivean::simulation::test::motionReference::layers
