#include "LayerChecks.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "motion-contact/fn/ContactLoad.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
#include <span>
#include <vector>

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

world::MatterView incidentPair(double originMeters, double driftMetersPerSecond, double shiftMeters,
                               double massKilograms, double energyJoules,
                               const std::vector<world::ComponentMass>& composition) {
    std::vector<world::MaterialPointInput> owners;
    for (double side : {-1., 1.}) {
        const double height = 1.5 + side * shiftMeters;
        const world::MaterialVolume extent{{{{originMeters, originMeters, height},
                                             {originMeters + 1, originMeters, height},
                                             {originMeters, originMeters + 1, height},
                                             {originMeters, originMeters, height + side}}}};
        const auto momentum =
            world::scaleVector({driftMetersPerSecond, driftMetersPerSecond, -2 * side}, massKilograms);
        owners.push_back({extent, composition, energyJoules, momentum});
    }
    return checked(world::makeMatterView(owners, 474, {{{-1, -1, 0}, {15, 3, 3}}, 2, 200}), "store incident pair");
}

void checkFrame(double seconds, double massKilograms, double energyJoules, double pressurePascals,
                const std::vector<world::ComponentMass>& composition, motion::MaterialProvider material,
                std::span<const std::pair<double, double>> frames, double speedScale) {
    // At corner zero the uniform tetrahedron's pressure acceleration is 20 p / (6 m) for unit legs.
    const double shiftMeters = 2 * seconds + (10 * pressurePascals / (6 * massKilograms)) * seconds * seconds;
    const auto advance = [&](double offset, double drift, const std::string& label) {
        auto initial = incidentPair(offset, drift, shiftMeters, massKilograms, energyJoules, composition);
        const auto first = checked(motion::advanceMotion(initial, 475, seconds, material), label);
        checkContactBalance(initial, first, seconds);
        const auto second = checked(motion::advanceMotion(first.matter, 476, seconds, material), label);
        checkContactBalance(first.matter, second, seconds);
        // A rounded endpoint may put the first impulse on either side of the interval boundary.
        const auto impulse = world::addVectors(first.report.work.at(0).pressureImpulseKilogramMetersPerSecond,
                                               second.report.work.at(0).pressureImpulseKilogramMetersPerSecond);
        require(impulse.coordinateZ < 0, label + " missing downward impulse");
        return std::pair{second.matter, impulse};
    };
    const auto [reference, impulse] = advance(0, 0, "stationary frame");
    const auto& original = *reference->fields;
    const auto velocities = checked(motion::motionVelocities(original), "reference frame velocities");
    const double speedTolerance = rounding * speedScale;
    compare(velocities.at(0)[1].coordinateZ, velocities.at(0)[2].coordinateZ, speedTolerance,
            "symmetric closing edge after rebound (m/s)");
    for (const auto& [offset, drift] : frames) {
        const auto label = std::format("mass {} kg, XY offset {} m, drift {} m/s", massKilograms, offset, drift);
        const auto [moving, shiftedImpulse] = advance(offset, drift, label);
        compare(shiftedImpulse, impulse, speedTolerance * massKilograms, label + " total pressure impulse (N s)");
        const auto& fields = *moving->fields;
        const auto shifted = checked(motion::motionVelocities(fields), label);
        const double translation = offset + 2 * drift * seconds;
        for (std::size_t owner = 0; owner < 2; ++owner) {
            compare(fields.internalEnergyJoules.at(owner), original.internalEnergyJoules.at(owner),
                    rounding * energyJoules, label + " internal energy (J)");
            for (std::size_t corner = 0; corner < 4; ++corner) {
                const auto site = std::format("{} owner {} corner {}", label, owner, corner);
                const auto position = original.extents.at(owner).cornersMeters[corner];
                compare(fields.extents.at(owner).cornersMeters[corner],
                        world::addVectors(position, {translation, translation, 0}), rounding * 4,
                        site + " position (m)");
                compare(shifted.at(owner)[corner], world::addVectors(velocities.at(owner)[corner], {drift, drift, 0}),
                        speedTolerance, site + " velocity (m/s)");
            }
        }
    }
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
    constexpr std::array gasFrames{std::pair{2., 0.}};
    checkFrame(1. / 8192, 1, 1, 4, {{0, 1}}, recoverReferenceGas, gasFrames, 8);
    // Fixed S04 regression inputs preserve the low bits of the pressure-dependent collision.
    constexpr double massKilograms = 722.96618139221391;
    constexpr std::array<std::pair<double, double>, 4> hotFrames{{{0, 2}, {0, 64}, {0, 128}, {2, 0}}};
    checkFrame(1.e-6, massKilograms, 2127681698.9937918, 27.246e9,
               {{thermodynamics::ironComponent, 0.3 * massKilograms},
                {thermodynamics::forsteriteComponent, 0.7 * massKilograms}},
               motion::recoverMotionMaterial, hotFrames, 512);
}
} // namespace derivean::simulation::test::motionReference::layers
