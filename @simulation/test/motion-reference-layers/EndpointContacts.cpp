#include "LayerChecks.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"
#include <algorithm>

namespace derivean::simulation::test::motionReference::layers {
namespace {
constexpr double seconds = 1.0 / 8192;
// Unit tetrahedron, 1 kg, 1 J. The first corner accelerates by 40/3 m/s² towards each opposing face.
constexpr double shiftMeters = 2 * seconds + (20.0 / 3) * seconds * seconds;

world::MaterialPointInput corner(double origin, double side, double vertical) {
    const double first = origin + side * shiftMeters;
    const double height = 1.5 + vertical * shiftMeters;
    const world::MaterialVolume extent{{{{first, 1, height},
                                         {first + (side == 0 ? 1 : side), 1, height},
                                         {first, 2, height},
                                         {first, 1, height + vertical}}}};
    return {extent, {{0, 1}}, 1, {-2 * side, 0, -2 * vertical}};
}

world::MatterView initial(std::span<const world::MaterialPointInput> points) {
    return checked(world::makeMatterView(points, 474, {{{-1, -1, 0}, {15, 3, 3}}, 2, 200}),
                   "store simultaneous impacts");
}

std::array<double, 2> independentPairs(double first, double second) {
    const std::array points{corner(first, 0, -1), corner(first, 0, 1), corner(second, 0, -1), corner(second, 0, 1)};
    const auto start = initial(points);
    const auto result =
        checked(motion::advanceMotion(start, 475, seconds, recoverReferenceGas), "resolve two simultaneous pairs");
    checkContactBalance(start, result, seconds);
    const auto& fields = *result.matter->fields;
    const auto velocity = checked(motion::motionVelocities(fields), "read both pairs");
    std::array<double, 2> rates{};
    for (std::size_t lower : {0, 2}) {
        const auto& position = fields.extents[lower].cornersMeters[0];
        compare(position.coordinateZ, 1.5, rounding * 2, "impact height (m)");
        compare(position, fields.extents[lower + 1].cornersMeters[0], rounding * 16,
                "simultaneous impact location (m)");
        const auto impulse = result.report.work.at(lower).pressureImpulseKilogramMetersPerSecond;
        const double opening = velocity.at(lower + 1)[0].coordinateZ - velocity.at(lower)[0].coordinateZ;
        rates[lower / 2] = opening;
        require(opening > 0 && impulse.coordinateZ < 0,
                std::format("pair at X={} m, expected opening and downward impulse, measured {} m/s and {} N s",
                            position.coordinateX, opening, impulse.coordinateZ));
        compare(world::addVectors(impulse, result.report.work.at(lower + 1).pressureImpulseKilogramMetersPerSecond), {},
                rounding * 8, "pair pressure impulse (N s)");
    }
    return rates;
}

bool sharedCorner(bool reverse) {
    std::array points{corner(1.5, 1, 1), corner(1.5, -1, 1), corner(1.5, 1, -1)};
    if (reverse) {
        std::ranges::reverse(points);
    }
    const auto start = initial(points);
    const auto step = motion::advanceMotion(start, 475, seconds, recoverReferenceGas);
    if (!step) {
        require(step.error().reason.find("contact") != std::string::npos && start->fields->revision == 474,
                std::format("unexpected simultaneous contact rejection: {}", step.error().reason));
        return false;
    }
    checkContactBalance(start, *step, seconds);
    const auto& fields = *step->matter->fields;
    const auto velocity = checked(motion::motionVelocities(fields), "read shared corner");
    const std::size_t middle = reverse ? 2 : 0;
    const auto site = fields.extents[middle].cornersMeters[0];
    for (std::size_t other : {std::size_t{1}, 2 - middle}) {
        compare(fields.extents[other].cornersMeters[0], site, rounding * 2, "shared impact location (m)");
    }
    const double openingX = velocity.at(middle)[0].coordinateX - velocity.at(1)[0].coordinateX;
    const double openingZ = velocity.at(middle)[0].coordinateZ - velocity.at(2 - middle)[0].coordinateZ;
    require(openingX > 0 && openingZ > 0,
            std::format("shared corner still closing, opening rates X {} and Z {} m/s", openingX, openingZ));
    return true;
}
} // namespace

void checkEndpointContacts() {
    const auto direct = independentPairs(2, 12);
    const auto reversed = independentPairs(12, 2);
    for (std::size_t pair : {0, 1}) {
        compare(direct[pair], reversed[1 - pair], rounding * 8, "order-independent opening rate (m/s)");
    }
    const bool accepted = sharedCorner(false);
    require(sharedCorner(true) == accepted, "shared contact acceptance depends on input order");
}
} // namespace derivean::simulation::test::motionReference::layers
