#include "LayerChecks.hpp"
#include "motion-contact/fn/ResolveMotionContact.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/FirstMotionContact.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"

namespace derivean::simulation::test::motionReference::layers {
namespace {
world::MatterView opposingFaces(world::MaterialVolume lower, world::MaterialVolume upper,
                                Vector3Double lowerMetersPerSecond, Vector3Double upperMetersPerSecond) {
    const std::array pair{world::MaterialPointInput{lower, {{0, 1}}, 1, lowerMetersPerSecond},
                          world::MaterialPointInput{upper, {{0, 1}}, 1, upperMetersPerSecond}};
    return checked(world::makeMatterView(pair, 474, {{{0, 0, -1}, {1, 1, 2}}, 1, 100}), "store opposing triangles");
}

void checkFace(const world::MatterView& start, std::span<const world::MaterialVolume> end,
               std::array<std::size_t, 2> components, double fraction) {
    const auto contact = checked(motion::firstMotionContact(start, end, components), "sweep opposing triangles");
    require(contact && contact->firstPoint < 2 && contact->secondPoint < 2 &&
                contact->firstPoint != contact->secondPoint,
            "expected the two triangular faces to meet");
    compare(contact->timeFraction, fraction, rounding, "triangular contact fraction");
    compare(contact->positionMeters, {1.0 / 3, 1.0 / 3, 0}, rounding, "contact centroid (m)");
    compare(contact->unitNormalFromFirst, {0, 0, contact->firstPoint == 0 ? 1.0 : -1.0}, rounding, "triangle normal");
}

bool resolvedImpact(const world::MatterView& start, double seconds) {
    auto end = start->fields->extents;
    for (std::uint32_t owner = 0; owner < end.size(); ++owner) {
        const auto velocity = world::pointProperties(*start->fields, owner).velocityMetersPerSecond;
        for (auto& corner : end[owner].cornersMeters) {
            corner = world::addVectors(corner, world::scaleVector(velocity, seconds));
        }
    }
    const auto contact =
        checked(motion::firstMotionContact(start, end, std::array<std::size_t, 2>{0, 1}), "sweep closing faces");
    require(contact.has_value(), "missed closing triangular faces");
    return checked(motion::withinMotionContactResolution(start, *contact, end), "resolve swept impact");
}

void checkObliqueImpact(world::MaterialVolume lower, world::MaterialVolume upper, double seconds) {
    // At 2^-53 s the faces close a one-spacing gap and slip by half a spacing.
    const auto start = opposingFaces(lower, upper, {0, 0, 1}, {1, 0, -1});
    const auto result =
        checked(motion::advanceMotion(start, 475, seconds, recoverReferenceGas), "advance one-spacing oblique impact");
    compare(result.report.elapsedSeconds, seconds, rounding * seconds, "oblique impact interval (s)");
    // The two unit masses give inverse effective mass 16/3 per kg at the face centroid.
    // The slip shifts the weights by at most one spacing. Reversing 2 m/s still takes 3/4 N s to roundoff.
    compare(result.report.work.at(0).pressureImpulseKilogramMetersPerSecond, {0, 0, -0.75}, rounding,
            "lower oblique impact impulse (N s)");
    compare(result.report.work.at(1).pressureImpulseKilogramMetersPerSecond, {0, 0, 0.75}, rounding,
            "upper oblique impact impulse (N s)");
    compare(result.report.balance.angularMomentumResidualKilogramSquareMetersPerSecond, {}, rounding,
            "oblique impact angular momentum residual (kg m^2/s)");
    const auto& extents = result.matter->fields->extents;
    require(extents.at(1).cornersMeters[0].coordinateZ > extents.at(0).cornersMeters[0].coordinateZ,
            "oblique impact failed to reopen the gap");

    require(resolvedImpact(opposingFaces(lower, upper, {0, 0, 1}, {2, 0, -1}), seconds / 2),
            "rejected a one-spacing lever arm");
    // In squared spacings the transverse arm is 1 + 2^-54, which binary64 alone would round to 1.
    require(!resolvedImpact(opposingFaces(lower, upper, {0, 0, 1}, {2, 0x1p-26, -1}), seconds / 2),
            "accepted a lever arm longer than one spacing");
    for (std::size_t corner = 0; corner < 3; ++corner) {
        upper.cornersMeters[corner].coordinateZ += 0x1p-52;
    }
    require(!resolvedImpact(opposingFaces(lower, upper, {0, 0, 1}, {0, 0, -1}), seconds / 2),
            "accepted a two-spacing normal gap");
}

void checkMovingImpact() {
    // At 1 m the gap is one binary64 spacing. Contact at 2^-54 s is independent of common drift.
    constexpr double height = 1.0 + 0x1p-52;
    constexpr double seconds = 1.0 / 8192;
    constexpr world::MaterialVolume lower{{{{0, 0, 1}, {1, 0, 1}, {0, 1, 1}, {0, 0, 0}}}};
    constexpr world::MaterialVolume upper{{{{0, 0, height}, {1, 0, height}, {0, 1, height}, {0, 0, 2}}}};
    const auto impact = [&](double drift) {
        const auto start = opposingFaces(lower, upper, {0, 0, drift + 2}, {0, 0, drift - 2});
        auto result = checked(motion::advanceMotion(start, 475, seconds, recoverReferenceGas),
                              std::format("advance one-spacing impact with drift {} m/s", drift));
        compare(result.report.elapsedSeconds, seconds, rounding * seconds, "moving impact interval (s)");
        const auto impulse = result.report.work.at(0).pressureImpulseKilogramMetersPerSecond;
        require(impulse.coordinateZ < 0, "missing repulsive contact impulse");
        compare(world::addVectors(impulse, result.report.work.at(1).pressureImpulseKilogramMetersPerSecond), {},
                rounding * 8, "opposing contact impulses (N s)");
        return result.matter->fields;
    };
    checkObliqueImpact(lower, upper, seconds);
    const auto reference = impact(0);
    const auto referenceVelocities = checked(motion::motionVelocities(*reference), "read reference velocities");
    for (double drift : {-4., 4.}) {
        const auto fields = impact(drift);
        const auto velocities = checked(motion::motionVelocities(*fields), "read moving velocities");
        for (std::size_t owner = 0; owner < 2; ++owner) {
            compare(fields->internalEnergyJoules.at(owner), reference->internalEnergyJoules.at(owner), rounding,
                    "moving impact internal energy (J)");
            for (std::size_t corner = 0; corner < 4; ++corner) {
                const auto position = reference->extents.at(owner).cornersMeters[corner];
                compare(fields->extents.at(owner).cornersMeters[corner],
                        world::addVectors(position, {0, 0, drift * seconds}), rounding * 2,
                        "moving impact position (m)");
                compare(velocities.at(owner)[corner],
                        world::addVectors(referenceVelocities.at(owner)[corner], {0, 0, drift}), rounding * 8,
                        "moving impact velocity (m/s)");
            }
        }
    }
}

} // namespace

void checkTriangularContact() {
    constexpr world::MaterialVolume lower{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}}}};
    constexpr world::MaterialVolume upper{{{{0, 0, 1}, {1, 0, 1}, {0, 1, 1}, {0, 0, 2}}}};
    const auto falling = opposingFaces(lower, upper, {}, {0, 0, -4});
    auto end = falling->fields->extents;
    for (auto& corner : end[1].cornersMeters) {
        corner.coordinateZ -= 4;
    }
    checkFace(falling, end, {0, 1}, 0.25);

    // One edge is shared throughout. The third vertex closes the face only at the endpoint.
    constexpr world::MaterialVolume tilted{{{{0, 0, 0}, {1, 0, 0.25}, {0, 1, 0}, {0, 0, 1}}}};
    const auto hinged = opposingFaces(lower, tilted, {}, {});
    for (std::size_t component : {0, 1}) {
        const std::array<std::size_t, 2> components{0, component};
        end = hinged->fields->extents;
        end[1].cornersMeters[1].coordinateZ = 0.125;
        require(!checked(motion::firstMotionContact(hinged, end, components), "sweep shared edge"),
                "an existing edge triggered a premature face impact");
        end[1].cornersMeters[1].coordinateZ = 0;
        checkFace(hinged, end, components, 1);
    }
    checkMovingImpact();
}
} // namespace derivean::simulation::test::motionReference::layers
