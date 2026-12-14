#include "LayerChecks.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/FirstMotionContact.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"

namespace derivean::simulation::test::motionReference::layers {
namespace {
world::MatterView opposingFaces(world::MaterialVolume lower, world::MaterialVolume upper, double lowerMetersPerSecond,
                                double upperMetersPerSecond) {
    const std::array pair{world::MaterialPointInput{lower, {{0, 1}}, 1, {0, 0, lowerMetersPerSecond}},
                          world::MaterialPointInput{upper, {{0, 1}}, 1, {0, 0, upperMetersPerSecond}}};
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

void checkMovingImpact() {
    // At 1 m the gap is one binary64 spacing. Contact at 2^-54 s is independent of common drift.
    constexpr double height = 1.0 + 0x1p-52;
    constexpr double seconds = 1.0 / 8192;
    constexpr world::MaterialVolume lower{{{{0, 0, 1}, {1, 0, 1}, {0, 1, 1}, {0, 0, 0}}}};
    constexpr world::MaterialVolume upper{{{{0, 0, height}, {1, 0, height}, {0, 1, height}, {0, 0, 2}}}};
    const auto impact = [&](double drift) {
        const auto start = opposingFaces(lower, upper, drift + 2, drift - 2);
        auto result = checked(motion::advanceMotion(start, 475, seconds, recoverReferenceGas),
                              std::format("advance one-spacing impact with drift {} m/s", drift));
        compare(result.report.elapsedSeconds, seconds, rounding * seconds, "moving impact interval (s)");
        const auto impulse = result.report.work.at(0).pressureImpulseKilogramMetersPerSecond;
        require(impulse.coordinateZ < 0, "missing repulsive contact impulse");
        compare(world::addVectors(impulse, result.report.work.at(1).pressureImpulseKilogramMetersPerSecond), {},
                rounding * 8, "opposing contact impulses (N s)");
        return result.matter->fields;
    };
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
    const auto falling = opposingFaces(lower, upper, 0, -4);
    auto end = falling->fields->extents;
    for (auto& corner : end[1].cornersMeters) {
        corner.coordinateZ -= 4;
    }
    checkFace(falling, end, {0, 1}, 0.25);

    // One edge is shared throughout. The third vertex closes the face only at the endpoint.
    constexpr world::MaterialVolume tilted{{{{0, 0, 0}, {1, 0, 0.25}, {0, 1, 0}, {0, 0, 1}}}};
    const auto hinged = opposingFaces(lower, tilted, 0, 0);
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
