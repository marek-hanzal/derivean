#include "LayerChecks.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "planet-motion-field/fn/StoreMotion.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/MotionLayout.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"

namespace derivean::simulation::test::motionReference::layers {
namespace {
world::MatterView rotatingPair(double massKilograms, double internalJoules, Vector3Double angularVelocity,
                               Vector3Double upperSlip) {
    constexpr std::array volumes{world::MaterialVolume{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}}}},
                                 world::MaterialVolume{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}}};
    const std::vector<world::ComponentMass> composition{{thermodynamics::ironComponent, 0.3 * massKilograms},
                                                        {thermodynamics::forsteriteComponent, 0.7 * massKilograms}};
    const std::array points{world::MaterialPointInput{volumes[0], composition, internalJoules, {}},
                            world::MaterialPointInput{volumes[1], composition, internalJoules, {}}};
    const auto layout = checked(motion::motionLayout(volumes), "rotating contact layout");
    const auto base = checked(world::makeMatterView(points, 474, layout), "rotating contact material");
    std::array<motion::CornerVectors, 2> velocities{};
    for (std::size_t owner : {0, 1}) {
        const auto slip = world::scaleVector(upperSlip, owner == 0 ? -1 : 1);
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto rotation = world::computeCrossProduct(angularVelocity, volumes[owner].cornersMeters[corner]);
            velocities[owner][corner] = world::addVectors(slip, rotation);
        }
    }
    const auto start = checked(motion::storeMotion(*base->fields, 474, volumes, velocities, {}, layout),
                               "store common rotation and opposite slip");
    const auto stored = checked(motion::motionVelocities(*start->fields), "recover rotation and slip");
    for (std::size_t owner : {0, 1}) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            compare(stored.at(owner)[corner], velocities[owner][corner], rounding * 2,
                    "initial rotation and slip (m/s)");
        }
    }
    return start;
}

void checkMaterial(double massKilograms, double internalJoules, motion::MaterialProvider material,
                   std::string_view name, double pressurePascals, double axialSeconds, double shortSeconds) {
    const double acceleration = 20 * pressurePascals / (6 * massKilograms);
    const auto advance = [&](const world::MatterView& start, double seconds, std::string_view variant) {
        const auto& initial = *start->fields;
        const auto velocities = checked(motion::motionVelocities(initial), "initial rotating velocities");
        const auto trial = std::format("{} {} over {} s from revision {}", name, variant, seconds, initial.revision);
        const auto step = checked(motion::advanceMotion(start, initial.revision + 1, seconds, material), trial);
        checkContactBalance(start, step, seconds);
        // Acceleration allowance integrated over the chord, plus metre-scale roundoff. See motion-layers.md.
        const double tolerance = acceleration * seconds + rounding / seconds;
        for (std::size_t owner : {0, 1}) {
            for (std::size_t corner : {2, 0, 1}) {
                const auto before = initial.extents[owner].cornersMeters[corner];
                const auto after = step.matter->fields->extents[owner].cornersMeters[corner];
                compare(
                    (after.coordinateZ - before.coordinateZ) / seconds, velocities.at(owner)[corner].coordinateZ,
                    tolerance,
                    std::format("{} owner {} corner {} vertical displacement per second (m/s)", trial, owner, corner));
            }
        }
        return step.matter;
    };
    const auto axial = rotatingPair(massKilograms, internalJoules, {1, 0, 0}, {2, 0, 0});
    for (double seconds : {axialSeconds, axialSeconds / 2, axialSeconds / 4}) {
        advance(axial, seconds, "rotation about X");
    }
    const auto combined = rotatingPair(massKilograms, internalJoules, {1, 0, 1. / 1024}, {2, 0, 0});
    const auto middle = advance(combined, shortSeconds, "combined X and Z rotation");
    advance(middle, shortSeconds, "combined X and Z rotation");
    const auto diagonal = rotatingPair(massKilograms, internalJoules, {1, 1, 0}, {2, 2, 0});
    advance(diagonal, shortSeconds, "diagonal slip");
    advance(diagonal, shortSeconds / 4, "diagonal slip");
}
} // namespace

void checkRotatingContact() {
    checkMaterial(1, 1, recoverReferenceGas, "gas", 4, 0x1p-19, 0x1p-21);
    // The same fixed S04 inputs as the unit tetrahedron in PressureWork.cpp.
    checkMaterial(722.96618139221391, 2127681698.9937918, motion::recoverMotionMaterial, "S04", 27.246e9, 1.e-6 / 256,
                  0x1p-28);
}
} // namespace derivean::simulation::test::motionReference::layers
