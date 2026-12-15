#include "LayerChecks.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "planet-motion-field/fn/StoreMotion.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/MotionLayout.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"

namespace derivean::simulation::test::motionReference::layers {
namespace {
world::MatterView rotatingPair(double massKilograms, double internalJoules) {
    constexpr std::array volumes{world::MaterialVolume{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}}}},
                                 world::MaterialVolume{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}}};
    const std::vector<world::ComponentMass> composition{{thermodynamics::ironComponent, 0.3 * massKilograms},
                                                        {thermodynamics::forsteriteComponent, 0.7 * massKilograms}};
    const std::array points{world::MaterialPointInput{volumes[0], composition, internalJoules, {}},
                            world::MaterialPointInput{volumes[1], composition, internalJoules, {}}};
    const auto layout = checked(motion::motionLayout(volumes), "rotating contact layout");
    const auto base = checked(world::makeMatterView(points, 474, layout), "rotating contact material");
    const std::array velocities{motion::CornerVectors{{{-2, 0, 0}, {-2, 0, 0}, {-2, 0, 1}, {-2, 1, 0}}},
                                motion::CornerVectors{{{2, 0, 0}, {2, 0, 0}, {2, 0, 1}, {2, -1, 0}}}};
    return checked(motion::storeMotion(*base->fields, 474, volumes, velocities, {}, layout),
                   "store common rotation and opposite slip");
}

void checkRotation(const world::MatterView& start, motion::MaterialProvider material, std::string_view name,
                   double pressurePascals, double firstSeconds) {
    const auto& initial = *start->fields;
    const auto velocities = checked(motion::motionVelocities(initial), "initial rotating velocities");
    for (std::size_t owner : {0, 1}) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto position = initial.extents[owner].cornersMeters[corner];
            compare(velocities.at(owner)[corner], {owner == 0 ? -2. : 2., -position.coordinateZ, position.coordinateY},
                    rounding * 2, "initial rotation and slip (m/s)");
        }
    }
    const double mass = world::pointProperties(initial, 0).massKilograms;
    const double acceleration = 20 * pressurePascals / (6 * mass);
    for (double seconds : {firstSeconds, firstSeconds / 2, firstSeconds / 4}) {
        const auto trial = std::format("{} rotation about X at 1 rad/s with slip at ±2 m/s over {} s", name, seconds);
        const auto step = checked(motion::advanceMotion(start, 475, seconds, material), trial);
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
    }
}
} // namespace

void checkRotatingContact() {
    checkRotation(rotatingPair(1, 1), recoverReferenceGas, "gas", 4, 0x1p-19);
    // The same fixed S04 inputs as the unit tetrahedron in PressureWork.cpp.
    checkRotation(rotatingPair(722.96618139221391, 2127681698.9937918), motion::recoverMotionMaterial, "S04", 27.246e9,
                  1.e-6 / 256);
}
} // namespace derivean::simulation::test::motionReference::layers
