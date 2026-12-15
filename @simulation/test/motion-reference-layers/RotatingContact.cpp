#include "LayerChecks.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "planet-motion-field/fn/StoreMotion.hpp"
#include "planet-motion-step/fn/PredictMiddle.hpp"
#include "planet-motion-step/fn/PressureKick.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/FirstMotionContact.hpp"
#include "planet-motion/fn/MotionLayout.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>

namespace derivean::simulation::test::motionReference::layers {
namespace {
using Velocity = Vector3Double (*)(Vector3Double, double);

Vector3Double axialRotation(Vector3Double position, double direction) {
    return {2 * direction, -position.coordinateZ, position.coordinateY};
}

world::MatterView rotatingPair(double massKilograms, std::array<double, 2> internalJoules, double offsetMeters,
                               Velocity velocity) {
    std::array volumes{world::MaterialVolume{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}}}},
                       world::MaterialVolume{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}}};
    for (auto& site : volumes[1].cornersMeters) {
        site.coordinateX += offsetMeters;
    }
    const std::vector<world::ComponentMass> composition{{thermodynamics::ironComponent, 0.3 * massKilograms},
                                                        {thermodynamics::forsteriteComponent, 0.7 * massKilograms}};
    const std::array points{world::MaterialPointInput{volumes[0], composition, internalJoules[0], {}},
                            world::MaterialPointInput{volumes[1], composition, internalJoules[1], {}}};
    const auto layout = checked(motion::motionLayout(volumes), "rotating contact layout");
    const auto base = checked(world::makeMatterView(points, 474, layout), "rotating contact material");
    std::array<motion::CornerVectors, 2> velocities{};
    for (std::size_t owner : {0, 1}) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            velocities[owner][corner] = velocity(volumes[owner].cornersMeters[corner], owner == 0 ? -1 : 1);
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
                const auto meanVelocity = world::scaleVector(world::subtractVectors(after, before), 1 / seconds);
                compare(meanVelocity, velocities.at(owner)[corner], tolerance,
                        std::format("{} owner {} corner {} mean velocity (m/s)", trial, owner, corner));
            }
        }
        return step.matter;
    };
    const std::array energies{internalJoules, internalJoules};
    const auto axial = rotatingPair(massKilograms, energies, 0, axialRotation);
    for (double seconds : {axialSeconds, axialSeconds / 2, axialSeconds / 4}) {
        advance(axial, seconds, "rotation about X");
    }
    const auto combined = rotatingPair(massKilograms, energies, 0, [](Vector3Double position, double direction) {
        return Vector3Double{2 * direction - position.coordinateY / 1024,
                             position.coordinateX / 1024 - position.coordinateZ, position.coordinateY};
    });
    const auto middle = advance(combined, shortSeconds, "combined X and Z rotation");
    advance(middle, shortSeconds, "combined X and Z rotation");
    const auto diagonal = rotatingPair(massKilograms, energies, 0, [](Vector3Double position, double direction) {
        return Vector3Double{2 * direction + position.coordinateZ, 2 * direction - position.coordinateZ,
                             position.coordinateY - position.coordinateX};
    });
    for (double seconds : {shortSeconds, shortSeconds / 2, shortSeconds / 4}) {
        advance(diagonal, seconds, "diagonal slip");
    }
}

void checkDrift(const world::MatterView& start, double seconds, std::string_view name) {
    const auto initial = checked(motion::evaluateStage(start, recoverReferenceGas, {}), name);
    const auto predictor = checked(motion::predictorVolumes(initial, seconds / 2, {}), name);
    const auto contact = checked(motion::firstMotionContact(start, predictor, initial.mesh.components), name);
    require(!contact, std::format("{} unexpected impact before the midpoint over {} s", name, seconds));
    const auto middle = checked(motion::predictMiddle(initial, 475, seconds, predictor, recoverReferenceGas, {}), name);
    std::array<motion::CornerVectors, 2> finalVelocities{}, drift{};
    std::array<motion::MotionWork, 2> work{};
    if (const auto kick = motion::pressureKick(initial, middle, seconds, finalVelocities, drift, work, {}); !kick) {
        throw std::runtime_error(std::format("{} pressure step over {} s: {}", name, seconds, kick.error().reason));
    }

    // One-kilogram unit tetrahedra. The free pressure scale includes the larger of the two gas energies.
    const auto& energies = start->fields->internalEnergyJoules;
    const double acceleration = 20 * (4 * std::max(energies[0], energies[1])) / 6;
    const auto velocities = checked(motion::motionVelocities(*start->fields), name);
    for (std::size_t owner : {0, 1}) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            compare(drift[owner][corner], velocities.at(owner)[corner], 3 * acceleration * seconds + rounding * 8,
                    std::format("{} over {} s, owner {} corner {} mean velocity (m/s)", name, seconds, owner, corner));
        }
    }
}

void checkAsymmetricDrifts() {
    checkDrift(rotatingPair(1, {1, 2}, 0, axialRotation), 0x1p-19, "unequal gas pressure");
    const auto tilted = rotatingPair(1, {1, 1}, 0.2, [](Vector3Double position, double direction) {
        return Vector3Double{2 * direction + position.coordinateZ, -position.coordinateZ,
                             position.coordinateY - position.coordinateX};
    });
    checkDrift(tilted, 0x1p-19, "shifted tilt along slip");
    const auto oblique = rotatingPair(1, {1, 1}, 0.2, [](Vector3Double position, double direction) {
        return Vector3Double{2 * direction, direction, position.coordinateY};
    });
    checkDrift(oblique, 0x1p-21, "shifted oblique slip");
}
} // namespace

void checkRotatingContact() {
    checkMaterial(1, 1, recoverReferenceGas, "gas", 4, 0x1p-19, 0x1p-21);
    // The same fixed S04 inputs as the unit tetrahedron in PressureWork.cpp.
    checkMaterial(722.96618139221391, 2127681698.9937918, motion::recoverMotionMaterial, "S04", 27.246e9, 1.e-6 / 256,
                  0x1p-28);
    checkAsymmetricDrifts();
}
} // namespace derivean::simulation::test::motionReference::layers
