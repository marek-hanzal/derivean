#include "LayerChecks.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "planet-motion-step/fn/PredictMiddle.hpp"
#include "planet-motion-step/fn/PressureKick.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/FirstMotionContact.hpp"
#include <algorithm>

namespace derivean::simulation::test::motionReference::layers {
namespace {
using Velocity = Vector3Double (*)(Vector3Double, double);
// The same fixed S04 inputs as the unit tetrahedron in PressureWork.cpp.
constexpr double mixtureMassKilograms = 722.96618139221391;
constexpr double mixtureEnergyJoules = 2127681698.9937918;
constexpr double mixturePressurePascals = 27.246e9;

Vector3Double axialRotation(Vector3Double position, double direction) {
    return {2 * direction, -position.coordinateZ, position.coordinateY};
}

world::MatterView rotatingPair(double massKilograms, std::array<double, 2> internalJoules, double offsetMeters,
                               Velocity velocity, Vector3Double translationMeters = {}, double slope = 0) {
    std::array volumes{world::MaterialVolume{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}}}},
                       world::MaterialVolume{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}}};
    for (auto& site : volumes[1].cornersMeters) {
        site.coordinateX += offsetMeters;
    }
    std::array<motion::CornerVectors, 2> velocities{};
    for (std::size_t owner : {0, 1}) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            auto& site = volumes[owner].cornersMeters[corner];
            site.coordinateZ += slope * site.coordinateY;
            velocities[owner][corner] = velocity(site, owner == 0 ? -1 : 1);
            site = world::addVectors(site, translationMeters);
        }
    }
    return storeRotatingPair(volumes, velocities, massKilograms, internalJoules);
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

void checkChord(const world::MatterView& start, const motion::MotionResult& step, double seconds, double acceleration,
                std::string_view trial) {
    const auto& initial = *start->fields;
    const auto velocities = checked(motion::motionVelocities(initial), "initial rotating velocities");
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
    const auto& balance = step.report.balance;
    require(std::abs(balance.energyResidualJoules) <=
                motion::MotionLimits{}.maximumRelativeError * balance.energyExchangeJoules,
            std::format("{} total energy residual {} J over exchange {} J", trial, balance.energyResidualJoules,
                        balance.energyExchangeJoules));
}

// Only the specific rejection chain documented in motion-balance.md, "Diagonal gas slip", is admissible.
void checkGasResolution(const world::MatterView& start, double acceleration) {
    constexpr double seconds = 0x1p-23;
    const auto original = *start->fields;
    const auto velocities = checked(motion::motionVelocities(original), "initial diagonal gas velocities");
    const auto requireOriginal = [&] {
        const auto& fields = *start->fields;
        require(fields.revision == original.revision && fields.components == original.components &&
                    fields.componentOffsets == original.componentOffsets &&
                    fields.momentumKilogramMetersPerSecond == original.momentumKilogramMetersPerSecond &&
                    fields.internalEnergyJoules == original.internalEnergyJoules &&
                    std::ranges::equal(fields.extents, original.extents, {}, &world::MaterialVolume::cornersMeters,
                                       &world::MaterialVolume::cornersMeters) &&
                    std::ranges::equal(fields.fieldGradientRanges, original.fieldGradientRanges,
                                       [](const auto& left, const auto& right) {
                                           return left.point == right.point && left.offset == right.offset &&
                                                  left.count == right.count;
                                       }) &&
                    std::ranges::equal(fields.fieldGradients, original.fieldGradients,
                                       [](const auto& left, const auto& right) {
                                           return left.quantity == right.quantity &&
                                                  left.component == right.component &&
                                                  left.derivativePerMeter == right.derivativePerMeter;
                                       }) &&
                    checked(motion::motionVelocities(fields), "diagonal gas after rejection") == velocities,
                "rejected diagonal gas step changed the initial state");
    };
    checkDrift(start, seconds, "diagonal gas before storage");
    const auto result = motion::advanceMotion(start, 475, seconds, recoverReferenceGas);
    if (result) {
        checkChord(start, *result, seconds, acceleration, "diagonal gas at 2^-23 s");
        return;
    }
    requireOriginal();
    const auto& error = result.error();
    require(error.coordinateLimit && !error.retrySeconds && !error.materialLimit && error.point == 0 &&
                error.elapsedSeconds == seconds / 2 + 0x1p-35 && error.reason.starts_with("Pressure work ") &&
                error.reason.contains("below coordinate resolution"),
            std::format("unexpected diagonal gas rejection at {} s, point {}: {}", error.elapsedSeconds,
                        error.point ? std::to_string(*error.point) : "unknown", error.reason));
    const auto trial = motion::advanceMotion(start, 475, seconds, recoverReferenceGas, {}, {.maximumSubsteps = 1});
    require(!trial && trial.error().elapsedSeconds == seconds && trial.error().retrySeconds == seconds / 2 &&
                !trial.error().coordinateLimit && !trial.error().materialLimit &&
                trial.error().reason.starts_with("kinetic energy plus pressure work minus gravity work residual"),
            trial ? "expected kinetic rejection of the 2^-23 s diagonal gas trial" : trial.error().reason);
    requireOriginal();
}

void checkMaterial(double massKilograms, double internalJoules, motion::MaterialProvider material,
                   std::string_view name, double pressurePascals, double axialSeconds, double shortSeconds) {
    const double acceleration = 20 * pressurePascals / (6 * massKilograms);
    const auto advance = [&](const world::MatterView& start, double seconds, std::string_view variant) {
        const auto& initial = *start->fields;
        const auto trial = std::format("{} {} over {} s from revision {}", name, variant, seconds, initial.revision);
        const auto step = checked(motion::advanceMotion(start, initial.revision + 1, seconds, material), trial);
        checkChord(start, step, seconds, acceleration, trial);
        return step.matter;
    };
    const std::array energies{internalJoules, internalJoules};
    const auto axial = rotatingPair(massKilograms, energies, 0, axialRotation);
    for (double seconds : {axialSeconds, axialSeconds / 2, axialSeconds / 4}) {
        advance(axial, seconds, "rotation about X");
    }
    const auto combinedVelocity = [](Vector3Double position, double direction) {
        return Vector3Double{2 * direction - position.coordinateY / 1024,
                             position.coordinateX / 1024 - position.coordinateZ, position.coordinateY};
    };
    const auto combined = rotatingPair(massKilograms, energies, 0, combinedVelocity);
    const auto middle = advance(combined, shortSeconds, "combined X and Z rotation");
    advance(middle, shortSeconds, "combined X and Z rotation");
    const auto diagonalVelocity = [](Vector3Double position, double direction) {
        return Vector3Double{2 * direction + position.coordinateZ, 2 * direction - position.coordinateZ,
                             position.coordinateY - position.coordinateX};
    };
    const auto diagonal = rotatingPair(massKilograms, energies, 0, diagonalVelocity);
    for (double seconds : {shortSeconds, shortSeconds / 2}) {
        const auto next = advance(diagonal, seconds, "diagonal slip");
        if (material == recoverReferenceGas) {
            advance(next, seconds, "continued diagonal slip");
        }
    }
    if (material == recoverReferenceGas) {
        checkGasResolution(diagonal, acceleration);
        const auto inclined = rotatingPair(massKilograms, energies, 0, combinedVelocity, {}, -shortSeconds);
        constexpr auto trial = "combined gas rotation ending horizontal at 2^-21 s";
        const auto step =
            checked(motion::advanceMotion(inclined, 475, shortSeconds, material, {}, {.maximumSubsteps = 1}), trial);
        checkChord(inclined, step, shortSeconds, acceleration, trial);
        checkTriangularSupport(step.matter, trial);
        for (const auto& volume : step.matter->fields->extents) {
            for (std::size_t corner : {1, 2}) {
                compare(volume.cornersMeters[corner].coordinateZ, volume.cornersMeters[0].coordinateZ, rounding,
                        "horizontal gas edge height difference (m)");
            }
        }
    } else {
        advance(diagonal, shortSeconds / 4, "diagonal slip");
        const auto translated = rotatingPair(massKilograms, energies, 0, diagonalVelocity, {10, 0, 0});
        const auto result = advance(translated, shortSeconds, "diagonal slip translated 10 m along X");
        checkTriangularSupport(result, "S04 diagonal slip at X = 10 m over 2^-28 s");
        const auto shifted = rotatingPair(massKilograms, energies, 0, diagonalVelocity, {1, 1, 1});
        constexpr auto trial = "diagonal slip translated by (1, 1, 1) m";
        advance(shifted, 0x1p-29, trial);
        const auto halfway = advance(shifted, 0x1p-30, trial);
        advance(halfway, 0x1p-30, trial);
    }
}

void checkShiftedMixture(Velocity velocity, std::string_view name) {
    constexpr double seconds = 2.e-8;
    constexpr double freeSpeed = seconds * 20 * mixturePressurePascals / (6 * mixtureMassKilograms);
    constexpr double tolerance = 0.001 * freeSpeed;
    const auto start = rotatingPair(mixtureMassKilograms, {mixtureEnergyJoules, mixtureEnergyJoules}, 0.2, velocity);
    const auto step =
        checked(motion::advanceMotion(start, 475, seconds), std::format("S04 {} over {} s", name, seconds));
    checkContactBalance(start, step, seconds);
    const auto initial = checked(motion::motionVelocities(*start->fields), name);
    const auto drift = [&](std::size_t owner, std::size_t corner) {
        const auto first = start->fields->extents[owner].cornersMeters[corner];
        const auto last = step.matter->fields->extents[owner].cornersMeters[corner];
        return world::scaleVector(world::subtractVectors(last, first), 1 / seconds);
    };
    for (std::size_t corner : {0, 1, 2}) {
        // Equal horizontal pressure accelerations at corresponding corners cancel in the difference.
        const auto slip = world::subtractVectors(drift(1, corner), drift(0, corner));
        const auto expected = world::subtractVectors(initial[1][corner], initial[0][corner]);
        const auto quantity = std::format("S04 {} at 20 ns, corner {} relative drift (m/s)", name, corner);
        compare(slip.coordinateX, expected.coordinateX, tolerance, quantity + " X");
        compare(slip.coordinateY, expected.coordinateY, tolerance, quantity + " Y");
    }
    for (std::size_t owner : {0, 1}) {
        // The three active rows give an edge acceleration difference of -10 A/23. See motion-layers.md.
        const double difference = initial[owner][1].coordinateZ - initial[owner][0].coordinateZ;
        compare(drift(owner, 1).coordinateZ - drift(owner, 0).coordinateZ, difference - 5 * freeSpeed / 23, tolerance,
                std::format("S04 {} at 20 ns, owner {} edge 0-1 vertical drift difference (m/s)", name, owner));
    }
}

void checkAsymmetricDrifts() {
    checkDrift(rotatingPair(1, {1, 2}, 0, axialRotation), 0x1p-19, "unequal gas pressure");
    const auto tilted = [](Vector3Double position, double direction) {
        return Vector3Double{2 * direction + position.coordinateZ, -position.coordinateZ,
                             position.coordinateY - position.coordinateX};
    };
    const auto oblique = [](Vector3Double position, double direction) {
        return Vector3Double{2 * direction, direction, position.coordinateY};
    };
    checkDrift(rotatingPair(1, {1, 1}, 0.2, tilted), 0x1p-19, "shifted tilt along slip");
    checkDrift(rotatingPair(1, {1, 1}, 0.2, oblique), 0x1p-21, "shifted oblique slip");
    checkShiftedMixture(tilted, "shifted tilt along slip");
    checkShiftedMixture(oblique, "shifted oblique slip");
}
} // namespace

void checkRotatingContact() {
    checkMaterial(1, 1, recoverReferenceGas, "gas", 4, 0x1p-19, 0x1p-21);
    checkMaterial(mixtureMassKilograms, mixtureEnergyJoules, motion::recoverMotionMaterial, "S04",
                  mixturePressurePascals, 1.e-6 / 256, 0x1p-28);
    checkAsymmetricDrifts();
    checkSlidingChords();
}
} // namespace derivean::simulation::test::motionReference::layers
