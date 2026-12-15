#include "LayerChecks.hpp"
#include "motion-contact/fn/SlidingSurfaces.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "moving-contact/fn/SweptContact.hpp"
#include "planet-motion-field/fn/StoreMotion.hpp"
#include "planet-motion-stage/fn/EvaluateStage.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/MotionLayout.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
#include <vector>

namespace derivean::simulation::test::motionReference::layers {
world::MatterView storeRotatingPair(const std::array<world::MaterialVolume, 2>& volumes,
                                    const std::array<motion::CornerVectors, 2>& velocities, double massKilograms,
                                    std::array<double, 2> internalJoules) {
    const std::vector<world::ComponentMass> composition{{thermodynamics::ironComponent, 0.3 * massKilograms},
                                                        {thermodynamics::forsteriteComponent, 0.7 * massKilograms}};
    const std::array points{world::MaterialPointInput{volumes[0], composition, internalJoules[0], {}},
                            world::MaterialPointInput{volumes[1], composition, internalJoules[1], {}}};
    const auto layout = checked(motion::motionLayout(volumes), "rotating contact layout");
    const auto base = checked(world::makeMatterView(points, 474, layout), "rotating contact material");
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

void checkTriangularSupport(const world::MatterView& view, std::string_view name) {
    const auto& volumes = view->fields->extents;
    const auto support = world::moving::touchingFeature(volumes[0], volumes[1]);
    const auto sites = support ? support->polygonMeters.size() : 0;
    require(sites == 3, std::format("{} stored {} support sites, expected 3", name, sites));
}

namespace {
using Pair = std::array<world::MaterialVolume, 2>;

world::MatterView gasPair(const Pair& volumes, auto velocity) {
    std::array<motion::CornerVectors, 2> velocities{};
    for (std::size_t owner : {0, 1}) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            velocities[owner][corner] = velocity(volumes[owner].cornersMeters[corner], owner == 0 ? -1. : 1.);
        }
    }
    return storeRotatingPair(volumes, velocities, 1, {1, 1});
}

motion::MotionResult gasChord(const Pair& volumes, double seconds, std::string_view name, auto velocity) {
    const auto start = gasPair(volumes, velocity);
    auto step =
        checked(motion::advanceMotion(start, 475, seconds, recoverReferenceGas, {}, {.maximumSubsteps = 1}), name);
    require(step.report.substeps == 1, std::format("{} expected one straight chord", name));
    checkContactBalance(start, step, seconds);
    return step;
}

// The signed volumes relative to the moving lower face are cubic in the time fraction.
// Positive partial sums of their coefficients certify separation over the entire chord.
void checkOpening(const Pair& start, const std::vector<world::MaterialVolume>& end, std::string_view name) {
    require(world::moving::preservesOrientation(start[0], end[0]), std::format("{} inverted lower body", name));
    const auto relative = [](const auto& positions, std::size_t owner, std::size_t corner) {
        return world::subtractVectors(positions[owner].cornersMeters[corner], positions[0].cornersMeters[0]);
    };
    const auto change = [&](std::size_t owner, std::size_t corner) {
        return world::subtractVectors(relative(end, owner, corner), relative(start, owner, corner));
    };
    const auto first = change(0, 1);
    const auto second = change(0, 2);
    const Vector3Double linear{-first.coordinateZ, -second.coordinateZ, first.coordinateX + second.coordinateY};
    const auto quadratic = world::computeCrossProduct(first, second);
    for (std::size_t corner = 0; corner < 4; ++corner) {
        const auto offset = relative(start, 1, corner);
        const auto displacement = change(1, corner);
        const double throughLinear =
            offset.coordinateZ + displacement.coordinateZ + world::computeDotProduct(linear, offset);
        const double throughQuadratic = throughLinear + world::computeDotProduct(linear, displacement) +
                                        world::computeDotProduct(quadratic, offset);
        const double final = throughQuadratic + world::computeDotProduct(quadratic, displacement);
        const double minimum = std::min({throughLinear, throughQuadratic, final});
        require(minimum > rounding, std::format("{} corner {} minimum determinant sum {} m^3, expected above {} m^3",
                                                name, corner, minimum, rounding));
    }
}

void checkRelease(bool spin) {
    constexpr double seconds = 0x1p-12;
    const double tip = spin ? 0.5625 : 0.625;
    const double offset = (spin ? 0.875 : 0.375) - seconds / 4;
    Pair volumes{world::MaterialVolume{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}}}},
                 world::MaterialVolume{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {tip, tip, 1}}}}};
    for (auto& site : volumes[1].cornersMeters) {
        site.coordinateX += offset;
        if (!spin) {
            site.coordinateY += offset;
        }
    }
    const auto name = spin ? "combined rotation release at 2^-12 s" : "diagonal tilt release at 2^-12 s";
    const auto step = gasChord(volumes, seconds, name, [spin](Vector3Double position, double direction) {
        const auto [coordinateX, coordinateY, coordinateZ] = position;
        const double extension = direction < 0 ? 8 * coordinateZ : 0;
        return spin ? Vector3Double{2 * direction - coordinateY / 1024, coordinateX / 1024 - coordinateZ,
                                    coordinateY + extension}
                    : Vector3Double{2 * direction + coordinateZ, 2 * direction - coordinateZ,
                                    coordinateY - coordinateX + extension};
    });
    for (std::size_t owner : {0, 1}) {
        compare(step.report.work.at(owner).pressureImpulseKilogramMetersPerSecond, {}, 0,
                std::format("{} owner {} residual pressure impulse (N s)", name, owner));
    }
    checkOpening(volumes, step.matter->fields->extents, name);
}

constexpr double contactHeightMeters = 1'000'000;

Vector3Double tiltedRate(Vector3Double position, double direction, double apexSpeed, double tiltRate) {
    const auto [coordinateX, coordinateY, coordinateZ] = position;
    const double vertical = coordinateZ == contactHeightMeters
                                ? (coordinateX - (1. / 3 + 0.125)) * tiltRate + coordinateY / 8
                                : direction * apexSpeed;
    return {2 * direction + 2048 * coordinateX, -(coordinateZ - contactHeightMeters) / 8, vertical};
}

void checkApexDrift(Pair volumes, double seconds, double apexSpeed, double tiltRate, bool reversed) {
    if (reversed) {
        std::swap(volumes[0], volumes[1]);
    }
    const auto name =
        std::format("apex speed {} m/s, tilt {} /s, {} s, reversed {}", apexSpeed, tiltRate, seconds, reversed);
    const auto start = gasPair(volumes, [=](Vector3Double position, double direction) {
        return tiltedRate(position, reversed ? -direction : direction, apexSpeed, tiltRate);
    });
    const auto initialStage = checked(motion::evaluateStage(start, recoverReferenceGas, {}), name);
    const auto& velocities = initialStage.mesh.velocities;
    const auto surfaces = checked(motion::slidingSurfaces(initialStage, {}, seconds), name);
    require(surfaces.size() == 1 && surfaces.front().transportInitialReaction,
            name + " projected away the gradient of normal speed along slip");
    const auto step = checked(motion::advanceMotion(start, 475, seconds, recoverReferenceGas), name);
    require(step.report.substeps == 1, name + " expected one straight chord");
    Vector3Double storageFirstMoment{}, storageAngularMomentum{};
    // The asymmetric gas allowance in motion-layers.md, plus position rounding on the metre-scale axes.
    const double limit = 3 * (40. / 3) * seconds + rounding / seconds;
    for (std::size_t owner : {0, 1}) {
        Vector3Double velocitySum{};
        for (const auto& velocity : velocities[owner]) {
            velocitySum = world::addVectors(velocitySum, velocity);
        }
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto displacement = world::subtractVectors(step.matter->fields->extents[owner].cornersMeters[corner],
                                                             volumes[owner].cornersMeters[corner]);
            const auto initial = velocities[owner][corner];
            const auto site = std::format("{} owner {} corner {}", name, owner, corner);
            compare(displacement.coordinateX / seconds, initial.coordinateX, limit, site + " X drift (m/s)");
            compare(displacement.coordinateY / seconds, initial.coordinateY, limit, site + " Y drift (m/s)");
            // Predict the signed storage error from the input rates alone. Both owners have mass 1 kg.
            const double height = volumes[owner].cornersMeters[corner].coordinateZ;
            const double distance = seconds * initial.coordinateZ;
            const double stored = (height + distance) - height;
            compare(displacement.coordinateZ, stored, 0, site + " Z displacement (m)");
            const Vector3Double error{0, 0, stored - distance};
            const auto cornerMomentum = world::scaleVector(world::addVectors(velocitySum, initial), 1. / 20);
            storageFirstMoment = world::addVectors(storageFirstMoment, world::scaleVector(error, 0.25));
            storageAngularMomentum =
                world::addVectors(storageAngularMomentum, world::computeCrossProduct(error, cornerMomentum));
        }
    }
    checkContactBalance(start, step, seconds, storageFirstMoment, storageAngularMomentum);
}

void checkOppositeCorners() {
    constexpr Pair volumes{world::MaterialVolume{{{{0, 0, contactHeightMeters},
                                                   {1, 0, contactHeightMeters},
                                                   {0, 1, contactHeightMeters},
                                                   {0, 0, contactHeightMeters - 1}}}},
                           world::MaterialVolume{{{{0.25, 0, contactHeightMeters},
                                                   {1.25, 0, contactHeightMeters},
                                                   {0.25, 1, contactHeightMeters},
                                                   {0.25, 0, contactHeightMeters + 1}}}}};
    for (bool reversed : {false, true}) {
        checkApexDrift(volumes, 0x1p-28, 7. / 512, 0.0125, reversed);
        checkApexDrift(volumes, 0x1p-28, 9. / 512, 0x1p-18, reversed);
        checkApexDrift(volumes, 0x1p-28, 9. / 512, 0.0125, reversed);
        checkApexDrift(volumes, 0x1p-31, 7. / 512, 0.0125, reversed);
    }
}

void checkMovingSpin() {
    constexpr double seconds = 0x1p-21;
    constexpr Pair volumes{world::MaterialVolume{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}}}},
                           world::MaterialVolume{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}}};
    const auto run = [&](double speed) {
        return gasChord(volumes, seconds, std::format("spin and tilt at {} m/s", speed),
                        [speed](Vector3Double position, double direction) {
                            return Vector3Double{speed + 2 * direction - position.coordinateY,
                                                 position.coordinateX - position.coordinateZ, position.coordinateY};
                        })
            .matter;
    };
    constexpr Vector3Double translation{100, 0, 0};
    const auto reference = run(0);
    const auto moving = run(translation.coordinateX);
    const auto referenceRates = checked(motion::motionVelocities(*reference->fields), "reference spin velocities");
    const auto movingRates = checked(motion::motionVelocities(*moving->fields), "translated spin velocities");
    for (std::size_t owner : {0, 1}) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const auto displacement = world::subtractVectors(moving->fields->extents[owner].cornersMeters[corner],
                                                             reference->fields->extents[owner].cornersMeters[corner]);
            const auto name = std::format("spin and tilt at 100 m/s over 2^-21 s, owner {} corner {}", owner, corner);
            compare(world::scaleVector(displacement, 1 / seconds), translation, rounding / seconds,
                    name + " mean velocity change (m/s)");
            compare(world::subtractVectors(movingRates.at(owner)[corner], referenceRates.at(owner)[corner]),
                    translation, rounding * 128, name + " final velocity change (m/s)");
        }
    }
}

void checkSlantedSlip() {
    constexpr Pair volumes{world::MaterialVolume{{{{10, 10, 0}, {12, 11, 0}, {10, 11, 0}, {10, 10, -1}}}},
                           world::MaterialVolume{{{{10, 10, 0}, {12, 11, 0}, {10, 11, 0}, {10, 10, 1}}}}};
    const auto step =
        gasChord(volumes, 0x1p-20, "slanted slip at 2^-20 s", [](Vector3Double position, double direction) {
            const auto [coordinateX, coordinateY, coordinateZ] = position;
            const double speed = direction * (2 + 0x1p-28);
            return Vector3Double{speed + coordinateZ, speed / 2 - 2 * coordinateZ,
                                 2 * (coordinateY - 10) - (coordinateX - 10)};
        });
    checkTriangularSupport(step.matter, "slanted slip at 2^-20 s");
}
} // namespace

void checkSlidingChords() {
    checkRelease(true);
    checkRelease(false);
    checkSlantedSlip();
    checkMovingSpin();
    checkOppositeCorners();
}
} // namespace derivean::simulation::test::motionReference::layers
