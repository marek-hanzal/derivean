#include "LayerChecks.hpp"
#include "motion-reference/ReferenceGas.hpp"
#include "planet-motion/fn/AdvanceMotion.hpp"
#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include "planet-motion/fn/MotionLayout.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"

namespace derivean::simulation::test::motionReference::layers {
namespace {
constexpr world::MaterialVolume lower{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, -1}}}};
constexpr world::MaterialVolume upper{{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}};

constexpr world::MaterialVolume partial{{{{0, 0, 0}, {0.5, 0, 0}, {0, 0.5, 0}, {0, 0, 1}}}};
constexpr world::MaterialVolume vertex{{{{0, 0, 0}, {1, 0, 0.25}, {0, 1, 0.25}, {0, 0, 1}}}};

// Unit masses. The vertical component of M^-1 F at a corner is 20 F_i - 4 sum(F_j).
double freeGravity(const std::array<Vector3Double, 4>& loads, std::size_t corner) {
    double total = 0;
    for (const auto& force : loads) {
        total += force.coordinateZ;
    }
    return 20 * loads[corner].coordinateZ - 4 * total;
}

void checkRestingLoad(const world::MatterView& start, bool partialFace) {
    const auto initial = checked(motion::advanceMotion(start, 474, 0, recoverReferenceGas), "derive resting gas load");
    const auto gravity = checked(motion::evaluateMotionGravity(start->fields), "initial resting gravity");
    const auto& bottom = gravity.cornerForcesNewtons.at(0);
    const auto& top = gravity.cornerForcesNewtons.at(1);
    const double tip = freeGravity(bottom, 0) - freeGravity(top, 0);
    double force = 5.0 / 6 + tip / 32;
    if (partialFace) {
        // The inverse of the three-site mobility matrix has column sums (1/40, 1/20, 1/20) kg.
        force = 4.0 / 3 + tip / 40;
        for (std::size_t corner : {1, 2}) {
            const double lowerSite = (freeGravity(bottom, 0) + freeGravity(bottom, corner)) / 2;
            force += (lowerSite - freeGravity(top, corner)) / 20;
        }
    }
    compare(initial.report.acceleration.at(0).pressureMetersPerSecondSquared.coordinateZ, -force, rounding * 4,
            "lower gas reaction at rest (N)");
    compare(initial.report.acceleration.at(1).pressureMetersPerSecondSquared.coordinateZ, force, rounding * 4,
            "upper gas reaction at rest (N)");
}

void checkMirrorLoad(const world::MatterView& start, motion::MaterialProvider material, double mass) {
    const auto initial = checked(motion::advanceMotion(start, 474, 0, material), "derive initial sliding acceleration");
    const auto gravity = checked(motion::evaluateMotionGravity(start->fields), "initial apex gravity");
    for (std::size_t owner : {0, 1}) {
        // The three coplanar corners have zero normal acceleration. The apex carries m/10.
        const auto& acceleration = initial.report.acceleration.at(owner);
        const double pressure = initial.material.at(owner).pressurePascals;
        const double apexLoad =
            (owner == 0 ? -1 : 1) * pressure / 6 + gravity.cornerForcesNewtons.at(owner)[3].coordinateZ;
        const double force = mass * (acceleration.pressureMetersPerSecondSquared.coordinateZ +
                                     acceleration.gravityMetersPerSecondSquared.coordinateZ);
        compare(force, 2.5 * apexLoad, rounding * pressure, "mirror normal resultant including gravity (N)");
    }
}

void pressurizedContact(const world::MaterialVolume& top, double tangent, double mass, double internalJoules,
                        double seconds, motion::MaterialProvider material, std::string_view name,
                        Vector3Double translationMeters = {}) {
    const std::vector<world::ComponentMass> composition{{thermodynamics::ironComponent, 0.3 * mass},
                                                        {thermodynamics::forsteriteComponent, 0.7 * mass}};
    std::array pair{world::MaterialPointInput{lower, composition, internalJoules, {-tangent * mass, 0, 0}},
                    world::MaterialPointInput{top, composition, internalJoules, {tangent * mass, 0, 0}}};
    for (auto& owner : pair) {
        for (auto& site : owner.extent.cornersMeters) {
            site = world::addVectors(site, translationMeters);
        }
    }
    const auto layout = checked(motion::motionLayout(std::array{pair[0].extent, pair[1].extent}), "contact layout");
    const auto start = checked(world::makeMatterView(pair, 474, layout), "store pressurized contact");
    if (top.cornersMeters == upper.cornersMeters) {
        checkMirrorLoad(start, material, mass);
    } else if (tangent == 0) {
        checkRestingLoad(start, top.cornersMeters == partial.cornersMeters);
    }
    const auto step = checked(motion::advanceMotion(start, 475, seconds, material),
                              std::format("{} at opposing tangential speeds {} m/s for {} s", name, tangent, seconds));
    try {
        checkContactBalance(start, step, seconds);
    } catch (const std::runtime_error& error) {
        throw std::runtime_error(
            std::format("{} at opposing tangential speeds {} m/s, {}", name, tangent, error.what()));
    }
    const auto first = step.report.work.at(0).pressureImpulseKilogramMetersPerSecond;
    const auto second = step.report.work.at(1).pressureImpulseKilogramMetersPerSecond;
    require(first.coordinateZ < 0 && second.coordinateZ > 0,
            std::format("{} missing pressure response, impulses {} and {} N s", name, first.coordinateZ,
                        second.coordinateZ));
    compare(world::addVectors(first, second), {}, rounding * world::computeVectorLength(first),
            "contact impulse sum (N s)");
    if (tangent > 0) {
        const auto& fields = *step.matter->fields;
        const double bottomSpeed = world::pointProperties(fields, 0).velocityMetersPerSecond.coordinateX;
        const double topSpeed = world::pointProperties(fields, 1).velocityMetersPerSecond.coordinateX;
        require(bottomSpeed < 0 && topSpeed > 0,
                std::format("{} lost tangential slip, measured {} and {} m/s", name, bottomSpeed, topSpeed));
        require(fields.extents[0].cornersMeters[0].coordinateX < fields.extents[1].cornersMeters[0].coordinateX,
                "sliding face pinned across the interface");
    }
}
} // namespace

void checkSlidingContact() {
    using namespace thermodynamics;
    const std::array laws{ironLaw(), forsteriteLaw()};
    const std::array components{world::ComponentMass{ironComponent, 0.3},
                                world::ComponentMass{forsteriteComponent, 0.7}};
    const auto mixture = evaluateAtPressureAndTemperature(components, laws, 27.246e9, 3500);
    if (!mixture) {
        throw std::runtime_error(std::format("S04 setup at 27.246 GPa and 3500 K failed: {}", mixture.error().reason));
    }
    const double mass = mixture->densityKilogramsPerCubicMeter / 6;
    constexpr double seconds = 1.0 / 8192;
    for (double tangent : {0., 2.}) {
        pressurizedContact(upper, tangent, 1, 1, seconds, recoverReferenceGas, "gas face");
        pressurizedContact(upper, tangent, mass, mass * mixture->internalEnergyJoules, 1.e-6,
                           motion::recoverMotionMaterial, "S04 face");
    }
    constexpr Vector3Double translationMeters{2, 2, 2};
    pressurizedContact(upper, 2, 1, 1, seconds, recoverReferenceGas, "translated gas face", translationMeters);
    pressurizedContact(upper, 2, mass, mass * mixture->internalEnergyJoules, 1.e-6, motion::recoverMotionMaterial,
                       "translated S04 face", translationMeters);
    // A shifted overlap can have a separating site with no reaction.
    for (double offsetMeters : {0.2, 0.5}) {
        auto shifted = upper;
        for (auto& site : shifted.cornersMeters) {
            site.coordinateX += offsetMeters;
        }
        pressurizedContact(shifted, 2, 1, 1, 1. / 4096, recoverReferenceGas,
                           std::format("gas face shifted by {} m", offsetMeters));
    }
    // Zero initial relative speed. The unconstrained pressure accelerations close the contact.
    pressurizedContact(partial, 0, 1, 1, seconds, recoverReferenceGas, "partial face at rest");
    pressurizedContact(vertex, 0, 1, 1, seconds, recoverReferenceGas, "vertex at rest");
}
} // namespace derivean::simulation::test::motionReference::layers
