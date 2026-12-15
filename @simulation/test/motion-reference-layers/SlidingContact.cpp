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

void checkGasLoad(const world::MatterView& start, const world::MaterialVolume& surface) {
    const auto initial = checked(motion::advanceMotion(start, 474, 0, recoverReferenceGas), "derive gas contact load");
    const auto gravity = checked(motion::evaluateMotionGravity(start->fields), "initial contact gravity");
    const auto& bottom = gravity.cornerForcesNewtons.at(0);
    const auto& top = gravity.cornerForcesNewtons.at(1);
    const double tip = freeGravity(bottom, 0) - freeGravity(top, 0);
    double force = 5.0 / 6 + tip / 32;
    if (surface.cornersMeters.front().coordinateX == 0.8) {
        // Only the upper origin is active, with lower weights 0.2 and 0.8.
        const double lowerSite = 0.2 * freeGravity(bottom, 0) + 0.8 * freeGravity(bottom, 1);
        force = (16 + lowerSite - freeGravity(top, 0)) / 25.6;
    } else if (surface.cornersMeters == partial.cornersMeters) {
        // The inverse of the three-site mobility matrix has column sums (1/40, 1/20, 1/20) kg.
        force = 4.0 / 3 + tip / 40;
        for (std::size_t corner : {1, 2}) {
            const double lowerSite = (freeGravity(bottom, 0) + freeGravity(bottom, corner)) / 2;
            force += (lowerSite - freeGravity(top, corner)) / 20;
        }
    }
    compare(initial.report.acceleration.at(0).pressureMetersPerSecondSquared.coordinateZ, -force, rounding * 4,
            "lower initial gas reaction (N)");
    compare(initial.report.acceleration.at(1).pressureMetersPerSecondSquared.coordinateZ, force, rounding * 4,
            "upper initial gas reaction (N)");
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

world::MatterView initialContact(const world::MaterialVolume& top, double tangent, double mass, double internalJoules,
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
    return checked(world::makeMatterView(pair, 474, layout), "store pressurized contact");
}

motion::MotionResult balancedStep(const world::MatterView& start, double seconds, motion::MaterialProvider material,
                                  std::string_view name) {
    const auto trial = std::format("{} for {} s from revision {}", name, seconds, start->fields->revision);
    auto step = checked(motion::advanceMotion(start, start->fields->revision + 1, seconds, material), trial);
    try {
        checkContactBalance(start, step, seconds);
    } catch (const std::runtime_error& error) {
        throw std::runtime_error(std::format("{}, {}", trial, error.what()));
    }
    return step;
}

world::MatterView advanceContact(const world::MatterView& start, double tangent, double seconds,
                                 motion::MaterialProvider material, std::string_view name) {
    const auto step =
        balancedStep(start, seconds, material, std::format("{} at opposing tangential speeds {} m/s", name, tangent));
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
        const auto offset = [](const world::MaterialFields& state) {
            return state.extents[1].cornersMeters[0].coordinateX - state.extents[0].cornersMeters[0].coordinateX;
        };
        require(offset(fields) > offset(*start->fields),
                std::format("{} lost relative slip, initial offset {} m, final offset {} m", name,
                            offset(*start->fields), offset(fields)));
    }
    return step.matter;
}

void pressurizedContact(const world::MaterialVolume& top, double tangent, double mass, double internalJoules,
                        double seconds, motion::MaterialProvider material, std::string_view name,
                        Vector3Double translationMeters = {}) {
    const auto start = initialContact(top, tangent, mass, internalJoules, translationMeters);
    if (top.cornersMeters == upper.cornersMeters) {
        checkMirrorLoad(start, material, mass);
    } else {
        checkGasLoad(start, top);
    }
    advanceContact(start, tangent, seconds, material, name);
}

world::MatterView tiltedGasPair(double height, double speed, double strainRate, double tilt, double apexSpeed) {
    std::array volumes{lower, upper};
    std::array<motion::CornerVectors, 2> velocities{};
    for (std::size_t owner : {0, 1}) {
        const double direction = owner == 0 ? -1 : 1;
        for (std::size_t corner = 0; corner < 4; ++corner) {
            auto& site = volumes[owner].cornersMeters[corner];
            site.coordinateX += owner == 0 ? 0 : 0.25;
            const double elevation = site.coordinateZ;
            site.coordinateZ += height;
            const double normal = corner == 3 ? direction * apexSpeed
                                              : (site.coordinateX - (1. / 3 + 0.125)) * tilt + site.coordinateY / 8;
            velocities[owner][corner] = {speed * direction + strainRate * site.coordinateX, -elevation / 8, normal};
        }
    }
    return storeRotatingPair(volumes, velocities, 1, {1, 1});
}

void checkTangentialTransport() {
    constexpr double seconds = 0x1p-25;
    constexpr double tilt = 0.0125;
    const auto start = tiltedGasPair(8'000'000, 1000, 100, tilt, 100);
    const auto step =
        checked(motion::advanceMotion(start, 475, seconds, recoverReferenceGas, {}, {.maximumSubsteps = 1}),
                "sliding across a large normal gradient in one chord");
    // Signed Z rounding times the initial P1 momenta. See motion-contact-turning.md.
    constexpr double scale = seconds / (1920 * 20);
    const Vector3Double storage{-2 * 9 * scale / 8, (9 * (-4900 - 5225) - 100 * (13 + 19)) * scale, 0};
    checkContactBalance(start, step, seconds, {}, storage);
    const auto rates = checked(motion::motionVelocities(*step.matter->fields), "recover sliding edge speeds");
    for (std::size_t owner : {0, 1}) {
        // The inverse mass row difference is 20/kg times the difference of two contact weights.
        const auto impulse = step.report.work.at(owner).pressureImpulseKilogramMetersPerSecond;
        const double limit = 20 * world::computeVectorLength(impulse) + 2 * 40 * seconds;
        compare(rates[owner][1].coordinateZ - rates[owner][0].coordinateZ, tilt, limit,
                std::format("sliding owner {} normal speed difference across edge 0-1 (m/s)", owner));
    }
}

// The projected tilt fits the transport estimate and all rounded Z samples.
// The separate moment solve can still amplify it into a resolved X displacement.
void checkSlidingProjection() {
    constexpr double seconds = 0x1p-28;
    const auto start = tiltedGasPair(1'000'000, 2, 2048, 0x1p-19, 9. / 512);
    const auto& volumes = start->fields->extents;
    const auto velocities = checked(motion::motionVelocities(*start->fields), "recover projected gas input");
    const auto trial = motion::advanceMotion(start, 475, seconds, recoverReferenceGas, {}, {.maximumSubsteps = 1});
    if (!trial) {
        const auto& error = trial.error();
        require(error.reason == "sliding drift exceeds corner impulse bound" && error.retrySeconds == seconds / 2,
                std::format("unexpected projected drift failure over {} s: {}", seconds, error.reason));
        return;
    }
    checkContactBalance(start, *trial, seconds);
    // Use the independent asymmetric gas acceleration allowance in motion-layers.md.
    constexpr double limit = 3 * (40. / 3) * seconds + rounding / seconds;
    const auto& next = trial->matter->fields->extents;
    for (std::size_t owner : {0, 1}) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            const double distance =
                next[owner].cornersMeters[corner].coordinateX - volumes[owner].cornersMeters[corner].coordinateX;
            compare(distance / seconds, velocities[owner][corner].coordinateX, limit,
                    std::format("projected X speed owner {} corner {} (m/s)", owner, corner));
        }
    }
}

void checkShiftedContact(double offsetMeters) {
    // A shifted overlap can have a separating site with no reaction.
    auto shifted = upper;
    for (auto& site : shifted.cornersMeters) {
        site.coordinateX += offsetMeters;
    }
    const auto start = initialContact(shifted, 2, 1, 1);
    if (offsetMeters == 0.8) {
        checkGasLoad(start, shifted);
    }
    const auto name = std::format("gas face shifted by {} m", offsetMeters);
    advanceContact(start, 2, 1. / 4096, recoverReferenceGas, name);
    advanceContact(start, 2, 1. / 8192, recoverReferenceGas, name);
    const auto middle = advanceContact(start, 2, 1. / 16384, recoverReferenceGas, name);
    // The overlap can change during the first half. Check the continuation without prescribing its active sites.
    balancedStep(middle, 1. / 16384, recoverReferenceGas, name);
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
    checkSlidingProjection();
    checkTangentialTransport();
    checkShiftedContact(0.5);
    checkShiftedContact(0.2);
    checkShiftedContact(0.8);
    // Zero initial relative speed. The unconstrained pressure accelerations close the contact.
    pressurizedContact(partial, 0, 1, 1, seconds, recoverReferenceGas, "partial face at rest");
    pressurizedContact(vertex, 0, 1, 1, seconds, recoverReferenceGas, "vertex at rest");
}
} // namespace derivean::simulation::test::motionReference::layers
