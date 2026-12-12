#include "SpatialFixture.hpp"
#include "world-balance/fn/Encoding.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Placement.hpp"

namespace derivean::simulation::test {
namespace {
using namespace spatial;
constexpr PartIdentity first{7, 1}, second{7, 2};
constexpr Quaternion turn{.75, {.25, -.5, .125}};

MovingPart unitPart(Vector3Double origin = {}, bool gas = false) {
    return {{portion(middle, 6., 30., gas)}, {origin, axes, {}, {{{}, 1., {{0}}}}}, {}, {}};
}

bool occupiedBy(const MaterialInventory& inventory, Vector3Double point, PartIdentity part) {
    return materialAtPoint(inventory, point).owners == std::vector{PortionAddress{part, 0}};
}

void mechanicalState(int& failures) {
    auto inventory = stock();
    auto part = unitPart();
    requireSimulationCondition(failures, !assignPart(inventory, first, part) && inventory.partIndex.empty(),
                               "Unknown surroundings cannot be overwritten");
    requireSimulationCondition(failures, assignMaterial(inventory, middle, {}), "Declare available space");
    auto malformed = part;
    malformed.layout.patches.front().fill.ordinals = {1};
    requireSimulationCondition(failures, !partMotion(malformed) && !assignPart(inventory, first, malformed),
                               "Unknown part ordinal");
    for (double sign : {-1., 1.}) {
        auto example = inventory;
        part.angularMomentum = makeAngularMomentum({0., 0., sign * 3.}).value();
        requireSimulationCondition(failures, assignPart(example, first, part), "Assign spinning unit cube");
        const auto motion = partMotion(example.movingParts.at(first)).value();
        requireSimulationNear(failures, "Cube inertia", motion.inertiaKilogramSquareMeters[2].coordinateZ, 1., 1.e-14,
                              "kg m^2");
        requireSimulationNear(failures, "Opposite spin", motion.angularVelocityRadiansPerSecond.coordinateZ, 3. * sign,
                              1.e-14, "rad/s");
        for (double direction : {-1., 1.}) {
            const auto velocity = velocityMetersPerSecond(motion, {direction * .25, 0., 0.});
            requireSimulationNear(failures, "Opposing point velocities", velocity.coordinateY, .75 * sign * direction,
                                  1.e-14, "m/s");
        }
    }
    part.portions.push_back(portion(middle, 2., 5., true));
    part.layout.patches.push_back({{1., 0., 0.}, 1., {{1}}});
    auto incompatible = part;
    incompatible.portions[0].portion.balance = makeBalance(6., 30., {0., 6., 0.}).value();
    incompatible.portions[1].portion.balance = makeBalance(2., 5., {0., -6., 0.}).value();
    requireSimulationCondition(failures, !assignPart(inventory, first, incompatible),
                               "Relative motion requires independent frames");
    part.angularMomentum = makeAngularMomentum({0., 0., 17. / 6.}).value();
    const auto encoded = encodeAngularMomentum(part.angularMomentum);
    requireSimulationCondition(failures,
                               decodeAngularMomentum(encoded) == part.angularMomentum &&
                                   !decodeAngularMomentum(encoded.substr(1)) &&
                                   !makeAngularMomentum({0., 0., 0x1p83}) && !makeAngularMomentum({0., 0., 0x1p-46}),
                               "Exact spin encoding and input limits");
    requireSimulationCondition(failures, assignPart(inventory, first, part), "Nonuniform two-box distribution");
    const auto motion = partMotion(inventory.movingParts.at(first)).value();
    const auto& momenta = motion.portionMomentaKilogramMetersPerSecond;
    const auto negative = momenta[0].coordinateY;
    const auto positive = momenta[1].coordinateY;
    requireSimulationNear(failures, "Rotating first portion", negative, -1.5, 2.e-14, "kg m/s");
    requireSimulationNear(failures, "Rotating second portion", positive, 1.5, 2.e-14, "kg m/s");
    requireSimulationNear(failures, "Net translation", negative + positive, 0., 1.e-14, "kg m/s");
    const auto orbital = -.25 * negative + .75 * positive;
    const auto intrinsic = (6. + 2.) / 6. * motion.angularVelocityRadiansPerSecond.coordinateZ;
    requireSimulationNear(failures, "Orbital and intrinsic contributions", orbital + intrinsic,
                          angularMomentumKilogramSquareMetersPerSecond(part.angularMomentum).coordinateZ, 1.e-14,
                          "kg m^2/s");
    requireSimulationNear(failures, "Unequal masses", motion.centerOfMassMeters.coordinateX, .25, 1.e-14, "m");
    requireSimulationNear(failures, "Transverse inertia", motion.inertiaKilogramSquareMeters[2].coordinateZ, 17. / 6.,
                          1.e-14, "kg m^2");
    requireSimulationNear(failures, "Transverse rotation", motion.angularVelocityRadiansPerSecond.coordinateZ, 1.,
                          1.e-14, "rad/s");
    requireSimulationCondition(failures, placePart(inventory, first, {2., 1., 0.}, {1., {0., 0., 1.}}),
                               "Turn long axis");
    const auto rotated = partMotion(inventory.movingParts.at(first)).value();
    requireSimulationCondition(failures, part.angularMomentum == inventory.movingParts.at(first).angularMomentum,
                               "A pose change preserves exact angular momentum");
    requireSimulationNear(failures, "Reoriented second portion",
                          rotated.portionMomentaKilogramMetersPerSecond[1].coordinateX, -1.5, 3.e-14, "kg m/s");
    requireSimulationNear(failures, "Transformed inertia", rotated.inertiaKilogramSquareMeters[1].coordinateY, 4. / 3.,
                          1.e-13, "kg m^2");
    requireSimulationNear(failures, "Rotated center", rotated.centerOfMassMeters.coordinateY, 1.25, 1.e-14, "m");
}

void reversedFaces(int& failures) {
    auto inventory = stock();
    auto right = unitPart({.5, 0., 0.});
    right.orientation = {0., {0., 1., 0.}};
    requireSimulationCondition(failures,
                               assignMaterial(inventory, middle, {}) &&
                                   assignPart(inventory, first, unitPart({-.5, 0., 0.})) &&
                                   assignPart(inventory, second, right) && occupiedBy(inventory, {}, second),
                               "A reversed local axis keeps one owner at a shared face");
}

void smallInclusion(int& failures) {
    auto inventory = stock();
    auto grain = unitPart({.43, -.23, -.27});
    grain.orientation = turn;
    grain.layout.patches.front().edgeMeters = 1.e-6;
    requireSimulationCondition(failures, assignMaterial(inventory, middle, {}) && assignPart(inventory, first, grain),
                               "Small off-centre inclusion");
    const auto sample = sampleMaterial(inventory, {}, MetricCube{{}, axes, 2.}).value();
    double mass = 0.;
    for (const auto& share : sample.shares) {
        mass += share.massKilograms;
    }
    requireSimulationNear(failures, "Full stock in a large probe", mass, 6., 1.e-12, "kg");
}

void relativeMotion(int& failures, bool gas) {
    auto inventory = stock();
    auto left = unitPart({-.5, 0., 0.}, gas);
    left.layout.patches.push_back({{-.75, .25, 0.}, .5, {{0}}});
    auto right = unitPart({.5, 0., 0.}, gas);
    right.layout.patches.push_back({{.75, .25, 0.}, .5, {{0}}});
    right.orientation = {1., {.25, 0., 0.}};
    left.portions[0].portion.balance = makeBalance(6., 30., {0., 6., 0.}).value();
    right.portions[0].portion.balance = makeBalance(6., 30., {0., -6., 0.}).value();
    requireSimulationCondition(failures,
                               assignMaterial(inventory, middle, {}) && assignPart(inventory, first, left) &&
                                   assignPart(inventory, second, right),
                               "Independent parts in one root");
    const auto diagonal = std::sqrt(.5);
    const MetricCube probe{{}, {{{diagonal, diagonal, 0.}, {-diagonal, diagonal, 0.}, axes[2]}}, .125};
    const auto sample = sampleMaterial(inventory, {}, probe).value();
    requireSimulationCondition(failures,
                               sample.shares.size() == 2 && sample.contacts.size() == 1 &&
                                   occupiedBy(inventory, {-.01, 0., 0.}, first) &&
                                   occupiedBy(inventory, {.01, 0., 0.}, second),
                               "Touching parts keep their identities");
    requireSimulationNear(failures, "Diagonal cut", areaOf(sample), std::sqrt(2.) / 64., 1.e-12, "m^2");
    for (const auto& share : sample.shares) {
        requireSimulationNear(failures, "Half of rotated voxel", share.volumeCubicMeters, 1. / 1024., 1.e-14, "m^3");
    }
    const auto readSpeed = [&](PartIdentity identity) {
        return velocityMetersPerSecond(partMotion(inventory.movingParts.at(identity)).value(), {}).coordinateY;
    };
    requireSimulationCondition(failures, readSpeed(first) == 1. && readSpeed(second) == -1.,
                               "Same substance, independent motion");
    const auto index = inventory.partIndex;
    requireSimulationCondition(failures,
                               !placePart(inventory, second, {.49, 0., 0.}, {}) &&
                                   !placePart(inventory, second, {3., 0., 0.}, {0., {}}) &&
                                   !assignPart(inventory, first, left) && index == inventory.partIndex &&
                                   occupiedBy(inventory, {.01, 0., 0.}, second),
                               "Reject overlap and invalid pose without changing the snapshot");
    requireSimulationCondition(failures,
                               placePart(inventory, second, {3., 1., 0.}, turn) &&
                                   materialAtPoint(inventory, {.01, 0., 0.}).state == MaterialState::Empty &&
                                   occupiedBy(inventory, {-.01, 0., 0.}, first) && readSpeed(first) == 1.,
                               "Moving only one side opens a gap");
}

void immersion(int& failures) {
    auto inventory = stock(2);
    // Opposite sides of the Cartesian join at first coordinate zero.
    const Vector3Double center{0., 3., 3.};
    const MetricCube probe{center, axes, 2.};
    const auto crossed = intersectCube(*inventory.grid, {}, probe).value();
    for (const auto& root : crossed.parts) {
        const auto medium = portion(root.address, 2., 8., root.address.root[0] == 1);
        const MaterialLayout surround{center, axes, {{0}}, {{{}, 1., {}}}};
        requireSimulationCondition(failures,
                                   assignMaterial(inventory, root.address, std::array{medium}) &&
                                       assignLayout(inventory, root.address, surround),
                                   "Two independent media with a shared opening");
    }
    auto part = unitPart(center);
    part.portions[0] = portion(crossed.parts.front().address, 6., 30.);
    requireSimulationCondition(failures, assignPart(inventory, first, part), "Insert only in free space");
    const auto sample = sampleMaterial(inventory, {}, probe).value();
    requireSimulationCondition(failures, sample.shares.size() == 3, "Three disjoint supports");
    for (std::size_t index = 0; index < sample.shares.size(); ++index) {
        const auto& share = sample.shares[index];
        const bool moving = std::holds_alternative<PartIdentity>(share.region.owners.at(0).owner);
        requireSimulationNear(failures, "Surrounding volume", share.volumeCubicMeters, moving ? 1. : 3.5, 1.e-11,
                              "m^3");
        if (!moving) {
            continue;
        }
        std::array<double, 2> area{};
        for (const auto& contact : sample.contacts) {
            if (contact.first != index && contact.second != index) {
                continue;
            }
            const auto& other = sample.shares[contact.first == index ? contact.second : contact.first];
            area[std::get<VolumeAddress>(other.region.owners.front().owner).root[0]] += contact.areaSquareMeters;
        }
        for (const auto value : area) {
            requireSimulationNear(failures, "Half wetted surface", value, 3., 1.e-11, "m^2");
        }
    }
    requireSimulationCondition(failures, !placePart(inventory, first, {.01, 3., 3.}, {}), "No displacement by a query");
}
} // namespace

int runMovingPartTests() {
    int failures = 0;
    mechanicalState(failures);
    smallInclusion(failures);
    reversedFaces(failures);
    relativeMotion(failures, false);
    relativeMotion(failures, true);
    immersion(failures);
    return failures;
}
} // namespace derivean::simulation::test
