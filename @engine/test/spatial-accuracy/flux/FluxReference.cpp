#include "FluxReference.hpp"

#include "FluxFixture.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-field/schema/MaterialFieldSample.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-query/schema/VolumeReading.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <limits>
#include <span>
#include <string_view>

namespace derivean::engine::test::spatialAccuracy::flux {
namespace {
using namespace fixtures;
using world::Vector3Double;

struct Inventory {
    std::array<double, 2> massesKilograms;
    double internalEnergyJoules;
    double kineticEnergyJoules;
    Vector3Double momentumKilogramMetersPerSecond;
    Vector3Double angularMomentumKilogramMetersSquaredPerSecond;
    Vector3Double internalEnergyMomentJouleMeters;
};

void compareTransfer(double actual, double expected, double scale, std::string_view quantity) {
    // The test uses binary64 extensive values, exact dyadic rates and areas, and short reductions.
    compare(actual, expected, 512 * std::numeric_limits<double>::epsilon() * std::max(1.0, scale), quantity);
}

void compareVector(Vector3Double actual, Vector3Double expected, double scale, std::string_view quantity) {
    compareTransfer(actual.coordinateX, expected.coordinateX, scale, std::format("{} along X", quantity));
    compareTransfer(actual.coordinateY, expected.coordinateY, scale, std::format("{} along Y", quantity));
    compareTransfer(actual.coordinateZ, expected.coordinateZ, scale, std::format("{} along Z", quantity));
}

std::array<double, 2> componentMasses(std::span<const world::ComponentMass> components) {
    require(components.size() == 2 && components[0].component == firstComponent &&
                components[1].component == secondComponent,
            "committed inventory lost component ordering or identity");
    return {components[0].kilograms, components[1].kilograms};
}

Inventory readInventory(const world::MatterView& view, std::uint32_t point, Vector3Double originMeters) {
    const auto& fields = *view->fields;
    const auto& corners = fields.extents.at(point).cornersMeters;
    constexpr std::array volumesCubicMeters{16.0 / 3, 2.0 / 3, 2.0, 4.0 / 3};
    const double volume = volumesCubicMeters.at(point);
    Inventory inventory{componentMasses(world::pointComponents(fields, point)),
                        fields.internalEnergyJoules.at(point),
                        0,
                        fields.momentumKilogramMetersPerSecond.at(point),
                        {},
                        {}};
    const auto accumulate = [&](double massDensity, double internalEnergyDensity, Vector3Double momentumDensity,
                                Vector3Double armMeters, double weight) {
        require(massDensity > 0, "fixture quadrature lost occupied velocity");
        compareVector(world::scaleVector(momentumDensity, 1 / massDensity), transportVelocityMetersPerSecond, 2,
                      "constant transport velocity at the quadrature node (m/s)");
        inventory.kineticEnergyJoules +=
            weight * volume * 0.5 * world::computeVectorLengthSquared(momentumDensity) / massDensity;
        inventory.angularMomentumKilogramMetersSquaredPerSecond = world::addVectors(
            inventory.angularMomentumKilogramMetersSquaredPerSecond,
            world::scaleVector(world::computeCrossProduct(armMeters, momentumDensity), weight * volume));
        inventory.internalEnergyMomentJouleMeters =
            world::addVectors(inventory.internalEnergyMomentJouleMeters,
                              world::scaleVector(armMeters, internalEnergyDensity * weight * volume));
    };
    Vector3Double centerArmMeters{};
    Vector3Double centerMomentumDensity{};
    double centerMassDensity = 0;
    double centerInternalEnergyDensity = 0;
    // These weights reproduce the simplex means E[lambda_i^2] = 1/10 and E[lambda_i lambda_j] = 1/20.
    // Evaluate the centroid densities by affine interpolation to avoid rounding an absolute sample position.
    for (const auto& corner : corners) {
        const auto cornerSample = checked(world::sampleMaterialField(fields, point, corner), "read owner quadrature");
        const auto armMeters = world::subtractVectors(corner, originMeters);
        centerArmMeters = world::addVectors(centerArmMeters, world::scaleVector(armMeters, 0.25));
        const auto momentumDensity = cornerSample.momentumKilogramMetersPerSecondPerCubicMeter;
        centerMomentumDensity = world::addVectors(centerMomentumDensity, world::scaleVector(momentumDensity, 0.25));
        centerMassDensity += 0.25 * cornerSample.densityKilogramsPerCubicMeter;
        centerInternalEnergyDensity += 0.25 * cornerSample.internalEnergyJoulesPerCubicMeter;
        accumulate(cornerSample.densityKilogramsPerCubicMeter, cornerSample.internalEnergyJoulesPerCubicMeter,
                   momentumDensity, armMeters, 1.0 / 20);
    }
    accumulate(centerMassDensity, centerInternalEnergyDensity, centerMomentumDensity, centerArmMeters, 4.0 / 5);
    return inventory;
}

void compareChange(const Inventory& before, const Inventory& after, const Inventory& expected, std::uint32_t point) {
    const auto prefix = std::format("point {}", point);
    compareTransfer(after.massesKilograms[0] - before.massesKilograms[0], expected.massesKilograms[0],
                    before.massesKilograms[0], prefix + " component 11 (kg)");
    compareTransfer(after.massesKilograms[1] - before.massesKilograms[1], expected.massesKilograms[1],
                    before.massesKilograms[1], prefix + " component 29 (kg)");
    compareTransfer(after.internalEnergyJoules - before.internalEnergyJoules, expected.internalEnergyJoules,
                    std::abs(before.internalEnergyJoules), prefix + " internal energy (J)");
    compareTransfer(after.kineticEnergyJoules - before.kineticEnergyJoules, expected.kineticEnergyJoules,
                    before.kineticEnergyJoules, prefix + " kinetic energy (J)");
    compareVector(world::subtractVectors(after.momentumKilogramMetersPerSecond, before.momentumKilogramMetersPerSecond),
                  expected.momentumKilogramMetersPerSecond,
                  world::computeVectorLength(before.momentumKilogramMetersPerSecond),
                  prefix + " linear momentum (kg m/s)");
    compareVector(world::subtractVectors(after.angularMomentumKilogramMetersSquaredPerSecond,
                                         before.angularMomentumKilogramMetersSquaredPerSecond),
                  expected.angularMomentumKilogramMetersSquaredPerSecond,
                  world::computeVectorLength(before.angularMomentumKilogramMetersSquaredPerSecond),
                  prefix + " angular momentum (kg m^2/s)");
    compareVector(world::subtractVectors(after.internalEnergyMomentJouleMeters, before.internalEnergyMomentJouleMeters),
                  expected.internalEnergyMomentJouleMeters,
                  world::computeVectorLength(before.internalEnergyMomentJouleMeters),
                  prefix + " internal energy first moment (J m)");
}
} // namespace

void checkFluxState(const world::MatterView& before, const world::MatterView& after,
                    const std::array<double, 3>& weightsSquareMeterSeconds, Vector3Double translationMeters) {
    // Centroids are the mean of the three prescribed face vertices. These are independent of contact discovery.
    constexpr std::array centersMeters{Vector3Double{13.0 / 3, -2.0 / 3, 0}, Vector3Double{10.0 / 3, 1.0 / 3, 0},
                                       Vector3Double{7.0 / 3, 4.0 / 3, 0}};
    const auto originMeters = world::addVectors(angularOriginMeters, translationMeters);
    require(after->fields->extents.size() == before->fields->extents.size(), "flux changed the support count");
    Inventory coarseChange{};
    double beforeKineticJoules = 0;
    double afterKineticJoules = 0;
    const auto checkPoint = [&](std::uint32_t point, const Inventory& expected) {
        require(after->fields->extents.at(point).cornersMeters == before->fields->extents.at(point).cornersMeters,
                "flux changed the original tetrahedron corners");
        const auto beforePoint = readInventory(before, point, originMeters);
        const auto afterPoint = readInventory(after, point, originMeters);
        beforeKineticJoules += beforePoint.kineticEnergyJoules;
        afterKineticJoules += afterPoint.kineticEnergyJoules;
        compareChange(beforePoint, afterPoint, expected, point);
    };
    for (std::size_t index = 0; index < finePoints.size(); ++index) {
        const double weight = weightsSquareMeterSeconds[index];
        const Vector3Double impulse{0, 0, 3 * weight};
        const auto arm = world::subtractVectors(centersMeters[index], angularOriginMeters);
        const auto angularImpulse = world::computeCrossProduct(arm, impulse);
        const auto energyMoment = world::scaleVector(arm, 8 * weight);
        checkPoint(finePoints[index],
                   {{weight, 0.5 * weight}, 8 * weight, 3 * weight, impulse, angularImpulse, energyMoment});
        coarseChange.internalEnergyMomentJouleMeters =
            world::subtractVectors(coarseChange.internalEnergyMomentJouleMeters, energyMoment);
        coarseChange.massesKilograms[0] -= weight;
        coarseChange.massesKilograms[1] -= 0.5 * weight;
        coarseChange.internalEnergyJoules -= 8 * weight;
        coarseChange.kineticEnergyJoules -= 3 * weight;
        coarseChange.momentumKilogramMetersPerSecond =
            world::subtractVectors(coarseChange.momentumKilogramMetersPerSecond, impulse);
        coarseChange.angularMomentumKilogramMetersSquaredPerSecond =
            world::subtractVectors(coarseChange.angularMomentumKilogramMetersSquaredPerSecond, angularImpulse);
    }
    checkPoint(coarsePoint, coarseChange);

    const auto bounds = world::planetBox(wholeFixture, translationMeters);
    const auto initial = checked(world::readVolume(before, bounds, originMeters), "integrate the initial inventory");
    const auto final = checked(world::readVolume(after, bounds, originMeters), "integrate the final inventory");
    require(initial.fields == before->fields && final.fields == after->fields && initial.angularMomentum &&
                final.angularMomentum,
            "volume integral lost committed identity or angular momentum");
    require(componentMasses(initial.components) == componentMasses(final.components), "global component balance (kg)");
    compareTransfer(final.internalEnergyJoules + afterKineticJoules, initial.internalEnergyJoules + beforeKineticJoules,
                    initial.internalEnergyJoules + beforeKineticJoules, "global energy including resolved motion (J)");
    compareVector(final.momentumKilogramMetersPerSecond, initial.momentumKilogramMetersPerSecond,
                  world::computeVectorLength(initial.momentumKilogramMetersPerSecond),
                  "global linear momentum (kg m/s)");
    compareVector(final.angularMomentum->kilogramMetersSquaredPerSecond,
                  initial.angularMomentum->kilogramMetersSquaredPerSecond,
                  world::computeVectorLength(initial.angularMomentum->kilogramMetersSquaredPerSecond),
                  "global angular momentum (kg m^2/s)");
}

namespace {
bool sameScalar(double first, double second) {
    return std::bit_cast<std::uint64_t>(first) == std::bit_cast<std::uint64_t>(second);
}

bool sameVector(const Vector3Double& first, const Vector3Double& second) {
    return sameScalar(first.coordinateX, second.coordinateX) && sameScalar(first.coordinateY, second.coordinateY) &&
           sameScalar(first.coordinateZ, second.coordinateZ);
}
} // namespace

void requireSameFluxMatter(const world::MatterView& first, const world::MatterView& second) {
    const auto& left = *first->fields;
    const auto& right = *second->fields;
    require(
        left.extents.size() == right.extents.size() && left.componentOffsets == right.componentOffsets &&
            std::ranges::equal(left.internalEnergyJoules, right.internalEnergyJoules, sameScalar) &&
            std::ranges::equal(left.momentumKilogramMetersPerSecond, right.momentumKilogramMetersPerSecond, sameVector),
        "matter differs with scheduling or retry");
    for (std::uint32_t point = 0; point < left.extents.size(); ++point) {
        require(std::ranges::equal(left.extents[point].cornersMeters, right.extents[point].cornersMeters, sameVector) &&
                    std::ranges::equal(componentMasses(world::pointComponents(left, point)),
                                       componentMasses(world::pointComponents(right, point)), sameScalar),
                std::format("point {} geometry or composition differs with scheduling or retry", point));
        const auto sameGradients = std::ranges::equal(
            world::pointFieldGradients(left, point), world::pointFieldGradients(right, point),
            [](const auto& firstGradient, const auto& secondGradient) {
                return firstGradient.quantity == secondGradient.quantity &&
                       firstGradient.component == secondGradient.component &&
                       sameVector(firstGradient.derivativePerMeter, secondGradient.derivativePerMeter);
            });
        require(sameGradients, std::format("point {} derivatives differ with scheduling or retry", point));
    }
}
} // namespace derivean::engine::test::spatialAccuracy::flux
