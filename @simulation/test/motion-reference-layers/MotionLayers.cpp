#include "motion-reference/MotionLayers.hpp"
#include "LayerChecks.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter/ControlVolumes.hpp"
#include "planet-motion-mesh/fn/ConnectMotion.hpp"
#include "planet-motion/fn/TransferMotion.hpp"
#include <algorithm>
#include <cstdio>

namespace derivean::simulation::test::motionReference {
namespace layers {
namespace {
struct TransferCase {
    const char* name;
    Vector3Double lowerMetersPerSecond;
    Vector3Double upperMetersPerSecond;
    double rotationRadiansPerSecond;
    double gapRateMetersPerSecond;
    double kineticJoules;
    Vector3Double angularMomentumKilogramMetersSquaredPerSecond;
    bool varyingComposition = false;
};

Vector3Double velocity(const TransferCase& input, std::size_t layer, Vector3Double position) {
    const auto arm = world::subtractVectors(position, centerMeters);
    const auto spin = world::computeCrossProduct({0, 0, input.rotationRadiansPerSecond}, arm);
    return world::addVectors(layer == 0 ? input.lowerMetersPerSecond : input.upperMetersPerSecond, spin);
}

world::MatterView startingLayers(const TransferCase& input) {
    using Quantity = world::MaterialFieldQuantity;
    auto points = separatedLayers();
    for (std::size_t owner = 0; owner < points.size(); ++owner) {
        auto& point = points[owner];
        const auto center = world::volumeCentroid(point.extent);
        point.momentumKilogramMetersPerSecond = world::scaleVector(velocity(input, layerOf(owner), center), 125);
        if (input.rotationRadiansPerSecond != 0) {
            const double slope = 3000 * input.rotationRadiansPerSecond;
            point.fieldGradients = {{Quantity::momentumX, 0, {0, -slope, 0}}, {Quantity::momentumY, 0, {slope, 0, 0}}};
        }
        if (input.varyingComposition) {
            // Equal and opposite component slopes leave mixture density and its inertia uniform.
            const double shiftKilograms = 5 * (center.coordinateX - 0.5);
            point.components[0].kilograms += shiftKilograms;
            point.components[1].kilograms -= shiftKilograms;
            point.internalEnergyJoules += 25 * (center.coordinateY - 0.5);
            point.fieldGradients.push_back({Quantity::componentMass, 0, {120, 0, 0}});
            point.fieldGradients.push_back({Quantity::componentMass, 1, {-120, 0, 0}});
            point.fieldGradients.push_back({Quantity::internalEnergy, 0, {0, 600, 0}});
        }
    }
    return checked(world::makeMatterView(points, 474, {unitCube, 1, 100}), "store S01 layers in one index cell");
}

double checkCorners(const TransferCase& input, const world::MaterialFields& before,
                    const world::MaterialFields& fields) {
    const auto mesh = checked(motion::connectMotion(fields), "connect transferred mechanical corners");
    require(mesh.velocities.size() == fields.extents.size() && mesh.components.size() == fields.extents.size() &&
                mesh.components.at(0) != mesh.components.at(6),
            "mechanics lost a layer or joined disconnected layers");
    double maximumSpeedError = 0;
    for (std::uint32_t owner = 0; owner < fields.extents.size(); ++owner) {
        require(mesh.components[owner] == mesh.components[6 * layerOf(owner)], "mechanics split a continuous layer");
        const auto& positions = fields.extents[owner].cornersMeters;
        require(positions == before.extents[owner].cornersMeters, "motion transfer moved a corner");
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (input.varyingComposition) {
                const auto sample =
                    checked(world::sampleMaterialField(fields, owner, positions[corner]), "read affine tracer");
                const double change = 120 * (positions[corner].coordinateX - 0.5);
                compare(sample.components.at(0).kilogramsPerCubicMeter, 2400 + change, rounding * 2400,
                        "component 0 (kg/m^3)");
                compare(sample.components.at(1).kilogramsPerCubicMeter, 600 - change, rounding * 600,
                        "component 1 (kg/m^3)");
                const double internal = layerOf(owner) == 0 ? 8e6 : 12e6;
                compare(sample.internalEnergyJoulesPerCubicMeter,
                        internal + 600 * (positions[corner].coordinateY - 0.5), rounding * internal,
                        "affine internal energy (J/m^3)");
            }
            const auto expected = velocity(input, layerOf(owner), positions[corner]);
            const auto error = world::subtractVectors(mesh.velocities[owner][corner], expected);
            const double speedError = world::computeVectorLength(error);
            compare(speedError, 0, rounding * 8, std::format("owner {} corner {} velocity error (m/s)", owner, corner));
            maximumSpeedError = std::max(maximumSpeedError, speedError);
        }
    }
    return maximumSpeedError;
}

void checkTransfer(const TransferCase& input, const world::MatterView& start) {
    const auto before = measureLayers(*start->fields);
    const auto transferred = checked(motion::transferMotion(start), "transfer through mechanical corner storage");
    require(transferred && transferred->fields && transferred->fields != start->fields,
            "a transfer must write fields through the mechanical representation");
    const auto& fields = *transferred->fields;
    require(fields.revision == start->fields->revision && fields.componentOffsets == start->fields->componentOffsets &&
                fields.components == start->fields->components &&
                fields.internalEnergyJoules == start->fields->internalEnergyJoules,
            "motion transfer changed a revision, a component or an owner's internal energy");
    require(fields.extents.size() == start->fields->extents.size(), "motion transfer changed the partition");
    const auto after = measureLayers(fields);
    const double maximumSpeedError = checkCorners(input, *start->fields, fields);
    for (std::size_t layer = 0; layer < 2; ++layer) {
        const auto drift = layer == 0 ? input.lowerMetersPerSecond : input.upperMetersPerSecond;
        const double spin = 125 * input.rotationRadiansPerSecond;
        const auto momentum = world::scaleVector(drift, 750);
        const auto offset = Vector3Double{0, 0, layer == 0 ? -0.375 : 0.375};
        const auto moment = world::addVectors(world::computeCrossProduct(offset, momentum), {0, 0, spin});
        const double kinetic = (world::computeDotProduct(momentum, drift) + spin * input.rotationRadiansPerSecond) / 2;
        for (const auto* measured : {&before[layer], &after[layer]}) {
            compare(measured->kilograms[0], 600, rounding * 600, "layer component 0 (kg)");
            compare(measured->kilograms[1], 150, rounding * 150, "layer component 1 (kg)");
            compare(measured->volumeCubicMeters, 0.25, rounding * 0.25, "layer volume (m^3)");
            compare(measured->firstMomentKilogramMeters, world::scaleVector(offset, 750), rounding * 750,
                    "layer mass moment (kg m)");
            compare(measured->momentumKilogramMetersPerSecond, momentum, rounding * 6000, "layer momentum (kg m/s)");
            compare(measured->angularMomentumKilogramMetersSquaredPerSecond, moment, rounding * 6000,
                    "layer moment (kg m^2/s)");
            compare(measured->kineticJoules, kinetic, rounding * kinetic, "layer kinetic energy (J)");
            const double internal = layer == 0 ? 2'000'000 : 3'000'000;
            compare(measured->internalJoules, internal, rounding * internal, "layer internal energy (J)");
        }
        compare(after[layer].internalJoules, before[layer].internalJoules, 0, "transfer heating (J)");
    }
    const auto expectedMomentum =
        world::scaleVector(world::addVectors(input.lowerMetersPerSecond, input.upperMetersPerSecond), 750);
    compare(world::addVectors(after[0].momentumKilogramMetersPerSecond, after[1].momentumKilogramMetersPerSecond),
            expectedMomentum, rounding * 12000, "pair momentum (kg m/s)");
    const auto relative =
        world::subtractVectors(after[1].momentumKilogramMetersPerSecond, after[0].momentumKilogramMetersPerSecond);
    const auto angular = world::addVectors(after[0].angularMomentumKilogramMetersSquaredPerSecond,
                                           after[1].angularMomentumKilogramMetersSquaredPerSecond);
    const auto kinetic = after[0].kineticJoules + after[1].kineticJoules;
    compare(relative.coordinateZ / 750, input.gapRateMetersPerSecond, rounding * 8, "gap rate (m/s)");
    compare(angular, input.angularMomentumKilogramMetersSquaredPerSecond, rounding * 12000,
            "pair angular momentum (kg m^2/s)");
    compare(kinetic, input.kineticJoules, rounding * input.kineticJoules, "pair kinetic energy (J)");
    std::printf("layers %s | %zu volumes | gap rate %.12g m/s | max velocity error %.3g m/s | "
                "K %.12g J (error %+.3g J) | U %.12g J | L (%.12g, %.12g, %.12g) kg m^2/s\n",
                input.name, fields.extents.size(), relative.coordinateZ / 750, maximumSpeedError, kinetic,
                kinetic - input.kineticJoules, after[0].internalJoules + after[1].internalJoules, angular.coordinateX,
                angular.coordinateY, angular.coordinateZ);
}

void checkTransfers() {
    // The S01 layers and the S09i translation and rotation controls. See docs/motion-layers.md.
    constexpr std::array cases{
        TransferCase{"opening", {0, 0, -2}, {0, 0, 2}, 0, 4, 3000, {}},
        TransferCase{"closing", {0, 0, 2}, {0, 0, -2}, 0, -4, 3000, {}},
        TransferCase{"positive tangent", {-2, 0, 0}, {2, 0, 0}, 0, 0, 3000, {0, 1125, 0}},
        TransferCase{"negative tangent", {2, 0, 0}, {-2, 0, 0}, 0, 0, 3000, {0, -1125, 0}},
        TransferCase{"translation", {3, -4, 1}, {3, -4, 1}, 0, 0, 19500, {}},
        TransferCase{"rotation", {}, {}, 4, 0, 2000, {0, 0, 1000}},
        TransferCase{"translated rotation", {3, -4, 1}, {3, -4, 1}, 4, 0, 21500, {0, 0, 1000}, true},
    };
    for (const auto& input : cases) {
        try {
            const auto coarse = startingLayers(input);
            checkTransfer(input, coarse);
            constexpr std::array lowerOwners{0U, 1U, 2U, 3U, 4U, 5U};
            const auto refined = checked(world::refineMatter(coarse, lowerOwners), "refine only the lower layer");
            require(refined.matter->fields->revision == 474 && refined.matter->fields->extents.size() == 18,
                    "expected six same-revision body-diagonal splits");
            checkTransfer(input, refined.matter);
        } catch (const std::exception& error) {
            throw std::runtime_error(std::format("S01 layers {}: {}", input.name, error.what()));
        }
    }
}
} // namespace
} // namespace layers

void checkMotionLayers() {
    layers::checkTransfers();
    layers::checkClockRounding();
    layers::checkContactCrossings();
    layers::checkBoostContact();
    layers::checkRefinedImpact();
    layers::checkPressureWork();
    layers::checkRotatingContact();
    layers::checkEndpointContacts();
    layers::checkSlidingContact();
    layers::checkLayerDynamics();
}
} // namespace derivean::simulation::test::motionReference
