#include "MechanicsPressureFixture.hpp"

#include "MechanicsSampling.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include "spatial-accuracy/remap/RemapAssertions.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <format>
#include <limits>
#include <vector>

namespace derivean::engine::test::interaction {
namespace {
using namespace spatialAccuracy::fixtures;
using spatialAccuracy::remap::compareVector;
using spatialAccuracy::remap::relativeTolerance;
using world::Vector3Double;
constexpr double stockInternalEnergyJoulesPerSquareMeter = 64;
constexpr std::array densityKilogramsPerCubicMeter{768.0, 384.0};

void addPressureBody(PressureFixture& fixture, std::vector<world::MaterialPointInput>& materials, double firstX,
                     double lastX, double side, double faceHeight, double density) {
    const double area = (lastX - firstX) / 2;
    const Vector3Double center{(firstX + lastX + 2) / 3, 4.0 / 3, faceHeight};
    const world::MaterialVolume extent{
        {Vector3Double{firstX, 1, faceHeight}, {lastX, 1, faceHeight}, {2, 2, faceHeight}, {2, 1, faceHeight + side}}};
    fixture.bodies.push_back({area, density, center, side});
    const double componentMass = area * density / 6;
    materials.push_back(
        {extent, {{11, componentMass}, {29, componentMass}}, stockInternalEnergyJoulesPerSquareMeter * area, {}});
}
} // namespace

PressureFixture makePressureFixture(bool split, double gapMeters) {
    PressureFixture fixture{{}, {}, gapMeters};
    std::vector<world::MaterialPointInput> materials;
    addPressureBody(fixture, materials, 2, 4, -1, 0, densityKilogramsPerCubicMeter[0]);
    if (split) {
        // Split the upper triangle along a base edge at 1/8 and 1/2 of its length. Its apex stays put.
        constexpr std::array partition{2.0, 2.25, 3.0, 4.0};
        for (std::size_t edge = 1; edge < partition.size(); ++edge) {
            addPressureBody(fixture, materials, partition[edge - 1], partition[edge], 1, gapMeters,
                            densityKilogramsPerCubicMeter[1]);
        }
    } else {
        addPressureBody(fixture, materials, 2, 4, 1, gapMeters, densityKilogramsPerCubicMeter[1]);
    }
    fixture.rest = checked(world::makeMatterView(materials, 42, {pressureRegion, 1, 200}), "build the pressure pair");
    return fixture;
}

// A slice at fractional height h has area A(1-h)^2. The unique affine normal momentum density with areal
// impulse j and zero first moment in height is j(8-20h). Its tangential first moments equal the face centroid
// times the impulse. Integration gives 8 A j^2 for squared momentum density, including internal motion.
// The resulting mechanical energy follows Peacock and Hadjiconstantinou, p. 6 (docs/credits.md).
double pressureKineticJoules(const PressureBodyReference& body, double arealImpulse) {
    return 4 * body.faceAreaSquareMeters * arealImpulse * arealImpulse / body.densityKilogramsPerCubicMeter;
}

void checkPressureBalance(const PressureFixture& fixture, const world::MatterView& view, double arealImpulse,
                          const char* stage) {
    const auto& fields = *view->fields;
    const auto& original = *fixture.rest->fields;
    const auto whole = checked(world::readVolume(view, pressureRegion, {}), "read the combined pressure balance");
    require(fields.extents.size() == fixture.bodies.size() && whole.fields == view->fields && whole.angularMomentum &&
                whole.components.size() == 2 && whole.components[0].component == 11 &&
                whole.components[1].component == 29,
            "pressure pair lost the fixture geometry, read authority, moment or component keys");
    double kineticJoules = 0;
    double expectedKineticJoules = 0;
    double observedUpperImpulse = 0;
    Vector3Double lowerAngularImpulse{};
    for (std::uint32_t point = 0; point < fixture.bodies.size(); ++point) {
        const auto label = std::format("{} point {}", stage, point);
        const auto& body = fixture.bodies[point];
        require(fields.extents[point].cornersMeters == original.extents[point].cornersMeters,
                label + " changed the occupied support");
        const auto components = world::pointComponents(fields, point);
        const double massPerComponent = body.faceAreaSquareMeters * body.densityKilogramsPerCubicMeter / 6;
        require(components.size() == 2 && components[0].component == 11 && components[1].component == 29,
                label + " lost a component key");
        compare(components[0].kilograms, massPerComponent, 0, label + " component 11 (kg)");
        compare(components[1].kilograms, massPerComponent, 0, label + " component 29 (kg)");

        const double signedArealImpulse = body.side * arealImpulse;
        const Vector3Double impulse{0, 0, body.faceAreaSquareMeters * signedArealImpulse};
        const Vector3Double angularImpulse = world::computeCrossProduct(body.faceCentroidMeters, impulse);
        compareVector(fields.momentumKilogramMetersPerSecond.at(point), impulse,
                      {0, 0, relativeTolerance * std::abs(impulse.coordinateZ)}, label + " linear impulse (N s)");
        const auto measured = measureMechanicsMotion(view, point);
        if (point == 0) {
            lowerAngularImpulse = measured.angularMomentum;
        } else {
            observedUpperImpulse += fields.momentumKilogramMetersPerSecond.at(point).coordinateZ;
        }
        compareVector(measured.angularMomentum, angularImpulse,
                      {relativeTolerance * std::abs(angularImpulse.coordinateX),
                       relativeTolerance * std::abs(angularImpulse.coordinateY), 0},
                      label + " angular impulse (kg m^2/s)");
        const double expectedKinetic = pressureKineticJoules(body, arealImpulse);
        compare(measured.kineticJoules, expectedKinetic, relativeTolerance * expectedKinetic,
                label + " resolved K (J)");
        const double initialInternalEnergy = stockInternalEnergyJoulesPerSquareMeter * body.faceAreaSquareMeters;
        const double energyTolerance =
            relativeTolerance * expectedKinetic + 2 * std::numeric_limits<double>::epsilon() * initialInternalEnergy;
        compare(fields.internalEnergyJoules.at(point) - initialInternalEnergy, -expectedKinetic, energyTolerance,
                label + " internal energy change (J)");
        compare(fields.internalEnergyJoules.at(point) - initialInternalEnergy + measured.kineticJoules, 0,
                energyTolerance, label + " total energy residual (J)");
        kineticJoules += measured.kineticJoules;
        expectedKineticJoules += expectedKinetic;

        for (const auto& corner : fields.extents[point].cornersMeters) {
            const auto sample = checked(world::sampleMaterialField(fields, point, corner), "read the pressure trace");
            const double height = std::abs(corner.coordinateZ - body.faceCentroidMeters.coordinateZ);
            compare(sample.densityKilogramsPerCubicMeter, body.densityKilogramsPerCubicMeter, 0,
                    label + " corner density (kg/m^3)");
            compareVector(sample.momentumKilogramMetersPerSecondPerCubicMeter,
                          {0, 0, signedArealImpulse * (8 - 20 * height)},
                          {0, 0, relativeTolerance * 12 * std::abs(arealImpulse)},
                          label + " corner momentum density (kg/(m^2 s))");
        }
    }

    compare(whole.components[0].kilograms, 192, 0, "pressure pair total component 11 (kg)");
    compare(whole.components[1].kilograms, 192, 0, "pressure pair total component 29 (kg)");
    compareVector(whole.momentumKilogramMetersPerSecond, {}, {0, 0, relativeTolerance * 2 * std::abs(arealImpulse)},
                  "pressure pair total momentum (kg m/s)");
    // Both sides carry a 1 m^2 face with centroid (8/3, 4/3), before cancellation.
    const double momentScale = relativeTolerance * 2 * std::abs(arealImpulse);
    compareVector(whole.angularMomentum->kilogramMetersSquaredPerSecond, {},
                  {momentScale * 4 / 3, momentScale * 8 / 3, 0}, "pressure pair total angular momentum (kg m^2/s)");
    const double initialWholeInternalEnergy = 2 * stockInternalEnergyJoulesPerSquareMeter;
    const double wholeEnergyTolerance = relativeTolerance * expectedKineticJoules +
                                        2 * std::numeric_limits<double>::epsilon() * initialWholeInternalEnergy;
    compare(whole.internalEnergyJoules - initialWholeInternalEnergy + kineticJoules, 0, wholeEnergyTolerance,
            "pressure pair total energy residual (J)");
    std::printf(
        "pressure %s | %zu volumes | upper impulse %.12g N s | lower angular impulse (%.12g, %.12g, %.12g) kg m^2/s "
        "| K %.12g J | U %.12g J | total energy residual %.3g J\n",
        stage, fixture.bodies.size(), observedUpperImpulse, lowerAngularImpulse.coordinateX,
        lowerAngularImpulse.coordinateY, lowerAngularImpulse.coordinateZ, kineticJoules, whole.internalEnergyJoules,
        whole.internalEnergyJoules - initialWholeInternalEnergy + kineticJoules);
}
} // namespace derivean::engine::test::interaction
