#include "SimulationTestSupport.hpp"
#include "plate-balance/fn/PlateBalance.hpp"
#include "plate-rheology/fn/PlateRheology.hpp"
#include "surface-strain/schema/SurfaceStrainGeometry.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {
namespace {

void checkObliqueCuts(int& failures, const planet::SilicateStrength& strength, const planet::SurfaceStrain& trial,
                      double viscosity, double volume) {
    using namespace planet;
    SurfaceStrainGeometry geometry;
    auto& stencil = geometry.stencils.emplace_back();
    stencil.edges[1] = 1;
    stencil.weightsPerKilogram[0][3] = 1.e-20;
    stencil.weightsPerKilogram[1][4] = 1.e-20;
    constexpr std::array drag{1., 4.}, request{2., -1.};
    std::array<double, 2> correction{};
    PlateBalanceWorkspace workspace;
    const auto check = [&](const PlateResistance& resistance, double expected, const char* inputs) {
        // For tensor rates (1, -2, 1/2), the vertical rate is 1 and D:D = 6.5.
        // Compare work to the intact 13 eta V, allowing 32 binary64 roundoffs for rotation and contraction.
        const double work = resistance.eastEast + 4. * resistance.northNorth + 0.25 * resistance.shearShear -
                            4. * resistance.eastNorth + resistance.eastShear - 2. * resistance.northShear;
        requireSimulationNear(failures, inputs, work / (13. * viscosity * volume), expected,
                              32. * std::numeric_limits<double>::epsilon(), "intact work fraction");
        requireSimulationCondition(
            failures, solvePlateBalance(geometry, std::array{resistance}, drag, request, correction, workspace),
            inputs);
    };
    FaultMarker marker{.response = {.openingMeters = 1., .fractured = true}};
    const auto addCut = [&](PlateResistance& resistance, double fraction) {
        requireSimulationCondition(
            failures, addPlateContactResistance(resistance, marker, strength, trial, viscosity, volume * fraction),
            "valid oblique contact frame");
    };
    for (int angle = 0; angle <= 90; ++angle) {
        const double radians = angle * std::numbers::pi / 180.;
        const double east = std::cos(radians);
        const double north = std::sin(radians);
        marker.normal = {east, north, 0.};
        // An open cut retains only 3 eta V times the squared rate along strike.
        const double along = north * north - 2. * east * east - east * north;
        for (const double fraction : {0.000253, 0.99, 1.}) {
            PlateResistance resistance;
            addIntactPlateResistance(resistance, viscosity * ((1. - fraction) * volume));
            addCut(resistance, fraction);
            char inputs[128];
            std::snprintf(inputs, sizeof(inputs), "Open contact at %d degrees, cut fraction %.8g", angle, fraction);
            check(resistance, (1. - fraction) + fraction * 3. * along * along / 13., inputs);
        }
    }
    PlateResistance shared;
    marker.normal = {40. / 41., 9. / 41., 0.};
    addCut(shared, 0.25);
    marker.normal = {-9. / 41., 40. / 41., 0.};
    addCut(shared, 0.75);
    const double first = (81. - 3200. - 360.) / 1681.;
    const double second = (1600. - 162. + 360.) / 1681.;
    check(shared, 3. * (0.25 * first * first + 0.75 * second * second) / 13.,
          "Two perpendicular through cuts with area ratio 1 to 3");
}

} // namespace

int runPlateRheologyTests() {
    using namespace planet;
    int failures{};
    constexpr double viscosity = 2.e21;
    constexpr double volume = 4.e15;
    constexpr double strengthLimit = 40.e6;
    constexpr double rate = strengthLimit / (2. * viscosity);
    // Compare to scalar simple shear and incompressible extension. Allow
    // 32 binary64 roundoffs after rotations, contraction and square root.
    const auto check = [&](const char* description, double actual, double expected) {
        requireSimulationNear(failures, description, actual, expected, 32. * std::numeric_limits<double>::epsilon(),
                              "ratio");
    };
    SilicateStrength strength{viscosity, intactShearModulusPascals, 1.e6, strengthLimit};
    SurfaceStrain trial{.up = {0., 0., 1.}, .east = {1., 0., 0.}, .north = {0., 1., 0.}};
    checkObliqueCuts(failures, strength, trial, viscosity, volume);
    check("zero rate recovers viscosity", plateViscosity(viscosity, strength, trial) / viscosity, 1.);
    trial.eastNorthStrain = rate;
    check("simple shear at nominal yield", plateViscosity(viscosity, strength, trial) / viscosity, 0.5);
    check("liquid has no sheet", plateViscosity(viscosity, {}, trial), 0.);
    PlateResistance intact;
    addIntactPlateResistance(intact, viscosity * volume);
    const auto stress = [&](const auto& resistance) {
        return plateStressPascals(resistance, trial, volume) / strengthLimit;
    };
    check("shear invariant", stress(intact), 1.);
    FaultMarker marker{.normal = {1., 0., 0.}, .response = {.openingMeters = 1., .fractured = true}};
    auto crack = [&](double depthFraction) {
        PlateResistance resistance;
        addIntactPlateResistance(resistance, viscosity * ((1. - depthFraction) * volume));
        requireSimulationCondition(
            failures, addPlateContactResistance(resistance, marker, strength, trial, viscosity, volume * depthFraction),
            "valid contact frame");
        return resistance;
    };
    check("quarter-depth loss under shear", stress(crack(0.25)), 0.75);
    check("open through cut has no shear", stress(crack(1.)), 0.);
    marker.response.openingMeters = 0.;
    check("touching without pressure", stress(crack(1.)), 0.);
    marker.response.elasticNormalStrain = -strengthLimit / (0.704 * 73.e9);
    check("clamped at nominal friction", stress(crack(1.)), 0.5);
    marker.response.elasticNormalStrain = 0.;
    trial.eastNorthStrain = 0.;
    trial.eastStrain = -rate;
    check("closed in compression", stress(crack(1.)), 1.);
    trial.eastStrain = rate;
    check("opens in tension", stress(crack(1.)), 0.);
    trial.northStrain = rate;
    check("vertical return in equibiaxial extension", stress(intact), std::sqrt(3.));
    check("unrestrained across retains along", stress(crack(1.)), std::sqrt(0.75));
    trial.northStrain = -rate;
    marker.normal = {std::sqrt(0.5), std::sqrt(0.5), 0.};
    check("diagonal strike permits pure slip", stress(crack(1.)), 0.);
    trial.northStrain = trial.eastStrain = 0.;
    trial.eastNorthStrain = rate * 100.;
    check("high rates approach yield from below", plateViscosity(viscosity, strength, trial) / viscosity * 100.,
          100. / 101.);
    return failures;
}

} // namespace derivean::simulation::test
