#include "SimulationTestSupport.hpp"
#include "plate-rheology/fn/PlateRheology.hpp"

#include <limits>

namespace derivean::simulation::test {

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
    check("zero rate recovers viscosity", plateViscosity(viscosity, strength, trial) / viscosity, 1.);
    trial.eastNorthStrain = rate;
    check("simple shear at nominal yield", plateViscosity(viscosity, strength, trial) / viscosity, 0.5);
    check("liquid has no sheet", plateViscosity(viscosity, {}, trial), 0.);
    const auto intact = intactPlateResistance(viscosity * volume);
    const auto stress = [&](const auto& resistance) {
        return plateStressPascals(resistance, trial, volume) / strengthLimit;
    };
    check("shear invariant", stress(intact), 1.);
    FaultMarker marker{.normal = {1., 0., 0.}, .response = {.openingMeters = 1., .fractured = true}};
    auto crack = [&](double depthFraction) {
        auto resistance = intact;
        requireSimulationCondition(
            failures, releasePlateContact(resistance, marker, strength, trial, viscosity, volume * depthFraction),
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
