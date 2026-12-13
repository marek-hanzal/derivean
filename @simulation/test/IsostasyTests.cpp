#include "SimulationTestSupport.hpp"
#include "free-surface/fn/FreeSurface.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "isostasy/fn/Isostasy.hpp"

#include <cmath>
#include <format>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {
namespace {

// Hemingway & Matsuyama (2017), section 2.4, Figure 1. Evaluate one radial
// column in their undeformed reference field, without a moving equipotential.
constexpr double gravityFactor =
    4. * std::numbers::pi * gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared / 3.;
constexpr planet::IsostaticProfile smallSphere{
    .surfaceRadiusMeters = 100'000.,
    .basalRadiusMeters = 80'000.,
    .surfaceDensityKilogramsPerCubicMeter = 1000.,
    .basalDensityKilogramsPerCubicMeter = 3000.,
    .surfaceGravityMetersPerSecondSquared = gravityFactor * 100'000. * (1000. + 2000. * 0.8 * 0.8 * 0.8),
    .basalGravityMetersPerSecondSquared = gravityFactor * 80'000. * 3000.,
};

// Exact radial integral of gravity from the centre. Superpose a uniform sphere
// and a smaller density excess. Each field is linear inside and inverse square outside.
double potential(double radiusMeters) {
    const auto integral = [radiusMeters](double boundaryMeters) {
        if (radiusMeters <= boundaryMeters) {
            return 0.5 * radiusMeters * radiusMeters;
        }
        return boundaryMeters * boundaryMeters * (1.5 - boundaryMeters / radiusMeters);
    };
    return gravityFactor * (1000. * integral(100'000.) + 2000. * integral(80'000.));
}

double integratedPressure(double datumMeters, double baseMeters, double heightMeters) {
    const double contactPotential = potential(80'000. + baseMeters);
    return 3000. * (contactPotential - potential(datumMeters)) +
           1000. * (potential(100'000. + heightMeters) - contactPotential);
}

void checkPressureIntegral(int& failures) {
    for (double height : {200., -200.}) {
        // Gravity ratio 253/300, density ratio 1/2. Equal masses would instead give -25/32.
        const double base = -height * 253. / 600.;
        const auto pressure = planet::compensationPressurePascals(smallSphere, base, height).value();
        const auto load = planet::compensationPressurePascals(smallSphere, 0., height).value();
        const auto massBalance = planet::compensationPressurePascals(smallSphere, -height * 25. / 32., height).value();
        const auto description = std::format("100 km sphere, relief {} m", height);
        // Fewer than 16 binary64 operations on the pressure of the uncompensated load.
        requireSimulationNear(failures, description.c_str(), pressure, 0.,
                              16. * std::numeric_limits<double>::epsilon() * std::abs(load), "Pa");
        requireSimulationCondition(failures, load * massBalance < 0., "Equal column mass overcompensates the load");
        const auto anomaly = [](double datum, double root, double relief) {
            return integratedPressure(datum, root, relief) - integratedPressure(datum, 0., 0.);
        };
        const double exact = anomaly(50'000., base, height);
        // Allow 10 nPa for subtracting full pressures near 5 MPa.
        requireSimulationNear(failures, "Same datum under both columns at 50 and 70 km", anomaly(70'000., base, height),
                              exact, 1.e-8, "Pa");
        // On each swept interval |gravity derivative| <= 2 gravity / reference radius.
        // Integrating that bound gives the first-order truncation budget per interface.
        const double surfaceBound = std::abs(load * height) / smallSphere.surfaceRadiusMeters;
        const double basalBound = std::abs(load * base) / smallSphere.basalRadiusMeters;
        requireSimulationNear(failures, "Full radial integral without a root", load, anomaly(50'000., 0., height),
                              surfaceBound, "Pa");
        requireSimulationNear(failures, "Full radial integral with the compensating root", pressure, exact,
                              surfaceBound + basalBound, "Pa");
        // Leading error is quadratic. Allow 1% relative for higher powers at |height|/radius = 0.002.
        requireSimulationNear(failures, "Halving both displacements quarters the pressure error",
                              anomaly(50'000., base / 2., height / 2.), exact / 4., std::abs(exact) / 400., "Pa");
    }
}

double sweptVolume(double solidAngle, double radius, double displacement) {
    const double moved = radius + displacement;
    return solidAngle * (moved * moved * moved - radius * radius * radius) / 3.;
}

void checkLoadCycle(int& failures) {
    // Directly subtracting cubes in this independent fixture costs radius-scale rounding.
    constexpr double toleranceMeters = 16. * std::numeric_limits<double>::epsilon() * smallSphere.surfaceRadiusMeters;
    for (const double solidAngle : {0.0001, 0.00025}) {
        const double area = solidAngle * smallSphere.surfaceRadiusMeters * smallSphere.surfaceRadiusMeters;
        const auto column = [area](double basalMass, double surfaceMass) {
            return planet::isostaticColumn(smallSphere, area, basalMass, surfaceMass).value();
        };
        const auto initial = column(0., 0.);
        requireSimulationCondition(failures,
                                   initial.basalDisplacementMeters == 0. && initial.heightMeters == 0. &&
                                       initial.uncompensatedHeightMeters == 0. && initial.pressureAnomalyPascals == 0.,
                                   "Reference stocks preserve the exact datum");
        for (const double height : {200., -200.}) {
            const double base = -height * 253. / 600.;
            const double basalVolume = sweptVolume(solidAngle, smallSphere.basalRadiusMeters, base);
            const double surfaceVolume = sweptVolume(solidAngle, smallSphere.surfaceRadiusMeters, height) - basalVolume;
            const double basalMass = 3000. * basalVolume;
            const double surfaceMass = 1000. * surfaceVolume;
            const auto loaded = column(0., surfaceMass);
            const auto balanced = column(basalMass, surfaceMass);
            const auto removed = column(basalMass, 0.);
            const auto repeat = column(basalMass, surfaceMass);
            const auto inputs = std::format("Area {} m^2, basal {} kg, surface {} kg", area, basalMass, surfaceMass);
            requireSimulationNear(failures, inputs.c_str(), balanced.basalDisplacementMeters, base, toleranceMeters,
                                  "m");
            requireSimulationNear(failures, inputs.c_str(), balanced.heightMeters, height, toleranceMeters, "m");
            requireSimulationNear(failures, inputs.c_str(), balanced.pressureAnomalyPascals, 0.,
                                  toleranceMeters * 3000. * smallSphere.basalGravityMetersPerSecondSquared, "Pa");
            requireSimulationCondition(failures,
                                       loaded.heightMeters == balanced.uncompensatedHeightMeters &&
                                           loaded.basalDisplacementMeters == 0. &&
                                           removed.uncompensatedHeightMeters == 0.,
                                       "Only the basal stock changes the root");
            requireSimulationCondition(failures,
                                       loaded.pressureAnomalyPascals * height > 0. &&
                                           (loaded.heightMeters - balanced.heightMeters) * height > 0. &&
                                           removed.pressureAnomalyPascals * height < 0. &&
                                           removed.heightMeters * height < 0.,
                                       "Load drives subsidence and unloading drives rebound, reversed for a deficit");
            requireSimulationCondition(failures,
                                       repeat.heightMeters == balanced.heightMeters &&
                                           repeat.basalDisplacementMeters == balanced.basalDisplacementMeters &&
                                           repeat.pressureAnomalyPascals == balanced.pressureAnomalyPascals,
                                       "Reading the same masses twice adds no elevation");
            const auto wider = planet::isostaticColumn(smallSphere, 2. * area, 0., surfaceMass).value();
            requireSimulationCondition(failures,
                                       std::abs(wider.pressureAnomalyPascals) < std::abs(loaded.pressureAnomalyPascals),
                                       "The same mass on twice the area produces less pressure");
        }
    }
}

void checkContrast(int& failures) {
    planet::IsostaticProfile profile{6'400'000., 6'300'000., 3000., 4000., 10., 9.};
    // Both radial integrals start at 15/16 of the reference radius. In a constant
    // gravity field these integer pressures and their difference are exact.
    auto uniformGravity = profile;
    uniformGravity.basalGravityMetersPerSecondSquared = 10.;
    constexpr double datum = 6'400'000. * 15. / 16.;
    const auto columnPressure = [](double base, double surface) {
        return 10. * (4000. * (base - datum) + 3000. * (surface - base));
    };
    const double reference = columnPressure(6'300'000., 6'400'000.);
    const double displaced = columnPressure(6'299'998., 6'400'001.);
    requireSimulationNear(failures, "Common radius 6000 km, base -2 m, surface +1 m",
                          planet::compensationPressurePascals(uniformGravity, -2., 1.).value(), displaced - reference,
                          1.e-11, "Pa");
    const auto pressure = [&profile] {
        return planet::compensationPressurePascals(profile, -2.5, 1.).value();
    };
    // These loads are exactly representable. One rounding unit also covers contraction.
    requireSimulationNear(failures, "Upper load 30 kPa and root relief -22.5 kPa", pressure(), 7500., 1.e-11, "Pa");
    profile.basalGravityMetersPerSecondSquared *= 2.;
    requireSimulationNear(failures, "Double basal gravity", pressure(), -15'000., 1.e-11, "Pa");
    profile.basalDensityKilogramsPerCubicMeter = 3500.;
    requireSimulationNear(failures, "Half the density contrast", pressure(), 7500., 1.e-11, "Pa");
    profile.basalDensityKilogramsPerCubicMeter = 3000.;
    requireSimulationNear(failures, "Equal densities leave only surface pressure", pressure(), 30'000., 1.e-11, "Pa");
    profile.basalDensityKilogramsPerCubicMeter = std::nextafter(3000., 0.);
    requireSimulationNear(failures, "One density rounding unit below equality", pressure(), 30'000., 3.e-11, "Pa");
    profile.basalDensityKilogramsPerCubicMeter = std::nextafter(3000., 4000.);
    requireSimulationNear(failures, "One density rounding unit above equality", pressure(), 30'000., 3.e-11, "Pa");
    profile.surfaceGravityMetersPerSecondSquared *= 2.;
    requireSimulationNear(failures, "Double surface gravity at negligible contrast", pressure(), 60'000., 3.e-11, "Pa");
}

void checkResolution(int& failures) {
    constexpr planet::IsostaticProfile profile{6'400'000., 6'300'000., 3000., 3000., 10., 9.};
    constexpr double area = 6.4e10;
    constexpr double basalArea = area * 63. * 63. / (64. * 64.);
    // Restoration compares exact heights. An unmoved base must keep the original sector arithmetic.
    constexpr double massChange = -9.505536e18;
    const auto fixedBase = planet::isostaticColumn(profile, area, 0., massChange).value();
    const auto original = planet::surfaceHeightMeters(profile.surfaceRadiusMeters, area, 3000., massChange).value();
    requireSimulationCondition(failures,
                               fixedBase.heightMeters == original && fixedBase.uncompensatedHeightMeters == original,
                               "Unmoved base, -9.505536e18 kg gives the same surface bits");
    // The basal volume deficit exactly offsets the volume of 750 trillion kg of upper material.
    // The remaining eighth of a kilogram is one rounding unit of the projected upper mass.
    auto distinct = profile;
    distinct.basalDensityKilogramsPerCubicMeter = 4000.;
    const auto offset = planet::isostaticColumn(distinct, area, -1.e15, 750'000'000'000'000.125).value();
    constexpr double residualMeters = 0.125 / (3000. * area);
    requireSimulationNear(failures, "Opposing volumes leave 0.125 kg of upper load", offset.heightMeters,
                          residualMeters, 8. * std::numeric_limits<double>::epsilon() * residualMeters, "m");
    for (const double mass : {0x1p-50, -0x1p-50, 1.e15, -1.e15}) {
        const auto column = planet::isostaticColumn(profile, area, mass, -mass).value();
        requireSimulationCondition(failures, column.heightMeters == 0. && column.pressureAnomalyPascals == 0.,
                                   "An equal-density internal exchange preserves the outer radius and pressure");
        if (std::abs(mass) < 1.) {
            // One stock count is far below the radial rounding unit. Curvature is below binary64 precision here.
            const double tolerance = 8. * std::numeric_limits<double>::epsilon() * std::abs(mass) / (3000. * basalArea);
            requireSimulationNear(failures, "One count at the base", column.basalDisplacementMeters,
                                  mass / (3000. * basalArea), tolerance, "m");
            requireSimulationNear(failures, "One count at the surface", column.uncompensatedHeightMeters,
                                  -mass / (3000. * area), tolerance, "m");
        }
    }
}

void checkInvalidInputs(int& failures) {
    constexpr double invalid = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures,
                               !planet::isostaticColumn(smallSphere, 0., 1., 1.) &&
                                   !planet::isostaticColumn(smallSphere, 1., invalid, 0.) &&
                                   !planet::isostaticColumn(smallSphere, 1., 0., invalid) &&
                                   !planet::isostaticColumn(smallSphere, 1., -1.e9, 0.) &&
                                   !planet::isostaticColumn(smallSphere, 1., 0., -2.e7),
                               "Reject missing area, invalid mass, exhausted basal sector and inverted interfaces");
    auto profile = smallSphere;
    profile.basalGravityMetersPerSecondSquared = 0.;
    requireSimulationCondition(failures,
                               !planet::compensationPressurePascals(profile, 0., 1.) &&
                                   !planet::compensationPressurePascals(smallSphere, invalid, 1.) &&
                                   !planet::compensationPressurePascals(smallSphere, 0., -20'000.),
                               "Reject invalid gravity, displacement and zero upper thickness");
}

} // namespace

int runIsostasyTests() {
    int failures = 0;
    checkPressureIntegral(failures);
    checkLoadCycle(failures);
    checkContrast(failures);
    checkResolution(failures);
    checkInvalidInputs(failures);
    return failures;
}

} // namespace derivean::simulation::test
