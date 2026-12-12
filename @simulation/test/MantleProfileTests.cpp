#include "SimulationTestSupport.hpp"
#include "interior/fn/BuildMantleProfile.hpp"
#include "interior/fn/MantleHydrostatics.hpp"
#include "interior/fn/MantleThermodynamics.hpp"
#include "interior/fn/ShellGeometry.hpp"
#include "magma/fn/MaterialPortions.hpp"
#include "magma/fn/ThermalBuoyancy.hpp"

#include <cmath>
#include <limits>

namespace derivean::simulation::test {
namespace {

void checkMelt(int& failures) {
    // At the tabulated reference densities pressure vanishes and KT is K0.
    const auto lower = interior::evaluateMelt(2150.0, 3500.0);
    const auto upper = interior::evaluateMelt(1740.0, 5000.0);
    requireSimulationNear(failures, "3500 K reference pressure", lower.pressurePascals, 0.0, 1.0e-5, "Pa");
    requireSimulationNear(failures, "5000 K reference pressure", upper.pressurePascals, 0.0, 1.0e-5, "Pa");
    requireSimulationNear(failures, "3500 K bulk modulus", lower.isothermalBulkModulusPascals, 12.01e9, 0.01, "Pa");
    requireSimulationNear(failures, "5000 K bulk modulus", upper.isothermalBulkModulusPascals, 6.52e9, 0.01, "Pa");
    const auto cold = interior::surfaceState(1.0, 0.0, 3380.0);
    const auto hot = interior::surfaceState(1.0, 0.0, 3820.0);
    requireSimulationNear(failures, "Cold zero-pressure root", cold.densityKilogramsPerCubicMeter, 2185.40065045,
                          1.0e-6, "kg/m³");
    requireSimulationNear(failures, "Hot zero-pressure root", hot.densityKilogramsPerCubicMeter, 2057.03761517, 1.0e-6,
                          "kg/m³");
    const auto mean = interior::surfaceState(1.0, 0.0, 3600.0);
    const auto melt = interior::evaluateMelt(mean.densityKilogramsPerCubicMeter, mean.temperatureKelvin);
    requireSimulationNear(failures, "Reference liquid heat capacity rounded to whole units",
                          melt.heatCapacityJoulesPerKilogramKelvin, 2070.0, 0.5, "J/(kg K)");
    requireSimulationCondition(failures,
                               !interior::surfaceState(1.0, -1.0, 3600.0).densityKilogramsPerCubicMeter &&
                                   !interior::surfaceState(1.0, 0.0, 1.0e5).densityKilogramsPerCubicMeter,
                               "Reject negative pressure and unsupported temperatures");
}

void checkShells(int& failures, std::uint32_t columnCount) {
    // Independent DOP853 and bracketed root, 50 and 100 km step ceilings.
    // See docs/architecture.md, Mantle reference state, for inputs and checks.
    constexpr double mantleMass = 4.0301e24 - 9.98219691639524e20;
    constexpr double surfacePressure = 19218784.422303475;
    const auto profile =
        interior::buildMantleProfile(6827763.196636896, 3480000, 1.9421e24, mantleMass, surfacePressure, columnCount);
    if (!profile || profile->shells.size() < 3) {
        requireSimulationCondition(failures, false, "Earth mantle requires at least three shells");
        return;
    }
    const auto& shells = profile->shells;
    const double pressure = shells.back().innerPressurePascals;
    requireSimulationNear(failures, "Core boundary pressure", pressure, 116776512469.416, 5.0, "Pa");
    const auto surface = interior::surfaceState(mantleMass + 1.9421e24, surfacePressure, 3600);
    const auto base = interior::descend(surface, 6827763.196636896, 3480000);
    requireSimulationNear(failures, "Adiabatic temperature at the base", base.temperatureKelvin, 6720.02246, 1.0e-5,
                          "K");
    requireSimulationNear(failures, "Density at the base", base.densityKilogramsPerCubicMeter, 4733.925364, 1.0e-5,
                          "kg/m³");
    // A unit solid angle with one one-radian edge.
    sphere::VoronoiSphereGrid grid{};
    grid.planetRadiusMeters = 6827763.196636896;
    grid.cellAreasSquareMeters = {6827763.196636896 * 6827763.196636896};
    grid.edges.push_back({.edgeLengthMeters = 6827763.196636896});
    double radius = grid.planetRadiusMeters;
    double previousPressure = surfacePressure;
    double mass = 0.0;
    double volume = 0.0;
    double edgeArea = 0.0;
    bool contiguous = true;
    bool molten = true;
    for (const auto& shell : shells) {
        contiguous &=
            shell.outerRadiusMeters == radius && shell.sampleRadiusMeters < radius &&
            shell.sampleRadiusMeters > shell.innerRadiusMeters && shell.outerPressurePascals == previousPressure &&
            shell.samplePressurePascals > previousPressure && shell.samplePressurePascals < shell.innerPressurePascals;
        // Nikolaou A4/A5 evaluated independently at the coldest possible perturbation.
        const double pressureGigapascals = shell.samplePressurePascals * 1.0e-9;
        const double liquidus = pressureGigapascals <= 22.5
                                    ? 2014.497 + pressureGigapascals * (37.743 - 0.472 * pressureGigapascals)
                                    : 1803.547 + pressureGigapascals * (50.810 - 0.185 * pressureGigapascals);
        molten &= shell.referenceTemperatureKelvin - 220.0 * shell.temperatureResponseToPotentialTemperature > liquidus;
        radius = shell.innerRadiusMeters;
        previousPressure = shell.innerPressurePascals;
        mass += shell.referenceDensityKilogramsPerCubicMeter * shell.volumeCubicMeters;
        volume += interior::cellVolumeCubicMeters(shell, grid, 0);
        edgeArea += interior::lateralFaceAreaSquareMeters(shell, grid, 0);
    }
    requireSimulationCondition(
        failures, contiguous && radius == 3480000.0 && shells[2].innerRadiusMeters >= grid.planetRadiusMeters - 7000.0,
        "Continuous shells through the entire mantle, three samples in the top seven kilometres");
    requireSimulationCondition(failures, molten, "Coldest initial material clears liquidus in each shell");
    requireSimulationNear(failures, "Integrated shell mass", mass / mantleMass, 1.0, 1.0e-12, "relative");
    const double outer = grid.planetRadiusMeters;
    const double expectedVolume = (std::pow(outer, 3) - std::pow(radius, 3)) / 3.0;
    requireSimulationNear(failures, "Sector volume", volume / expectedVolume, 1.0, 1.0e-13, "relative");
    requireSimulationNear(failures, "Sector side", 2.0 * edgeArea / (outer * outer - radius * radius), 1.0, 1.0e-13,
                          "relative");
    requireSimulationNear(failures, "Sector base",
                          interior::radialFaceAreaSquareMeters(grid, 0, radius) / (radius * radius), 1.0, 1.0e-13,
                          "relative");
}

void checkPortions(int& failures) {
    magma::MantleLayer layer{};
    layer.cells = {{0, 2, 0, 0, 0}, {2, 1, 0, 0, 0}};
    layer.portions.resize(3);
    layer.portions[0].elements[0] = 2.0;
    layer.portions[1].elements[1] = 3.0;
    layer.portions[2].enthalpyJoules = 11.0;
    const auto first = magma::materialPortions(layer, 0);
    const auto second = magma::materialPortions(layer, 1);
    requireSimulationCondition(failures,
                               first.size() == 2 && second.size() == 1 && first[0].elements[0] == 2.0 &&
                                   first[1].elements[0] == 0.0 && first[1].elements[1] == 3.0 &&
                                   second.front().enthalpyJoules == 11.0,
                               "Coexisting portions keep disjoint budgets");
}

} // namespace

int runMantleProfileTests() {
    int failures = 0;
    checkMelt(failures);
    checkShells(failures, 2562);
    checkShells(failures, 10242);
    requireSimulationCondition(
        failures,
        !interior::buildMantleProfile(1, 1, 1, 1, 0, 1) && !interior::buildMantleProfile(2, 1, 1, 1, 0, 0) &&
            !interior::buildMantleProfile(2, 1, 1, 1, std::numeric_limits<double>::infinity(), 1),
        "Reject empty mantle, absent columns and nonfinite pressure");
    interior::MantleShell shell{};
    shell.referenceDensityKilogramsPerCubicMeter = 4000;
    shell.thermalExpansionPerKelvin = 3.0e-5;
    shell.gravityMetersPerSecondSquared = 10.0;
    for (double perturbation : {-100.0, 0.0, 100.0}) {
        const double anomaly = magma::thermalDensityAnomaly(shell, perturbation);
        requireSimulationNear(failures, "Isobaric density perturbation", anomaly, -0.12 * perturbation, 1.0e-12,
                              "kg/m³");
        requireSimulationNear(failures, "Signed buoyancy", magma::outwardBuoyancy(shell, anomaly),
                              0.0003 * perturbation, 1.0e-14, "m/s²");
    }
    checkPortions(failures);
    return failures;
}

} // namespace derivean::simulation::test
