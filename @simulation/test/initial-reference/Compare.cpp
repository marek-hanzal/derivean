#include "initial-reference/Compare.hpp"
#include "SimulationTestSupport.hpp"
#include "hydrostatic/fn/Radial.hpp"
#include "initial-planet/ControlInputs.hpp"
#include "initial-reference/Point.hpp"
#include "isentropic/fn/Isentropic.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <algorithm>
#include <numeric>

namespace derivean::simulation::test::initialReference {
namespace {
using thermodynamics::PhaseProperties;

double liquidVolumeFraction(const PhaseProperties& phase) {
    return phase.liquidVolumeCubicMetersPerKilogram /
           (phase.solidVolumeCubicMetersPerKilogram + phase.liquidVolumeCubicMetersPerKilogram);
}

const std::array laws{thermodynamics::ironLaw(), thermodynamics::forsteriteLaw()};

// Match p and dp/d(q^(2/3)) at both ends. The derivative follows directly from hydrostatic balance.
double pressureAt(const Profile& profile, double massFraction, double centralVolume) {
    const double mass = profile.back().massKilograms;
    const auto outer = std::ranges::lower_bound(profile, mass * massFraction, {}, &Section::massKilograms);
    if (outer == profile.begin() || outer == profile.end()) {
        throw std::runtime_error(std::format("Unbracketed mass fraction {}", massFraction));
    }
    const auto& inner = *std::prev(outer);
    const auto coordinate = [](double fraction) {
        const double root = std::cbrt(fraction);
        return root * root;
    };
    const auto slope = [&](const Section& section) {
        const double radius = section.radiusMeters == 0
                                  ? std::cbrt(3 * mass * centralVolume / (4 * std::numbers::pi))
                                  : section.radiusMeters / std::cbrt(section.massKilograms / mass);
        return -3 * gravitation * mass * mass / (8 * std::numbers::pi * std::pow(radius, 4));
    };
    const double start = coordinate(inner.massKilograms / mass);
    const double width = coordinate(outer->massKilograms / mass) - start;
    const double progress = (coordinate(massFraction) - start) / width;
    const double change = outer->pressurePascals - inner.pressurePascals;
    const double correction = std::lerp(width * slope(inner) - change, change - width * slope(*outer), progress);
    return std::lerp(inner.pressurePascals, outer->pressurePascals, progress) + progress * (1 - progress) * correction;
}

void checkPhases(int& failures, const std::string& label, const thermodynamics::ThermodynamicState& actual,
                 const Point& reference, double tolerance) {
    const auto check = [&](std::size_t index, const PhaseProperties& phase) {
        const auto& component = actual.components.at(index);
        const double mass = component.solidMassKilograms + component.liquidMassKilograms;
        const double volume = component.solidVolumeCubicMeters + component.liquidVolumeCubicMeters;
        const auto input = std::format("{} component {}", label, laws[index].component);
        requireSimulationCondition(failures, component.component == laws[index].component, input.c_str());
        requireSimulationNear(failures, input.c_str(), component.liquidMassKilograms / mass, phase.liquidMassFraction,
                              tolerance, "liquid mass fraction");
        requireSimulationNear(failures, input.c_str(), component.liquidVolumeCubicMeters / volume,
                              liquidVolumeFraction(phase), tolerance, "liquid volume fraction");
    };
    check(0, reference.iron);
    check(1, reference.silicate);
}

void compareShells(int& failures, const Path& path, const Profile& coarse, const Profile& fine,
                   const hydrostatic::RadialSolution& solution) {
    const double centralVolume =
        occupiedPoint(path.isentrope, fine.front().pressurePascals).specificVolumeCubicMetersPerKilogram;
    const double coarseVolume =
        occupiedPoint(path.isentrope, coarse.front().pressurePascals).specificVolumeCubicMetersPerKilogram;
    const auto count = solution.shells.size();
    const double square = 1. / static_cast<double>(count * count);
    for (const auto& shell : solution.shells) {
        const double fraction = std::midpoint(shell.innerMassFraction, shell.outerMassFraction);
        const double pressure = pressureAt(fine, fraction, centralVolume);
        const auto point = occupiedPoint(path.isentrope, pressure);
        const auto label = std::format("{} kg Fe={} s={} J/(kg K) {} shells q={:.10g}", solution.massKilograms,
                                       path.isentrope.ironMassFraction,
                                       path.isentrope.specificEntropyJoulesPerKilogramKelvin, count, fraction);
        const auto actual = thermodynamics::evaluateAtPressureAndTemperature(
            shell.components, laws, shell.pressurePascals, shell.temperatureKelvin,
            {.internalEnergyJoules = shell.internalEnergyJoules});
        if (!actual) {
            throw std::runtime_error(label + " | " + actual.error().reason);
        }
        const double mass = shell.components.at(0).kilograms + shell.components.at(1).kilograms;
        requireSimulationNear(failures, label.c_str(), pressureAt(coarse, fraction, coarseVolume), pressure, 5.e4,
                              "Pa reference");
        requireSimulationNear(failures, label.c_str(), shell.pressurePascals, pressure, 2.e11 * square, "Pa");
        requireSimulationNear(failures, label.c_str(), shell.temperatureKelvin, point.temperatureKelvin, 6000 * square,
                              "K");
        requireSimulationNear(failures, label.c_str(), mass / shell.volumeCubicMeters,
                              1 / point.specificVolumeCubicMetersPerKilogram, 14000 * square, "kg/m^3");
        requireSimulationNear(failures, label.c_str(), shell.internalEnergyJoules / mass,
                              point.specificInternalEnergyJoulesPerKilogram, 2.e7 * square, "J/kg");
        checkPhases(failures, label, *actual, point, 4. * square);
    }
}
} // namespace

void checkIsobars(int& failures, const Path& path) {
    const auto& isentrope = path.isentrope;
    const std::array<world::ComponentMass, 2> components{
        {{thermodynamics::ironComponent, isentrope.ironMassFraction},
         {thermodynamics::forsteriteComponent, isentrope.silicateMassFraction}}};
    const auto probe = [&](double pressure) {
        const auto expected = occupiedPoint(isentrope, pressure);
        const auto actual = thermodynamics::evaluateAtPressureAndEntropy(
            components, laws, pressure, isentrope.specificEntropyJoulesPerKilogramKelvin);
        if (!actual) {
            throw std::runtime_error(actual.error().reason);
        }
        const auto label = std::format("Fe={} s={} J/(kg K) {:.14g} Pa", isentrope.ironMassFraction,
                                       isentrope.specificEntropyJoulesPerKilogramKelvin, pressure);
        requireSimulationNear(failures, label.c_str(), actual->temperatureKelvin, expected.temperatureKelvin, 1.e-6,
                              "K");
        requireSimulationNear(failures, label.c_str(), actual->densityKilogramsPerCubicMeter,
                              1 / expected.specificVolumeCubicMetersPerKilogram, 1.e-6, "kg/m^3");
        requireSimulationNear(failures, label.c_str(), actual->internalEnergyJoules,
                              expected.specificInternalEnergyJoulesPerKilogram, .001, "J/kg");
        requireSimulationNear(failures, label.c_str(), actual->specificEntropyJoulesPerKilogramKelvin,
                              isentrope.specificEntropyJoulesPerKilogramKelvin, 1.e-9, "J/(kg K)");
        checkPhases(failures, label, *actual, expected, 1.e-10);
    };
    probe(1.e5);
    for (const auto boundary : path.breaksPascals) {
        if (boundary > 0) {
            probe(boundary - 1.e6);
            probe(boundary + 1.e6);
        }
    }
    probe(170.e9);
}

void compareRadial(int& failures, const Path& path, const Profile& coarse, const Profile& fine,
                   initialPlanet::Parameters parameters) {
    double previousPressureError = 1.e11;
    double previousRadiusError = 1.e6;
    for (const auto count : {16U, 64U, 128U}) {
        const auto label = initialControls::describe(parameters, count);
        const auto solution = hydrostatic::solveRadial(initialControls::prepareControl(parameters, count));
        if (!solution) {
            throw std::runtime_error(label + " | " + solution.error().reason);
        }
        const double square = 1. / (count * count);
        const auto& surface = fine.back();
        const double centralPressure = fine.front().pressurePascals;
        requireSimulationNear(failures, label.c_str(), solution->centralPressurePascals, centralPressure,
                              std::min(previousPressureError / 2, 1.3e11 * square), "Pa");
        requireSimulationNear(failures, label.c_str(), solution->radiusMeters, surface.radiusMeters,
                              std::min(previousRadiusError / 2, 5.e6 * square), "m");
        requireSimulationNear(failures, label.c_str(), solution->internalEnergyJoules, surface.internalEnergyJoules,
                              1.5 * square * std::abs(surface.internalEnergyJoules), "J internal");
        requireSimulationNear(failures, label.c_str(), solution->gravitationalEnergyJoules,
                              surface.gravitationalEnergyJoules,
                              .4 * square * std::abs(surface.gravitationalEnergyJoules), "J gravitational");
        requireSimulationCondition(failures,
                                   solution->shells.size() == count &&
                                       solution->shells.back().outerPressurePascals == 0 &&
                                       solution->shells.back().pressurePascals > 0,
                                   (label + " free face and occupied interior").c_str());
        previousPressureError = std::abs(solution->centralPressurePascals - centralPressure);
        previousRadiusError = std::abs(solution->radiusMeters - surface.radiusMeters);
        compareShells(failures, path, coarse, fine, *solution);
    }
}
} // namespace derivean::simulation::test::initialReference
