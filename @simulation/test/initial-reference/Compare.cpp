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

auto componentLaws() {
    return std::array{thermodynamics::ironLaw(), thermodynamics::forsteriteLaw()};
}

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
    constexpr std::array keys{thermodynamics::ironComponent, thermodynamics::forsteriteComponent};
    const auto check = [&](std::size_t index, const PhaseProperties& phase) {
        const auto& component = actual.components.at(index);
        const double mass = component.solidMassKilograms + component.liquidMassKilograms;
        const double volume = component.solidVolumeCubicMeters + component.liquidVolumeCubicMeters;
        const auto input = std::format("{} component {}", label, keys[index]);
        requireSimulationCondition(failures, component.component == keys[index], input.c_str());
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
    const auto laws = componentLaws();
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
        requireSimulationNear(failures, label.c_str(), shell.temperatureKelvin, point.temperatureKelvin, 4000 * square,
                              "K");
        requireSimulationNear(failures, label.c_str(), mass / shell.volumeCubicMeters,
                              1 / point.specificVolumeCubicMetersPerKilogram, 3000 * square, "kg/m^3");
        requireSimulationNear(failures, label.c_str(), shell.internalEnergyJoules / mass,
                              point.specificInternalEnergyJoulesPerKilogram, 9.e6 * square, "J/kg");
        requireSimulationNear(failures, label.c_str(), actual->specificEntropyJoulesPerKilogramKelvin,
                              path.isentrope.specificEntropyJoulesPerKilogramKelvin, 1.e-9, "J/(kg K)");
        checkPhases(failures, label, *actual, point, 2.5 * square);
    }
}
} // namespace

void checkIsobars(int& failures, const Path& path) {
    const auto laws = componentLaws();
    const auto& isentrope = path.isentrope;
    const std::array<world::ComponentMass, 2> components{
        {{thermodynamics::ironComponent, isentrope.ironMassFraction},
         {thermodynamics::forsteriteComponent, isentrope.silicateMassFraction}}};
    const auto atPressure = [&](double pressure) {
        return thermodynamics::evaluateAtPressureAndEntropy(components, laws, pressure,
                                                            isentrope.specificEntropyJoulesPerKilogramKelvin);
    };
    const auto probe = [&](double pressure) {
        const auto expected = occupiedPoint(isentrope, pressure);
        const auto actual = atPressure(pressure);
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
        const auto recovered = thermodynamics::recoverFromVolumeAndEnergy(components, laws, actual->volumeCubicMeters,
                                                                          actual->internalEnergyJoules);
        if (!recovered) {
            throw std::runtime_error(label + " | " + recovered.error().reason);
        }
        requireSimulationNear(failures, label.c_str(), recovered->pressurePascals, pressure, .05, "Pa recovered");
        requireSimulationNear(failures, label.c_str(), recovered->temperatureKelvin, expected.temperatureKelvin, 1.e-6,
                              "K recovered");
        return expected;
    };
    const auto reject = [&](double pressure) {
        const auto result = atPressure(pressure);
        const auto label =
            std::format("Fe={} s={} J/(kg K) outside occupied coverage at {} Pa", isentrope.ironMassFraction,
                        isentrope.specificEntropyJoulesPerKilogramKelvin, pressure);
        requireSimulationCondition(
            failures, !result && result.error().failure == thermodynamics::ThermodynamicFailure::unsupportedState,
            label.c_str());
    };
    const double surfaceLimit = surfacePressureLimit(isentrope);
    reject(surfaceLimit - .1);
    probe(surfaceLimit + .1);
    probe(1.e5);
    for (double intersection : {5.360282531469134e9, 7.345338843342637e9, 79.68363932458019e9}) {
        for (double offset : {-2., 0., 2.}) {
            probe(intersection + offset);
        }
    }
    for (const auto boundary : path.breaksPascals) {
        if (boundary > 0) {
            probe(boundary - 1.e6);
            probe(boundary + 1.e6);
        }
    }
    probe(170.e9);
    reject(std::nextafter(170.e9, 171.e9));

    // The Mg2SiO4 solid transition meets its solidus here. Test the finite inventory between its two limits.
    constexpr double intersection = 140179993053.6;
    const auto outer = probe(intersection - 1);
    const auto inner = probe(intersection + 1);
    const double volume =
        std::midpoint(outer.specificVolumeCubicMetersPerKilogram, inner.specificVolumeCubicMetersPerKilogram);
    const double energy =
        std::midpoint(outer.specificInternalEnergyJoulesPerKilogram, inner.specificInternalEnergyJoulesPerKilogram);
    const auto average = thermodynamics::recoverFromVolumeAndEnergy(components, laws, volume, energy);
    const auto label = std::format("Mg2SiO4 intersection at {} Pa, {} m^3, {} J", intersection, volume, energy);
    requireSimulationCondition(failures, average.has_value(), label.c_str());
    if (!average) {
        return;
    }
    requireSimulationNear(failures, label.c_str(), average->pressurePascals, intersection, .05, "Pa");
    requireSimulationCondition(
        failures, average->volumeCubicMeters == volume && average->internalEnergyJoules == energy, label.c_str());
    if (outer.silicateCoexistence && inner.silicateCoexistence) {
        const double fraction = average->components.back().liquidMassKilograms / isentrope.silicateMassFraction;
        requireSimulationCondition(
            failures,
            outer.specificVolumeCubicMetersPerKilogram > inner.specificVolumeCubicMetersPerKilogram &&
                outer.silicate.liquidMassFraction < fraction && fraction < inner.silicate.liquidMassFraction,
            (label + " interior split").c_str());
        requireSimulationNear(failures, label.c_str(), average->specificEntropyJoulesPerKilogramKelvin,
                              isentrope.specificEntropyJoulesPerKilogramKelvin, 1.e-9, "J/(kg K)");
    }
}

void compareRadial(int& failures, const Path& path, const Profile& coarse, const Profile& fine,
                   initialPlanet::Parameters parameters) {
    double previousPressureError = 1.e11;
    double previousRadiusError = 1.e6;
    for (const auto count : {4U, 8U, 16U, 64U, 128U}) {
        const auto label = initialControls::describe(parameters, count);
        const auto solution = hydrostatic::solveRadial(initialControls::prepareControl(parameters, count));
        if (!solution) {
            throw std::runtime_error(label + " | " + solution.error().reason);
        }
        const double square = 1. / (count * count);
        const auto& surface = fine.back();
        const double centralPressure = fine.front().pressurePascals;
        const auto centralPoint = occupiedPoint(path.isentrope, centralPressure);
        const auto trialCenter = occupiedPoint(path.isentrope, solution->centralPressurePascals);
        requireSimulationNear(failures, label.c_str(), trialCenter.temperatureKelvin, centralPoint.temperatureKelvin,
                              4000 * square, "K central");
        requireSimulationNear(failures, label.c_str(), solution->centralPressurePascals, centralPressure,
                              std::min(previousPressureError / 2, 1.3e11 * square), "Pa");
        requireSimulationNear(failures, label.c_str(), solution->massKilograms, parameters.massKilograms,
                              4.e-15 * parameters.massKilograms, "kg");
        requireSimulationNear(failures, label.c_str(), solution->volumeCubicMeters,
                              4 * std::numbers::pi / 3 * std::pow(surface.radiusMeters, 3),
                              2.5 * square * solution->volumeCubicMeters, "m^3");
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
        // Coarse shell errors can cancel in the total volume. Check contraction on the 16, 64, 128 series.
        if (count >= 16) {
            previousPressureError = std::abs(solution->centralPressurePascals - centralPressure);
            previousRadiusError = std::abs(solution->radiusMeters - surface.radiusMeters);
        }
        compareShells(failures, path, coarse, fine, *solution);
    }
}
} // namespace derivean::simulation::test::initialReference
