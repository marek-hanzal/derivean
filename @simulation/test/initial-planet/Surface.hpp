#pragma once
#include "SimulationTestSupport.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "hydrostatic/schema/RadialSolution.hpp"
#include "initial-planet/ControlInputs.hpp"
#include "initial-planet/Measurements.hpp"
#include "isentropic/fn/Isentropic.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <numbers>
#include <numeric>

namespace derivean::simulation::test::initialControls {
// docs/thermal-limits.md with the solved volume radius, applied only to the spherical calculation.
inline double surfaceMassCeiling(const hydrostatic::RadialSolution& solution, double pressurePascals) {
    const double massPerSquareMeter = solution.massKilograms / (solution.radiusMeters * solution.radiusMeters);
    const double scale = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                         massPerSquareMeter * massPerSquareMeter / (8 * std::numbers::pi);
    const double ratio = pressurePascals / scale;
    return solution.massKilograms * ratio / (1 + std::sqrt(1 - ratio));
}

inline void checkSurface(int& failures, const std::string& inputs, const hydrostatic::RadialInput& input,
                         const hydrostatic::RadialSolution& solution) {
    const auto& layer = input.layers.at(0);
    const double entropy = layer.specificEntropyJoulesPerKilogramKelvin.value();
    const std::array laws{thermodynamics::ironLaw(), thermodynamics::forsteriteLaw()};
    const auto center =
        thermodynamics::evaluateAtPressureAndEntropy(input.inventory, laws, solution.centralPressurePascals, entropy);
    const auto reference = thermodynamics::evaluateAtPressureAndTemperature(
        input.inventory, laws, 0, layer.temperatureKelvin, {}, thermodynamics::EvaluationPurpose::condensedReference);
    if (!center || !reference) {
        throw std::runtime_error(inputs + " | " + (center ? reference.error().reason : center.error().reason));
    }
    requireSimulationNear(failures, (inputs + " center").c_str(), center->specificEntropyJoulesPerKilogramKelvin,
                          entropy, 1.e-9, "J/(kg K)");
    if (currentTest.verbose) {
        reportSample(inputs + " center limit", 0, *center, solution.massKilograms);
        reportSample(inputs + " condensed reference", 1, *reference, solution.massKilograms);
    }
    const auto covered = [&](double pressurePascals) {
        const auto state =
            thermodynamics::evaluateAtPressureAndEntropy(input.inventory, laws, pressurePascals, entropy);
        if (!state && state.error().failure != thermodynamics::ThermodynamicFailure::unsupportedState) {
            throw std::runtime_error(std::format("{} | {} Pa, {}", inputs, pressurePascals, state.error().reason));
        }
        return state.has_value();
    };
    // JANAF Fe-008 rows 2400 and 2500 K at 0.1 MPa. The isentrope is slightly hotter at finite pressure.
    if (layer.temperatureKelvin != 2400 && layer.temperatureKelvin != 2500) {
        throw std::runtime_error(inputs + " | No JANAF pressure control for this reference");
    }
    const double referencePressure = std::pow(10., 5. + (layer.temperatureKelvin == 2400 ? -1.822 : -1.505));
    double rejected = referencePressure - 1;
    double admitted = referencePressure + 1;
    requireSimulationCondition(
        failures, !covered(0) && !covered(rejected) && covered(admitted) && covered(100000.),
        std::format("{} | S04 pressure coverage around {} Pa and at 1 bar", inputs, referencePressure).c_str());
    for (unsigned step = 0; step < 16; ++step) {
        const double pressure = std::midpoint(rejected, admitted);
        if (covered(pressure)) {
            admitted = pressure;
        } else {
            rejected = pressure;
        }
    }
    const double affectedKilograms = surfaceMassCeiling(solution, admitted);
    const double comparisonKilograms = surfaceMassCeiling(solution, 100000.);
    const auto& outer = solution.shells.back();
    const double outerKilograms = outer.components.at(0).kilograms + outer.components.at(1).kilograms;
    requireSimulationCondition(
        failures,
        solution.massKilograms / solution.volumeCubicMeters >= 2000 && outer.pressurePascals > 100000 &&
            affectedKilograms > 0 && affectedKilograms < comparisonKilograms && comparisonKilograms < outerKilograms,
        std::format("{} | last sample {} Pa, unresolved band <= {} kg, 1 bar band <= {} kg, shell {} kg", inputs,
                    outer.pressurePascals, affectedKilograms, comparisonKilograms, outerKilograms)
            .c_str());
    if (currentTest.verbose) {
        std::printf(
            "[surface] %s | rejected %.9f Pa admitted %.9f Pa bound %.12g kg, 1 bar %.12g kg, last shell %.12g kg\n",
            inputs.c_str(), rejected, admitted, affectedKilograms, comparisonKilograms, outerKilograms);
    }
}
} // namespace derivean::simulation::test::initialControls
