#pragma once
#include "SimulationTestSupport.hpp"
#include "hydrostatic/schema/RadialSolution.hpp"
#include "initial-planet/ControlInputs.hpp"
#include "initial-planet/Measurements.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"

namespace derivean::simulation::test::initialControls {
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
    const auto surface = thermodynamics::evaluateAtPressureAndEntropy(input.inventory, laws, 0.0, entropy);
    const auto oneBar = thermodynamics::evaluateAtPressureAndEntropy(input.inventory, laws, 100000.0, entropy);
    const auto overPressure = thermodynamics::evaluateAtPressureAndEntropy(
        input.inventory, laws,
        std::nextafter(laws.back().maximumPressurePascals, std::numeric_limits<double>::infinity()), entropy);
    requireSimulationCondition(failures,
                               surface.has_value() && oneBar.has_value() && !overPressure &&
                                   overPressure.error().failure ==
                                       thermodynamics::ThermodynamicFailure::unsupportedState,
                               std::format("{} | vacuum 0 Pa and 1 bar covered, > 1,000 GPa rejected", inputs).c_str());
    if (surface) {
        requireSimulationNear(failures, (inputs + " vacuum surface temperature").c_str(), surface->temperatureKelvin,
                              layer.temperatureKelvin, 1.e-8, "K");
    }
    const auto& outer = solution.shells.back();
    requireSimulationCondition(
        failures, solution.massKilograms / solution.volumeCubicMeters >= 2000.0 && outer.pressurePascals > 100000.0,
        std::format("{} | mean density >= 2000 kg/m^3 and outer shell pressure {} Pa > 1 bar", inputs,
                    outer.pressurePascals)
            .c_str());
}
} // namespace derivean::simulation::test::initialControls
