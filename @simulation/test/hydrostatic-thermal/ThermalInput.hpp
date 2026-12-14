#pragma once
#include "hydrostatic-material/fn/Material.hpp"
#include "hydrostatic-reference/ThermalReference.hpp"
#include "hydrostatic/schema/RadialInput.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"

namespace derivean::simulation::test::hydrostaticReference {
inline hydrostatic::RadialInput thermalInput(Profile profile, std::size_t shellCount) {
    using thermodynamics::forsteriteComponent;
    using thermodynamics::ironComponent;
    constexpr auto spacing = hydrostatic::ShellSpacing::uniformCubeRootMass;
    hydrostatic::RadialInput input{.inventory = {{ironComponent, massKilograms}},
                                   .layers = {{.outerMassFraction = 1,
                                               .shellCount = shellCount,
                                               .components = {{ironComponent, 1}},
                                               .temperatureKelvin = temperatureKelvin(profile),
                                               .spacing = spacing}},
                                   .material = hydrostatic::evaluateMaterial,
                                   .initialCentralPressurePascals = 4.e9,
                                   .maximumIterations = 128,
                                   .relativeTolerance = 1.e-12};
    if (profile == Profile::layered) {
        input.inventory = {{ironComponent, 6.5e21}, {forsteriteComponent, 3.5e21}};
        input.layers.front().outerMassFraction = 0.5;
        input.layers.front().shellCount = shellCount / 2;
        input.layers.push_back({.outerMassFraction = 1,
                                .shellCount = shellCount - shellCount / 2,
                                .components = {{ironComponent, 0.3}, {forsteriteComponent, 0.7}},
                                .temperatureKelvin = temperatureKelvin(profile),
                                .spacing = spacing});
    }
    return input;
}
} // namespace derivean::simulation::test::hydrostaticReference
