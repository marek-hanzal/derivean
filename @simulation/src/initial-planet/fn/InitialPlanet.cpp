#include "initial-planet/fn/InitialPlanet.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "hydrostatic/fn/ShellMechanics.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <array>
#include <cmath>
#include <cstdint>
#include <format>
#include <limits>
#include <new>
#include <utility>

namespace derivean::simulation::initialPlanet {
using thermodynamics::ThermodynamicError;
using thermodynamics::ThermodynamicFailure;

std::expected<hydrostatic::RadialInput, ThermodynamicError> prepare(Parameters parameters, std::size_t shellCount) try {
    using enum ThermodynamicFailure;
    if (shellCount < 2) {
        return std::unexpected(ThermodynamicError{
            invalidInput,
            std::format("Year-zero temperature profile requires at least two shells, got {}", shellCount)});
    }
    if (shellCount > std::numeric_limits<std::uint32_t>::max()) {
        return std::unexpected(ThermodynamicError{invalidInput, "More shells than addressable material points"});
    }
    const auto [massKilograms, ironMassFraction, silicateMassFraction, potentialTemperatureKelvin] = parameters;
    if (!(massKilograms > 0 && std::isfinite(massKilograms))) {
        return std::unexpected(ThermodynamicError{invalidInput, "Require positive finite planet mass in kg"});
    }
    if (!(potentialTemperatureKelvin >= 1.0 && std::isfinite(potentialTemperatureKelvin))) {
        return std::unexpected(
            ThermodynamicError{invalidInput, "Require finite potential temperature >= 1 K for an isentropic planet"});
    }
    if (!(ironMassFraction >= 0 && ironMassFraction <= 1 && silicateMassFraction >= 0 && silicateMassFraction <= 1 &&
          ironMassFraction + silicateMassFraction == 1)) {
        return std::unexpected(ThermodynamicError{
            invalidInput, std::format("Fe and Mg₂SiO₄ mass fractions must be in [0, 1] and sum to one, got {} and {}",
                                      ironMassFraction, silicateMassFraction)});
    }

    hydrostatic::RadialInput input{
        .inventory = {},
        .layers = {{.outerMassFraction = 1,
                    .shellCount = shellCount,
                    .components = {{thermodynamics::ironComponent, ironMassFraction},
                                   {thermodynamics::forsteriteComponent, silicateMassFraction}},
                    .temperatureKelvin = potentialTemperatureKelvin,
                    .spacing = hydrostatic::ShellSpacing::uniformCubeRootMass}},
        .material = hydrostatic::evaluateMaterial,
        .initialCentralPressurePascals = 0,
        .maximumIterations = 128,
        .relativeTolerance = 1.e-12};
    auto& layer = input.layers.front();
    input.inventory.reserve(layer.components.size());
    for (const auto& [component, fraction] : layer.components) {
        const double kilograms = massKilograms * fraction;
        if (fraction > 0 && kilograms == 0) {
            return std::unexpected(ThermodynamicError{numericalFailure, "Component mass underflow in kg", {component}});
        }
        input.inventory.push_back({component, kilograms});
    }
    const double inventoryKilograms = world::componentMassKilograms(input.inventory);
    // Allow rounding the input sum to one, the products and the addition. Never rescale either component.
    if (!(std::abs(inventoryKilograms - massKilograms) <= 2 * std::numeric_limits<double>::epsilon() * massKilograms)) {
        return std::unexpected(
            ThermodynamicError{numericalFailure, "Component masses do not recover planet mass in kg"});
    }

    const std::array laws{thermodynamics::ironLaw(), thermodynamics::forsteriteLaw()};
    const auto reference =
        thermodynamics::evaluateAtPressureAndTemperature(input.inventory, laws, 0, potentialTemperatureKelvin, {},
                                                         thermodynamics::EvaluationPurpose::condensedReference);
    if (!reference) {
        auto error = reference.error();
        error.reason = std::format("Year-zero reference at 0 Pa and {} K for {} kg Fe and {} kg Mg₂SiO₄. {}",
                                   potentialTemperatureKelvin, input.inventory[0].kilograms,
                                   input.inventory[1].kilograms, error.reason);
        return std::unexpected(std::move(error));
    }
    layer.specificEntropyJoulesPerKilogramKelvin = reference->specificEntropyJoulesPerKilogramKelvin;

    // Apply the S06 shell integral to a uniform sphere only for the first pressure trial (docs/initial-planet.md).
    const double radiusMeters = std::cbrt(reference->volumeCubicMeters / hydrostatic::sphereVolumeFactor);
    input.initialCentralPressurePascals = hydrostatic::pressureRisePascals(
        0, radiusMeters, 0, reference->volumeCubicMeters, reference->densityKilogramsPerCubicMeter);
    if (!(input.initialCentralPressurePascals > 0 && std::isfinite(input.initialCentralPressurePascals))) {
        return std::unexpected(ThermodynamicError{numericalFailure, "Unrepresentable initial central pressure in Pa"});
    }
    return input;
} catch (const std::bad_alloc&) {
    return std::unexpected(ThermodynamicError{ThermodynamicFailure::numericalFailure, "Scenario allocation failed"});
}
} // namespace derivean::simulation::initialPlanet
