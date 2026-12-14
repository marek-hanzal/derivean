#include "hydrostatic/fn/Radial.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace derivean::simulation::hydrostatic {
namespace {
// Binary64 rounding allowance for a difference of boundaries, two products, compensated sums and comparison.
constexpr double inventoryRoundoff = 16 * std::numeric_limits<double>::epsilon();

std::unexpected<RadialError> invalidInput(std::string reason) {
    return std::unexpected(RadialError{RadialFailure::invalidInput, std::move(reason)});
}

std::string validateLayer(RadialLayer& layer, double innerFraction, std::span<const world::ComponentMass> inventory) {
    if (!(innerFraction < layer.outerMassFraction && layer.outerMassFraction <= 1) || !layer.shellCount) {
        return "Layers require increasing mass fractions through one and a positive shell count";
    }
    if (!(layer.temperatureKelvin > 0) || !std::isfinite(layer.temperatureKelvin) ||
        (layer.specificInternalEnergyJoulesPerKilogram &&
         !std::isfinite(*layer.specificInternalEnergyJoulesPerKilogram))) {
        return "Require finite positive temperature in K and finite optional energy in J/kg";
    }
    if (layer.specificEntropyJoulesPerKilogramKelvin &&
        (!std::isfinite(*layer.specificEntropyJoulesPerKilogramKelvin) ||
         layer.specificInternalEnergyJoulesPerKilogram || !layer.liquidMassFractions.empty())) {
        return "Require finite entropy in J/(kg K) without prescribed energy or phase fractions";
    }
    std::ranges::sort(layer.components, {}, &ComponentFraction::component);
    world::CompensatedSum sum;
    std::optional<std::uint32_t> previous;
    for (const auto& [component, fraction] : layer.components) {
        if (previous == component || !(fraction >= 0 && fraction <= 1) ||
            !std::ranges::binary_search(inventory, component, {}, &world::ComponentMass::component)) {
            return std::format("Duplicate, unknown or invalid component fraction for {}", component);
        }
        world::accumulate(sum, fraction);
        previous = component;
    }
    if (std::abs(world::combined(sum) - 1) > inventoryRoundoff) {
        return "Component mass fractions must sum to one in each layer";
    }
    std::ranges::sort(layer.liquidMassFractions, {}, &thermodynamics::LiquidMassFraction::component);
    previous.reset();
    for (const auto& [component, fraction] : layer.liquidMassFractions) {
        const auto found = std::ranges::find(layer.components, component, &ComponentFraction::component);
        if (found == layer.components.end() || !found->massFraction || previous == component ||
            !(fraction >= 0 && fraction <= 1)) {
            return std::format("Invalid liquid mass fraction constraint for component {}", component);
        }
        previous = component;
    }
    return {};
}

double boundary(const RadialLayer& layer, double start, std::size_t end) {
    const double position = static_cast<double>(end) / static_cast<double>(layer.shellCount);
    switch (layer.spacing) {
    case ShellSpacing::uniformMass:
        return std::lerp(start, layer.outerMassFraction, position);
    case ShellSpacing::uniformCubeRootMass: {
        const double root = std::lerp(std::cbrt(start), std::cbrt(layer.outerMassFraction), position);
        return end == layer.shellCount ? layer.outerMassFraction : root * root * root;
    }
    case ShellSpacing::refinedBoundaries: {
        // Integral of 60 x² (1-x)³. Evaluate from the near end to retain thin shells.
        const double cube = position * position * position;
        if (position <= 0.5) {
            return std::lerp(start, layer.outerMassFraction,
                             cube * (20 + position * (-45 + position * (36 - 10 * position))));
        }
        const double complement = 1 - position;
        const double square = complement * complement;
        return std::lerp(layer.outerMassFraction, start, square * square * (1 + position * (4 + 10 * position)));
    }
    }
    return std::numeric_limits<double>::quiet_NaN();
}

std::expected<void, RadialError> populateShells(RadialIteration& iteration) {
    const auto& input = iteration.input;
    auto& solution = iteration.solution;
    std::vector<world::CompensatedSum> totals(input.inventory.size());
    world::CompensatedSum mass;
    double inner = 0;
    for (const auto& layer : input.layers) {
        const double start = inner;
        for (std::size_t index = 0; index < layer.shellCount; ++index) {
            const double outer = boundary(layer, start, index + 1);
            const double middle = std::midpoint(inner, outer);
            if (!(inner < middle && middle < outer && outer <= layer.outerMassFraction)) {
                return std::unexpected(RadialError{RadialFailure::invalidInput, "Unresolvable mass subdivision", inner,
                                                   layer.outerMassFraction, 0, layer.temperatureKelvin});
            }
            auto& shell = solution.shells.emplace_back();
            shell.innerMassFraction = inner;
            shell.outerMassFraction = outer;
            shell.temperatureKelvin = layer.temperatureKelvin;
            const double shellMass = (outer - inner) * solution.massKilograms;
            shell.components.reserve(layer.components.size());
            for (const auto& [component, fraction] : layer.components) {
                if (fraction == 0) {
                    continue;
                }
                const double kilograms = shellMass * fraction;
                if (!(kilograms > 0)) {
                    return invalidInput("Component mass underflow in kg");
                }
                const auto found =
                    std::ranges::lower_bound(input.inventory, component, {}, &world::ComponentMass::component);
                world::accumulate(totals[found - input.inventory.begin()], kilograms);
                shell.components.push_back({component, kilograms});
            }
            world::accumulate(mass, world::componentMassKilograms(shell.components));
            // Uniform-density shape only for the initial pressure, written without subtracting nearly equal roots.
            const double root = std::cbrt(middle);
            shell.pressurePascals =
                input.initialCentralPressurePascals * ((1 - middle) * (1 + root) / (1 + root + root * root));
            if (!(shell.pressurePascals > 0 && std::isfinite(shell.pressurePascals))) {
                return invalidInput("Unrepresentable initial shell pressure in Pa");
            }
            inner = outer;
        }
    }
    auto& diagnostics = solution.diagnostics;
    diagnostics.relativeMassError = std::abs(world::combined(mass) - solution.massKilograms) / solution.massKilograms;
    for (std::size_t index = 0; index < totals.size(); ++index) {
        const double prescribed = input.inventory[index].kilograms;
        const double measured = world::combined(totals[index]);
        if (measured == prescribed) {
            continue;
        }
        const double residual =
            prescribed > 0 ? std::abs(measured - prescribed) / prescribed : std::numeric_limits<double>::infinity();
        if (!std::isfinite(residual) || residual > diagnostics.maximumRelativeComponentMassError) {
            diagnostics.maximumRelativeComponentMassError = residual;
        }
    }
    // Pressure sweeps cannot improve the fixed inventory.
    const double massTolerance = std::min(inventoryRoundoff, input.relativeTolerance);
    if (!(diagnostics.relativeMassError <= massTolerance &&
          diagnostics.maximumRelativeComponentMassError <= massTolerance)) {
        return std::unexpected(RadialError{RadialFailure::invalidInput,
                                           "Layer profile disagrees with component inventory in kg", 0, 1, 0, 0,
                                           diagnostics});
    }
    return {};
}
} // namespace

std::expected<RadialIteration, RadialError> initializeRadial(RadialInput input) try {
    if (!input.material || !input.maximumIterations || !(input.relativeTolerance > 0 && input.relativeTolerance < 1) ||
        !(input.initialCentralPressurePascals > 0 && std::isfinite(input.initialCentralPressurePascals))) {
        return invalidInput(
            "Require material law, positive iteration limit, tolerance in (0,1) and finite positive pressure in Pa");
    }
    std::ranges::sort(input.inventory, {}, &world::ComponentMass::component);
    const double massKilograms = world::componentMassKilograms(input.inventory);
    if (!(massKilograms > 0 && std::isfinite(massKilograms)) ||
        std::ranges::any_of(input.inventory,
                            [](const auto& component) {
                                return component.kilograms < 0;
                            }) ||
        std::ranges::adjacent_find(input.inventory, {}, &world::ComponentMass::component) != input.inventory.end()) {
        return invalidInput("Require distinct components with nonnegative kilograms and finite positive total mass");
    }
    double inner = 0;
    std::size_t count = 0;
    for (auto& layer : input.layers) {
        if (auto reason = validateLayer(layer, inner, input.inventory); !reason.empty()) {
            return std::unexpected(RadialError{RadialFailure::invalidInput, std::move(reason), inner,
                                               layer.outerMassFraction, 0, layer.temperatureKelvin});
        }
        if (layer.shellCount > std::numeric_limits<std::uint32_t>::max() - count) {
            return invalidInput("More shells than addressable material points");
        }
        count += layer.shellCount;
        inner = layer.outerMassFraction;
    }
    if (inner != 1) {
        return invalidInput("Profile must cover all mass through one");
    }
    RadialIteration iteration{std::move(input), {}};
    iteration.solution.massKilograms = massKilograms;
    iteration.solution.shells.reserve(count);
    if (auto result = populateShells(iteration); !result) {
        return std::unexpected(std::move(result.error()));
    }
    return iteration;
} catch (const std::bad_alloc&) {
    return std::unexpected(RadialError{RadialFailure::numericalFailure, "Radial allocation failed"});
} catch (const std::length_error&) {
    return invalidInput("Radial allocation exceeds storage capacity");
}
} // namespace derivean::simulation::hydrostatic
