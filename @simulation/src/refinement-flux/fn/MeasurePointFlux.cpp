#include "refinement-flux/fn/MeasurePointFlux.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/schema/ExactPosition.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-flux/fn/CheckComponentFlux.hpp"
#include "refinement-flux/schema/AffineFluxChange.hpp"
#include "refinement-flux/schema/FluxKineticState.hpp"
#include "refinement-flux/schema/PointFluxChange.hpp"
#include "refinement-flux/schema/RefinementFluxBasis.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <expected>
#include <string>
#include <utility>

namespace derivean::simulation::transfer::detail {
namespace {
using world::ExactMaterialFieldNumber;
using world::ExactPosition;
using world::MaterialFieldQuantity;

void addGradient(ExactPosition& total, const ExactPosition& gradient) {
    for (std::size_t axis = 0; axis < total.size(); ++axis) {
        total[axis] += gradient[axis];
    }
}

std::expected<void, std::string> measureDensity(FluxKineticState& state, const world::MaterialPointInput& initial,
                                                const RefinementFluxBasis& basis, const PointFluxChange& integrated) {
    ExactPosition gradient;
    for (const auto& component : initial.components) {
        state.mass += world::rationalCoordinate(component.kilograms);
        addGradient(gradient, world::exactMaterialFieldPosition(world::fieldGradient(
                                  initial.fieldGradients, MaterialFieldQuantity::componentMass, component.component)));
    }
    for (const auto& [component, contribution] : integrated.components) {
        const auto position =
            std::ranges::lower_bound(initial.components, component, {}, &world::ComponentMass::component);
        const double mass =
            position != initial.components.end() && position->component == component ? position->kilograms : 0;
        if (auto result = checkComponentFlux(
                contribution, basis, mass,
                world::fieldGradient(initial.fieldGradients, MaterialFieldQuantity::componentMass, component));
            !result) {
            return result;
        }
        state.mass += contribution.amount;
        addGradient(gradient, contribution.gradient);
    }
    if (state.mass <= 0) {
        return std::unexpected("refinement flux leaves an occupied point without mass");
    }
    const ExactMaterialFieldNumber mean = state.mass / basis.geometry.volumeCubicMeters;
    for (std::size_t corner = 0; corner < state.densities.size(); ++corner) {
        state.densities[corner] = mean + world::faceDotProduct(gradient, basis.cornerOffsets[corner]);
    }
    return {};
}
} // namespace

std::expected<FluxKineticState, std::string> measurePointFlux(const world::MaterialPointInput& initial,
                                                              const RefinementFluxBasis& basis,
                                                              const PointFluxChange& integrated) {
    FluxKineticState state;
    if (auto density = measureDensity(state, initial, basis, integrated); !density) {
        return std::unexpected(std::move(density.error()));
    }
    state.momentum = world::exactMaterialFieldPosition(initial.momentumKilogramMetersPerSecond);
    constexpr std::array momentumQuantities{MaterialFieldQuantity::momentumX, MaterialFieldQuantity::momentumY,
                                            MaterialFieldQuantity::momentumZ};
    for (std::size_t axis = 0; axis < state.momentum.size(); ++axis) {
        const auto& contribution = integrated.momentum[axis];
        state.momentum[axis] += contribution.amount;
        auto gradient =
            world::exactMaterialFieldPosition(world::fieldGradient(initial.fieldGradients, momentumQuantities[axis]));
        addGradient(gradient, contribution.gradient);
        const ExactMaterialFieldNumber mean = state.momentum[axis] / basis.geometry.volumeCubicMeters;
        for (std::size_t corner = 0; corner < state.densities.size(); ++corner) {
            auto& density = state.momentumDensities[corner][axis];
            density = mean + world::faceDotProduct(gradient, basis.cornerOffsets[corner]);
            if (state.densities[corner] == 0 && density != 0) {
                return std::unexpected("refinement flux leaves momentum density at a vacuum corner");
            }
        }
    }
    return state;
}

std::expected<void, std::string> checkFluxVacuumEnergy(const world::MaterialPointInput& initial,
                                                       const RefinementFluxBasis& basis,
                                                       const AffineFluxChange& integrated,
                                                       const FluxKineticState& state) {
    if (std::ranges::all_of(state.densities, [](const auto& density) {
            return density != 0;
        })) {
        return {};
    }
    const ExactMaterialFieldNumber mean =
        (world::rationalCoordinate(initial.internalEnergyJoules) + integrated.amount) /
        basis.geometry.volumeCubicMeters;
    auto gradient = world::exactMaterialFieldPosition(
        world::fieldGradient(initial.fieldGradients, MaterialFieldQuantity::internalEnergy));
    addGradient(gradient, integrated.gradient);
    for (std::size_t corner = 0; corner < state.densities.size(); ++corner) {
        if (state.densities[corner] == 0 && mean + world::faceDotProduct(gradient, basis.cornerOffsets[corner]) != 0) {
            return std::unexpected("refinement flux leaves internal energy density at a vacuum corner");
        }
    }
    return {};
}
} // namespace derivean::simulation::transfer::detail
