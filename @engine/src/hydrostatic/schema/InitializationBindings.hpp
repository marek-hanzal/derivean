#pragma once
#include "calculation-execution/schema/Occurrence.hpp"
#include "calculation-execution/schema/WorkingState.hpp"
#include "hydrostatic-balance/fn/Balance.hpp"
#include "hydrostatic-geometry/fn/HydrostaticGeometry.hpp"
#include "hydrostatic-graph/fn/HydrostaticGraph.hpp"
#include "hydrostatic-graph/fn/VerifyProjection.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "hydrostatic/schema/Initialization.hpp"
#include <format>
#include <functional>
#include <span>

namespace derivean::engine::hydrostatic {
namespace binding = simulation::hydrostatic::binding;

// An optional scenario check runs on the private S01 candidate before the store exchanges handles.
using InventoryCheck = std::function<std::expected<void, std::string>(
    const world::MaterialFields&, std::span<const world::ComponentMass>, const simulation::hydrostatic::RadialSolution&,
    double gravitationalEnergyJoules)>;

struct InitializationBindings {
    using State = execution::WorkingState<std::monostate>;
    simulation::hydrostatic::RadialInput input;
    unsigned surfaceRefinements;
    double emptyMarginMeters;
    double maximumRelativeForceResidual;
    InventoryCheck checkInventory{};
    std::stop_token cancellation{};

    // Projection and publication are serial and private to this attempt.
    mutable Initialization result{};
    mutable world::SpatialLayout layout{};

    std::expected<binding::Initial, std::string> read(std::type_identity<binding::Initial>, const State&,
                                                      const execution::Occurrence&) const {
        return binding::initialize(input);
    }

    std::expected<void, std::string> apply(const binding::Next& next, State& state,
                                           const execution::Occurrence& occurrence) const {
        if (!next.value || !next.value->converged ||
            next.value->solution.diagnostics.iterations != occurrence.iteration) {
            return std::unexpected("hydrostatic projection requires a converged graph pass");
        }
        const auto& solution = next.value->solution;
        std::vector<simulation::hydrostatic::GeometryLayer> layers;
        layers.reserve(solution.shells.size());
        for (const auto& shell : solution.shells) {
            layers.push_back({shell.components, shell.volumeCubicMeters, shell.internalEnergyJoules});
        }
        auto geometry =
            simulation::hydrostatic::buildHydrostaticGeometry(layers, surfaceRefinements, emptyMarginMeters);
        if (!geometry) {
            auto& error = geometry.error();
            if (error.layer) {
                error.reason += std::format(" at shell {} {}", *error.layer,
                                            binding::shellLocation(solution.shells.at(*error.layer)));
            }
            return std::unexpected(std::move(error.reason));
        }
        state.points = std::move(geometry->points);
        layout = geometry->layout;
        result.radial = solution;
        result.layerByPoint = std::move(geometry->layerByPoint);
        return {};
    }

    std::expected<void, std::string> apply(const binding::Convergence&, State&, const execution::Occurrence&) const {
        return {};
    }

    std::expected<void, std::string> validate(const State& before, const State& candidate) const {
        if (!before.points.empty() || candidate.points.empty() ||
            candidate.points.size() != result.layerByPoint.size()) {
            return std::unexpected("hydrostatic initialization requires one new inventory with complete shell mapping");
        }
        return {};
    }

    world::SpatialLayout initialLayout() const {
        return layout;
    }

    std::string locate(std::optional<std::size_t> point) const {
        if (!point || *point >= result.layerByPoint.size()) {
            return {};
        }
        return " " + binding::shellLocation(result.radial.shells.at(result.layerByPoint[*point]));
    }

    std::expected<void, std::string> validateInitialMatter(const world::MatterView& matter) {
        auto material = simulation::hydrostatic::recoverMaterialStates(*matter->fields);
        if (!material) {
            const auto& error = material.error();
            return std::unexpected(error.materialError.reason + locate(error.point));
        }
        if (auto verified = validateProjection(matter->fields, *material); !verified) {
            return verified;
        }
        result.material = std::move(*material);
        return {};
    }

    // The projected columns can also be the private source of a subsequent initialization operation.
    std::expected<void, std::string> validateProjection(
        const std::shared_ptr<const world::MaterialFields>& fields,
        std::span<const simulation::thermodynamics::ThermodynamicState> material) const {
        if (auto match = binding::verifyProjection(*fields, material, result.layerByPoint, input, result.radial);
            !match) {
            return match;
        }
        std::vector<double> pressuresPascals;
        pressuresPascals.reserve(material.size());
        for (const auto& state : material) {
            pressuresPascals.push_back(state.pressurePascals);
        }
        auto balance = simulation::hydrostatic::assessHydrostaticBalance(fields, result.layerByPoint, pressuresPascals,
                                                                         maximumRelativeForceResidual, cancellation);
        if (!balance) {
            const auto& error = balance.error();
            auto reason = error.reason;
            if (error.diagnostics) {
                // A failed force comparison already identifies the worst point, residual and requested limit.
                const auto& diagnostics = *error.diagnostics;
                reason += locate(error.point);
                reason += std::format(
                    ", maximum direction error {:.17g} rad, maximum acceleration residual {:.17g} m/s^2",
                    diagnostics.maximumDirectionErrorRadians, diagnostics.maximumResidualMetersPerSecondSquared);
            } else if (error.point && error.otherPoint) {
                // Gravity identifies the pair in order. Points in a common shell share one material location.
                const auto& layers = result.layerByPoint;
                if (layers.at(*error.point) == layers.at(*error.otherPoint)) {
                    reason += locate(error.point);
                } else {
                    reason += std::format(", first{}, second{}", locate(error.point), locate(error.otherPoint));
                }
            } else if (error.point) {
                reason += std::format(" at point {}{}", *error.point, locate(error.point));
            }
            return std::unexpected(std::move(reason));
        }
        if (!balance->mechanics.field || balance->mechanics.field->fields != fields) {
            return std::unexpected("gravity does not belong to the initial inventory");
        }
        if (checkInventory) {
            auto checked =
                checkInventory(*fields, input.inventory, result.radial, balance->mechanics.potentialEnergyJoules);
            if (!checked) {
                return checked;
            }
        }
        result.balance = std::move(*balance);
        return {};
    }
};
} // namespace derivean::engine::hydrostatic
