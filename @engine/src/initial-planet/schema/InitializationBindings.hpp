#pragma once
#include "hydrostatic/schema/InitializationBindings.hpp"
#include "initial-equilibrium/fn/Solve.hpp"
#include "initial-planet/fn/RecoverMaterial.hpp"
#include "initial-planet/fn/VerifyBalance.hpp"
#include "initial-planet/fn/VerifyCoverage.hpp"
#include "initial-planet/fn/VerifyEquilibrium.hpp"
#include "initial-planet/schema/Initialization.hpp"
#include "planet-motion/fn/MotionLayout.hpp"

namespace derivean::engine::initialPlanet {
// S06 supplies an independent pressure coverage check. Only the S07 isentrope creates occupied points.
template <class Queue> struct InitializationBindings {
    using State = hydrostatic::InitializationBindings::State;

    simulation::hydrostatic::RadialInput input;
    Queue& queue;
    simulation::initialPlanet::Parameters parameters;
    unsigned surfaceRefinements;
    double emptyMarginMeters;
    double maximumRelativeForceResidual;
    std::stop_token cancellation{};

    mutable simulation::initialEquilibrium::Solution equilibrium{};
    mutable hydrostatic::Initialization result{};
    mutable Balance balance{};

    auto read(std::type_identity<hydrostatic::binding::Initial>, const State&, const execution::Occurrence&) const {
        return hydrostatic::binding::initialize(input);
    }

    std::expected<void, std::string> apply(const hydrostatic::binding::Convergence&, State&,
                                           const execution::Occurrence&) const {
        return {};
    }

    std::expected<void, std::string> apply(const hydrostatic::binding::Next& next, State& state,
                                           const execution::Occurrence& occurrence) const {
        if (!next.value || !next.value->converged ||
            next.value->solution.diagnostics.iterations != occurrence.iteration) {
            return std::unexpected("S07 requires a converged S06 pressure check");
        }
        const auto& radial = next.value->solution;
        if (auto coverage = simulation::initialPlanet::verifyCoverage(parameters, radial); !coverage) {
            return coverage;
        }
        if (cancellation.stop_requested()) {
            return std::unexpected("S07 initialization cancelled");
        }
        auto projected = simulation::initialEquilibrium::solve(parameters, radial.shells.size(), surfaceRefinements,
                                                               emptyMarginMeters, cancellation);
        if (!projected) {
            return std::unexpected(std::move(projected.error()));
        }
        if (auto coverage = simulation::initialPlanet::verifyProfileCoverage(input, projected->radial); !coverage) {
            return coverage;
        }
        equilibrium = std::move(*projected);
        // Keep the solver's point inputs until S01, S04 and the initial forces have been checked.
        state.points = equilibrium.geometry.points;
        if (emptyMarginMeters == 0) {
            std::vector<world::MaterialVolume> extents;
            extents.reserve(state.points.size());
            for (const auto& point : state.points) {
                extents.push_back(point.extent);
            }
            const auto layout = simulation::motion::motionLayout(extents);
            if (!layout) {
                return std::unexpected(layout.error().reason);
            }
            equilibrium.geometry.layout = *layout;
        }
        return {};
    }

    std::expected<void, std::string> validate(const State& before, const State& candidate) const {
        if (!before.points.empty() || candidate.points.empty() ||
            candidate.points.size() != equilibrium.pressurePascalsByPoint.size()) {
            return std::unexpected("S07 requires a complete initial shell assignment");
        }
        return {};
    }

    world::SpatialLayout initialLayout() const {
        return equilibrium.geometry.layout;
    }

    std::expected<void, std::string> verifySource(const std::shared_ptr<const world::MaterialFields>& fields) const {
        auto recovered = recoverMaterial(*fields, equilibrium.geometry.layerByPoint, queue);
        if (!recovered) {
            return std::unexpected("Before exchange. " + recovered.error());
        }
        // Only recovered states enter the instantaneous loads. There is no acoustic step at initialization.
        simulation::motion::MotionMaterial material{std::move(*recovered), {}};
        auto checked = simulation::initialPlanet::verifyEquilibrium(fields, input, equilibrium, material,
                                                                    maximumRelativeForceResidual, cancellation);
        if (!checked) {
            return std::unexpected(std::move(checked.error()));
        }
        auto totals =
            verifyBalance(*fields, input.inventory, equilibrium.occupied, checked->mechanics.potentialEnergyJoules);
        if (!totals) {
            return std::unexpected(std::move(totals.error()));
        }
        balance = *totals;
        result.balance = std::move(*checked);
        result.material = std::move(material.states);
        result.radial = std::move(equilibrium.radial);
        result.layerByPoint = std::move(equilibrium.geometry.layerByPoint);
        return {};
    }

    std::expected<void, std::string> validateInitialMatter(const world::MatterView& matter) const {
        return verifySource(matter->fields);
    }
};
} // namespace derivean::engine::initialPlanet
