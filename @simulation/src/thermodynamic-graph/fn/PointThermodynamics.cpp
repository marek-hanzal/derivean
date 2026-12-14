#include "thermodynamic-graph/fn/PointThermodynamics.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "thermodynamic-graph/fn/UniformThermodynamicInput.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <format>

namespace derivean::simulation::thermal {
std::string describePoint(std::uint64_t point, std::span<const world::ComponentMass> components,
                          double volumeCubicMeters, double internalEnergyJoules) {
    auto description = std::format("point {} volume {:.17g} m^3 internal energy {:.17g} J", point, volumeCubicMeters,
                                   internalEnergyJoules);
    for (const auto& mass : components) {
        description += std::format(" component {} {:.17g} kg", mass.component, mass.kilograms);
    }
    return description;
}

namespace {
std::string_view failureName(thermodynamics::ThermodynamicFailure failure) {
    using enum thermodynamics::ThermodynamicFailure;
    switch (failure) {
    case invalidInput:
        return "invalid input";
    case unknownComponent:
        return "unknown component";
    case unsupportedState:
        return "unsupported state";
    case ambiguousState:
        return "ambiguous state";
    case numericalFailure:
        return "numerical failure";
    }
    return "unknown thermodynamic failure";
}

std::expected<thermodynamics::ThermodynamicState, std::string> recoverPoint(
    const PointLaws& laws, std::size_t point, std::span<const world::ComponentMass> components,
    double volumeCubicMeters, double internalEnergyJoules) {
    auto state =
        thermodynamics::recoverFromVolumeAndEnergy(components, laws.value, volumeCubicMeters, internalEnergyJoules);
    if (!state || state->purpose != thermodynamics::EvaluationPurpose::occupiedVolume) {
        auto reason = describePoint(point, components, volumeCubicMeters, internalEnergyJoules);
        if (!state) {
            const auto& error = state.error();
            reason += std::format(" [{}] {}", failureName(error.failure), error.reason);
            for (const auto component : error.components) {
                reason += std::format(" affected component {}", component);
            }
        } else {
            reason += " condensed reference cannot describe an occupied volume";
        }
        return std::unexpected(std::move(reason));
    }
    return std::move(*state);
}

std::expected<void, std::string> recoverStocks(const PointLaws& laws, const OccupiedVolumes& volumes,
                                               std::span<const transfer::TransferStock> stocks,
                                               std::vector<thermodynamics::ThermodynamicState>* states) {
    if (stocks.size() != volumes.value.size()) {
        return std::unexpected(
            std::format("{} point stocks but {} occupied volumes", stocks.size(), volumes.value.size()));
    }
    for (std::size_t point = 0; point < stocks.size(); ++point) {
        const auto& stock = stocks[point];
        if (stock.area != point) {
            return std::unexpected(std::format("stock area {} does not match point {}", stock.area, point));
        }
        const auto& amount = stock.amount;
        auto state = recoverPoint(laws, point, amount.components, volumes.value[point], amount.internalEnergyJoules);
        if (!state) {
            return std::unexpected(std::move(state.error()));
        }
        if (states) {
            states->push_back(std::move(*state));
        }
    }
    return {};
}

template <typename Output, graph::Name name>
std::tuple<Output, Decision<name>> evaluatePoints(const PointLaws& laws, const OccupiedVolumes& volumes,
                                                  std::span<const transfer::TransferStock> stocks) {
    auto states = std::make_shared<std::vector<thermodynamics::ThermodynamicState>>();
    states->reserve(stocks.size());
    if (auto result = recoverStocks(laws, volumes, stocks, states.get()); !result) {
        return std::tuple{Output{}, Decision<name>{{graph::CalculationAction::reject, {}, std::move(result.error())}}};
    }
    return std::tuple{Output{std::move(states)}, Decision<name>{}};
}
} // namespace

std::tuple<BeforeTransfer, Decision<"initialValidity">> evaluateBeforeTransfer(const PointLaws& laws,
                                                                               const OccupiedVolumes& volumes,
                                                                               const PointStocks& initial) {
    return evaluatePoints<BeforeTransfer, "initialValidity">(laws, volumes, initial.value);
}

std::tuple<AfterTransfer, Decision<"settledValidity">> evaluateAfterTransfer(const PointLaws& laws,
                                                                             const OccupiedVolumes& volumes,
                                                                             const PointSettlement& settlement) {
    return evaluatePoints<AfterTransfer, "settledValidity">(laws, volumes, settlement.value.stocks);
}

std::expected<void, std::string> validatePointStocks(const PointLaws& laws, const OccupiedVolumes& volumes,
                                                     std::span<const transfer::TransferStock> stocks) {
    return recoverStocks(laws, volumes, stocks, nullptr);
}

std::expected<void, std::string> validateCandidate(const PointLaws& laws,
                                                   std::span<const world::MaterialPointInput> candidate) {
    for (std::size_t point = 0; point < candidate.size(); ++point) {
        const auto& material = candidate[point];
        if (hasThermodynamicFieldGradients(material.fieldGradients)) {
            return std::unexpected(
                std::format("S04 point {} requires uniform component and internal energy densities", point));
        }
        const auto volume = world::materialVolumeCubicMeters(material.extent);
        auto state = recoverPoint(laws, point, material.components, volume, material.internalEnergyJoules);
        if (!state) {
            return std::unexpected(std::move(state.error()));
        }
    }
    return {};
}
} // namespace derivean::simulation::thermal
