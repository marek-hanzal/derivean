#include "thermodynamic-graph/fn/PointBalance.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "physical-transfer/fn/ResolveTransfers.hpp"
#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::thermal {
std::expected<double, std::string> minimumEnergyJoules(const PointLaws& laws,
                                                       std::span<const world::ComponentMass> remaining) {
    world::CompensatedSum bound;
    for (const auto& mass : remaining) {
        if (mass.kilograms == 0) {
            continue;
        }
        const auto law = std::ranges::find(laws.value, mass.component, &thermodynamics::ComponentLaw::component);
        if (law == laws.value.end()) {
            return std::unexpected(std::format("missing energy bound for component {}", mass.component));
        }
        if (std::ranges::find(law + 1, laws.value.end(), mass.component, &thermodynamics::ComponentLaw::component) !=
            laws.value.end()) {
            return std::unexpected(std::format("duplicate law for component {}", mass.component));
        }
        const auto specific = law->minimumSpecificInternalEnergyJoulesPerKilogram;
        const double contribution = mass.kilograms * specific;
        if (!(mass.kilograms > 0) || !std::isfinite(contribution) || (specific != 0 && contribution == 0)) {
            return std::unexpected(std::format("invalid energy bound for component {} at {:.17g} kg and {:.17g} J/kg",
                                               mass.component, mass.kilograms, specific));
        }
        world::accumulate(bound, contribution);
    }
    const auto minimum = world::combined(bound);
    if (!std::isfinite(minimum)) {
        return std::unexpected("unrepresentable withdrawal bound in J");
    }
    return minimum;
}

namespace {
std::string describeRequest(const transfer::TransferRequest& request) {
    auto description = std::format(" transfer {} from {} to {} carrying {:.17g} J", request.identity, request.source,
                                   request.recipient, request.amount.internalEnergyJoules);
    for (const auto& mass : request.amount.components) {
        description += std::format(" component {} {:.17g} kg", mass.component, mass.kilograms);
    }
    return description;
}
} // namespace

std::tuple<PointSettlement, Decision<"transferValidity">> settlePointTransfers(const PointLaws& laws,
                                                                               const OccupiedVolumes& volumes,
                                                                               const PointStocks& initial,
                                                                               const PointTransfers& transfers) {
    const auto reject = [](std::string reason) {
        return std::tuple{PointSettlement{},
                          Decision<"transferValidity">{{graph::CalculationAction::reject, {}, std::move(reason)}}};
    };
    if (initial.value.size() != volumes.value.size()) {
        return reject("point balance requires one occupied volume per stock");
    }
    for (std::size_t point = 0; point < initial.value.size(); ++point) {
        const auto area = initial.value[point].area;
        if (area != point) {
            return reject(std::format("stock area {} does not match point {}", area, point));
        }
    }
    const auto minimum = [&](std::uint64_t area,
                             std::span<const world::ComponentMass> remaining) -> std::expected<double, std::string> {
        auto result = minimumEnergyJoules(laws, remaining);
        if (!result) {
            return std::unexpected(std::format("point {} {}", area, result.error()));
        }
        return result;
    };

    // The initial and final nodes check the endpoints. Every earlier settlement must also be valid
    // before resolveTransfers can spend it at a later position of the same interval.
    bool firstPosition = true;
    const auto allocate =
        [&](std::span<const transfer::TransferStock> stocks,
            std::span<const transfer::TransferRequest> requests) -> std::expected<std::vector<double>, std::string> {
        if (!firstPosition) {
            if (auto result = validatePointStocks(laws, volumes, stocks); !result) {
                return std::unexpected(result.error());
            }
        }
        firstPosition = false;
        return std::vector<double>(requests.size(), 1);
    };
    auto result = transfer::resolveTransfers(initial.value, transfers.value, allocate, minimum);
    if (!result) {
        auto reason = std::move(result.error());
        for (const auto& request : transfers.value) {
            reason += describeRequest(request);
            for (const auto point : {request.source, request.recipient}) {
                if (point < initial.value.size()) {
                    const auto& amount = initial.value[point].amount;
                    reason += " initial " + describePoint(point, amount.components, volumes.value[point],
                                                          amount.internalEnergyJoules);
                }
            }
        }
        return reject(std::move(reason));
    }
    return std::tuple{PointSettlement{std::move(*result)}, Decision<"transferValidity">{}};
}
} // namespace derivean::simulation::thermal
