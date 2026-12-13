#include "counterflow-heat/fn/TransportCounterflowHeat.hpp"

#include "counterflow-heat/fn/BoundEnergy.hpp"
#include "counterflow-heat/fn/PairedHeat.hpp"
#include "mantle-flow/schema/MantleFlow.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "mantle-transport/schema/MantleWorkspace.hpp"
#include "world-flux/fn/UniformTransport.hpp"

#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::simulation::planet {
namespace {

using world::MaterialBalance;
using world::QuantityCount;

bool prepareStocks(MantleWorkspace& workspace) {
    auto& stocks = workspace.heatAllowances;
    stocks.resize(workspace.opening.size());
    for (std::uint32_t index = 0; index < stocks.size(); ++index) {
        const auto& opening = workspace.opening[index];
        if (opening.mass <= 0 || opening.internalEnergy <= 0 || workspace.result[index].mass <= 0) {
            return false;
        }
        stocks[index] = {world::specificEnergyJoulesPerKilogram(opening.internalEnergy, opening.mass), index, index,
                         opening.mass, opening.internalEnergy};
    }
    return true;
}

void collectDonors(std::span<const world::StockEdge> faces, std::span<const MaterialBalance> transfers,
                   MantleWorkspace& workspace) {
    auto& stocks = workspace.heatAllowances;
    // Radial transfers also consume opening stock and contribute to the
    // local range. None of the incoming energy can be spent in this step.
    for (std::size_t face = 0; face < faces.size(); ++face) {
        const auto& transfer = transfers[face];
        if (!transfer.mass) {
            continue;
        }
        const auto [first, second] = faces[face];
        const bool positive = transfer.mass > 0;
        const auto source = positive ? first : second;
        auto& donor = stocks[source];
        auto& receiver = stocks[positive ? second : first];
        donor.retainedMass -= positive ? transfer.mass : -transfer.mass;
        donor.availableEnergy -= positive ? transfer.internalEnergy : -transfer.internalEnergy;
        const double contrast = std::abs(world::massKilograms(transfer)) *
                                (donor.specificJoulesPerKilogram - receiver.specificJoulesPerKilogram);
        receiver.inflowExcessJoules += std::max(0., contrast);
        receiver.inflowDeficitJoules += std::max(0., -contrast);
        if (donor.specificJoulesPerKilogram < stocks[receiver.minimumStock].specificJoulesPerKilogram) {
            receiver.minimumStock = source;
        }
        if (donor.specificJoulesPerKilogram > stocks[receiver.maximumStock].specificJoulesPerKilogram) {
            receiver.maximumStock = source;
        }
    }
}

// Pairing depends only on the opening specific energies and admitted masses.
// When every pair requests exactly zero, uniform transport is already final.
bool pairCounterflows(const MantleNetwork& network, MantleWorkspace& workspace) {
    const auto stride = network.edges.size();
    const auto& stocks = workspace.heatAllowances;
    workspace.counterflowJoules.resize(stride * mantleLayers);
    bool requested = false;
    for (std::size_t edge = 0; edge < stride; ++edge) {
        const auto paired = counterflow::pairedHeat(edge, stride, network.faces, workspace.faceMassCounts, stocks);
        for (std::size_t layer = 0; layer < mantleLayers; ++layer) {
            workspace.counterflowJoules[layer * stride + edge] = paired[layer];
            requested = requested || paired[layer] != 0.;
        }
    }
    return requested;
}

void requestCorrections(const MantleNetwork& network, MantleWorkspace& workspace) {
    const auto stride = network.edges.size();
    auto& stocks = workspace.heatAllowances;
    for (std::size_t edge = 0; edge < stride; ++edge) {
        for (std::size_t layer = 0; layer < mantleLayers; ++layer) {
            const auto face = layer * stride + edge;
            const auto paired = workspace.counterflowJoules[face];
            if (!paired) {
                continue;
            }
            const auto [first, second] = network.faces[face];
            const bool positive = workspace.faceMassCounts[face] > 0;
            const auto source = positive ? first : second;
            const auto target = positive ? second : first;
            // A linear profile swept through C cells has its mean at (1-C)/2
            // from the donor center. Use the larger of total outgoing/opening
            // and incoming/final mass fractions. A full replacement needs no
            // correction, even if several faces shared the donor or receiver.
            const double retained = std::min(
                world::wholeUnits(stocks[source].retainedMass) / world::wholeUnits(workspace.opening[source].mass),
                world::wholeUnits(stocks[target].retainedMass) / world::wholeUnits(workspace.result[target].mass));
            const double request = paired * retained;
            workspace.counterflowJoules[face] = request;
            stocks[request > 0. ? first : second].decreaseJoules += std::abs(request);
            stocks[request > 0. ? second : first].increaseJoules += std::abs(request);
            if ((request > 0.) == positive) {
                stocks[source].extraWithdrawalJoules += std::abs(request);
            }
        }
    }
}

double roundDownJoules(double joules) {
    constexpr double countsPerJoule = std::uint64_t{1} << static_cast<unsigned>(world::internalEnergyFractionBits);
    return std::floor(joules * countsPerJoule) / countsPerJoule;
}

// Keep the inward-rounded donor bound as a guard against quantization of
// the uniform transfers. Share the tighter budget before rounding faces.
// Posted heat cannot exceed the rounded-down request. A tighter inflow
// allowance needs its own cap on the sum of those rounded withdrawals.
bool limitDirection(const MaterialBalance& source, const MaterialBalance& result, bool increase, std::size_t faceCount,
                    double request, double allowance, QuantityCount& capacity, double& fraction) {
    double accepted = request;
    if (counterflow::coversRequests(source, result, increase, request, faceCount)) {
        capacity = std::numeric_limits<QuantityCount>::max();
    } else {
        const auto bound = counterflow::boundEnergy(source, result.mass, increase);
        capacity = std::max<QuantityCount>(0, increase ? bound - result.internalEnergy : result.internalEnergy - bound);
        accepted = std::min(request, world::internalEnergyJoules({.internalEnergy = capacity}));
    }
    fraction = std::min(accepted, allowance) / request;
    return allowance >= accepted || world::quantizeHeat(roundDownJoules(allowance), capacity);
}

// Zalesak (1979), equations 6-13, docs/credits.md. For opening specific
// energy u, incoming mass I and retained mass R, bound the final value by
// u + inflowExcess / max(I, (I+R)/2) and its deficit counterpart. Both
// are convex averages of opening stocks. Subtract the uniform solution
// in energy units below, without cancelling nearly equal total energies.
bool limitCorrections(MantleWorkspace& workspace) {
    const auto faceCount = workspace.counterflowJoules.size();
    for (std::size_t index = 0; index < workspace.result.size(); ++index) {
        auto& stock = workspace.heatAllowances[index];
        const auto& result = workspace.result[index];
        const auto incoming = result.mass - stock.retainedMass;
        const double share =
            incoming <= stock.retainedMass ? 1. : world::wholeUnits(stock.retainedMass) / world::wholeUnits(incoming);
        if (stock.increaseJoules > 0.) {
            const double allowance = stock.inflowDeficitJoules + share * stock.inflowExcessJoules;
            if (!limitDirection(workspace.opening[stock.maximumStock], result, true, faceCount, stock.increaseJoules,
                                allowance, stock.increaseCapacity, stock.increaseFraction)) {
                return false;
            }
        }
        if (stock.decreaseJoules > 0.) {
            const double allowance = stock.inflowExcessJoules + share * stock.inflowDeficitJoules;
            if (!limitDirection(workspace.opening[stock.minimumStock], result, false, faceCount, stock.decreaseJoules,
                                allowance, stock.decreaseCapacity, stock.decreaseFraction)) {
                return false;
            }
        }
        if (stock.extraWithdrawalJoules > 0.) {
            const double available = world::internalEnergyJoules({.internalEnergy = stock.availableEnergy});
            stock.withdrawalFraction = std::min(1., available / stock.extraWithdrawalJoules);
        }
    }
    return true;
}

bool postCorrections(std::span<const world::StockEdge> faces, MantleWorkspace& workspace,
                     std::span<MaterialBalance> transfers) {
    for (std::size_t face = 0; face < workspace.counterflowJoules.size(); ++face) {
        const double request = workspace.counterflowJoules[face];
        if (request == 0.) {
            continue;
        }
        const auto [first, second] = faces[face];
        const auto source = request > 0. ? first : second;
        const auto target = request > 0. ? second : first;
        auto& from = workspace.heatAllowances[source];
        auto& to = workspace.heatAllowances[target];
        auto& transfer = transfers[face];
        const bool extra = (request > 0.) == (transfer.mass > 0);
        const double fraction =
            std::min({from.decreaseFraction, to.increaseFraction, extra ? from.withdrawalFraction : 1.});
        // Never round beyond the swept-profile correction. Exceeding it by
        // even half a count can amplify a short wave at coarse resolution.
        const double ceiling = roundDownJoules(std::abs(request));
        QuantityCount amount{};
        if (!world::quantizeHeat(std::min(ceiling, std::abs(request) * fraction), amount)) {
            return false;
        }
        // Rounding several faces separately can spend a last count twice.
        // Consume both exact capacities and never reverse an existing withdrawal.
        const auto carried = transfer.mass > 0 ? transfer.internalEnergy : -transfer.internalEnergy;
        amount = std::min({amount, from.decreaseCapacity, to.increaseCapacity, extra ? from.availableEnergy : carried});
        if (extra) {
            from.availableEnergy -= amount;
        }
        from.decreaseCapacity -= amount;
        to.increaseCapacity -= amount;
        workspace.result[source].internalEnergy -= amount;
        workspace.result[target].internalEnergy += amount;
        transfer.internalEnergy += request > 0. ? amount : -amount;
    }
    return true;
}

} // namespace

bool transportCounterflowHeat(const MantleNetwork& network, MantleWorkspace& workspace, MantleFlow* flow) {
    std::vector<MaterialBalance> transfers;
    if (network.edges.size() > network.faces.size() / mantleLayers ||
        !world::transportUniformStocks(network.faces, workspace.faceMassCounts, workspace.opening, workspace.result,
                                       &transfers) ||
        !prepareStocks(workspace)) {
        return false;
    }
    if (pairCounterflows(network, workspace)) {
        collectDonors(network.faces, transfers, workspace);
        requestCorrections(network, workspace);
        if (!limitCorrections(workspace) || !postCorrections(network.faces, workspace, transfers)) {
            return false;
        }
    }
    if (flow) {
        flow->transfers = std::move(transfers);
    }
    return true;
}

} // namespace derivean::simulation::planet
