#include "mantle-transport/fn/SettleCirculation.hpp"

#include "mantle-exchange/fn/MixColumn.hpp"
#include "silicate-strength/constant/StrengthReference.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {
namespace {

bool limitDonor(MantleDonor& donor, double opening) {
    const double demand = donor.circulation + donor.exchange;
    const double total = opening + demand;
    if (!(opening > 0.) || !std::isfinite(total)) {
        return false;
    }
    // Backward Euler for the perfectly mixed stock of Danckwerts (1953,
    // eq. 1). Partitioning its single replacement budget in proportion
    // to the two separately bounded demands is a game discretization.
    const double common = opening / total;
    const double budget = demand * common;
    if (donor.circulation > 0. && donor.exchange > 0.) {
        const double circulation = opening / (opening + donor.circulation);
        const double exchange = opening / (opening + donor.exchange);
        const double requested = donor.circulation * circulation + donor.exchange * exchange;
        const double scale = requested > budget ? budget / requested : 1.;
        donor.circulation = circulation * scale;
        donor.exchange = exchange * scale;
    } else {
        donor.circulation = donor.circulation > 0. ? common : 1.;
        donor.exchange = donor.exchange > 0. ? common : 1.;
    }
    // Even at complete numerical saturation leave the opening stock positive.
    // Above 2^53 counts its projection may already have rounded up. The preceding
    // binary64 value is strictly below every stock that projects to opening.
    constexpr double quantum =
        1. / static_cast<double>(world::UnsignedCount{1} << static_cast<unsigned>(world::massFractionBits));
    double limit = budget;
    if (opening <= 0x1p53 * quantum) {
        limit = std::min(limit, std::max(0., opening - quantum));
    } else if (limit >= opening) {
        limit = std::nextafter(opening, 0.);
    }
    return world::quantizeMass(limit, donor.remainingMassCounts);
}

// One signed amount for every leg. Round once per request and debit
// before cancellation on any shared face, even for opposing currents.
bool withdraw(double kilograms, world::QuantityCount& accepted, auto&... donors) {
    if (kilograms == 0.) {
        accepted = 0;
        return true;
    }
    if (!world::quantizeMass(std::abs(kilograms), accepted)) {
        return false;
    }
    accepted = std::min({accepted, donors.remainingMassCounts...});
    ((donors.remainingMassCounts -= accepted), ...);
    if (kilograms < 0.) {
        accepted = -accepted;
    }
    return true;
}

} // namespace

bool settleCirculation(const MantleNetwork& network, std::span<const double> massKilograms,
                       std::span<const double> ratesCubicMetersPerSecond, double seconds, MantleWorkspace& workspace,
                       MantleFlow* flow) {
    const auto width = network.referenceSurfaceMassCounts.size();
    const auto edges = network.edges.size();
    const auto lateral = mantleLayers * edges;
    const auto top = (mantleLayers - 1) * width;
    const auto basal = lateral - 2 * edges;
    const auto surface = lateral - edges;
    const auto& sections = workspace.plate.sections;
    if (!width || !(seconds > 0.) || !std::isfinite(seconds) || !(network.densityKilogramsPerCubicMeter > 0.) ||
        massKilograms.size() != width * mantleLayers ||
        ratesCubicMetersPerSecond.size() != edges * (mantleLayers - 1) || workspace.surfaceKilograms.size() != edges ||
        (!workspace.basalKilograms.empty() && workspace.basalKilograms.size() != edges) ||
        network.faces.size() != lateral + top || (!sections.empty() && sections.size() != width)) {
        return false;
    }
    for (const auto& section : sections) {
        const double modulus = section.strength.shearModulusPascals;
        if (!(modulus >= 0. && modulus <= intactShearModulusPascals)) {
            return false;
        }
    }
    const double factor = network.densityKilogramsPerCubicMeter * seconds;
    auto& donors = workspace.donors;
    donors.assign(massKilograms.size(), {});
    auto& fractions = workspace.sheetFractions;
    fractions.resize(edges);
    for (std::size_t loop = 0; loop < ratesCubicMetersPerSecond.size(); ++loop) {
        const auto [first, second] = network.faces[loop];
        if (first >= second || second >= top || second >= first + width) {
            return false;
        }
        const double request = ratesCubicMetersPerSecond[loop] * factor;
        const double magnitude = std::abs(request);
        double closed = magnitude;
        if (loop >= basal) {
            if (first + width < top) {
                return false;
            }
            // Only the unconnected part crosses the base. The connected
            // sheet moves horizontally and displaces the base instead
            // (England & McKenzie, 1982, eq. 18). It draws on two stocks.
            const double share = sections.empty()
                                     ? 0.
                                     : std::min(sections[first + width - top].strength.shearModulusPascals,
                                                sections[second + width - top].strength.shearModulusPascals) /
                                           intactShearModulusPascals;
            fractions[loop - basal] = share;
            closed = magnitude * (1. - share);
            donors[(request > 0. ? first : second) + width].exchange += magnitude * share;
            donors[request > 0. ? second : first].exchange += magnitude * share;
        }
        donors[first].circulation += closed;
        donors[second].circulation += closed;
        donors[first + width].circulation += closed;
        donors[second + width].circulation += closed;
    }
    const auto source = [&](std::size_t face, double kilograms) {
        const auto [first, second] = network.faces[face];
        return kilograms > 0. ? first : second;
    };
    const auto collect = [&](std::size_t offset, std::span<const double> kilograms) {
        for (std::size_t edge = 0; edge < kilograms.size(); ++edge) {
            const auto stock = source(offset + edge, kilograms[edge]);
            if (stock >= donors.size()) {
                return false;
            }
            donors[stock].exchange += std::abs(kilograms[edge]);
        }
        return true;
    };
    if (!collect(basal, workspace.basalKilograms) || !collect(surface, workspace.surfaceKilograms)) {
        return false;
    }
    for (std::size_t index = 0; index < donors.size(); ++index) {
        if (!limitDonor(donors[index], massKilograms[index])) {
            return false;
        }
    }
    if (flow) {
        flow->sheetTransfers.resize(edges);
    }
    auto& counts = workspace.faceMassCounts;
    counts.assign(network.faces.size(), 0);
    for (std::size_t loop = 0; loop < ratesCubicMetersPerSecond.size(); ++loop) {
        const auto [first, second] = network.faces[loop];
        const double request = ratesCubicMetersPerSecond[loop] * factor;
        const double share = loop >= basal ? fractions[loop - basal] : 0.;
        auto& lowerFirst = donors[first];
        auto& lowerSecond = donors[second];
        auto& upperFirst = donors[first + width];
        auto& upperSecond = donors[second + width];
        const double fraction = std::min(
            {lowerFirst.circulation, lowerSecond.circulation, upperFirst.circulation, upperSecond.circulation});
        world::QuantityCount radial{}, sheet{}, accepted{};
        if (!withdraw(request * (1. - share) * fraction, radial, lowerFirst, lowerSecond, upperFirst, upperSecond)) {
            return false;
        }
        if (loop >= basal) {
            auto& lower = request > 0. ? lowerSecond : lowerFirst;
            auto& upper = request > 0. ? upperFirst : upperSecond;
            if (!withdraw(request * share * std::min(lower.exchange, upper.exchange), sheet, lower, upper)) {
                return false;
            }
            if (flow) {
                flow->sheetTransfers[loop - basal] = sheet;
            }
        }
        if (__builtin_add_overflow(radial, sheet, &accepted) ||
            __builtin_sub_overflow(counts[loop], accepted, &counts[loop]) ||
            __builtin_add_overflow(counts[loop + edges], accepted, &counts[loop + edges]) ||
            __builtin_add_overflow(counts[lateral + first], radial, &counts[lateral + first]) ||
            __builtin_sub_overflow(counts[lateral + second], radial, &counts[lateral + second])) {
            return false;
        }
    }
    const auto admit = [&](std::size_t offset, std::span<const double> kilograms,
                           std::vector<world::QuantityCount>* transfers) {
        if (transfers) {
            transfers->resize(edges);
            if (kilograms.empty()) {
                std::ranges::fill(*transfers, 0);
            }
        }
        for (std::size_t edge = 0; edge < kilograms.size(); ++edge) {
            const auto face = offset + edge;
            auto& donor = donors[source(face, kilograms[edge])];
            world::QuantityCount accepted{};
            if (!withdraw(kilograms[edge] * donor.exchange, accepted, donor) ||
                __builtin_add_overflow(counts[face], accepted, &counts[face])) {
                return false;
            }
            if (transfers) {
                (*transfers)[edge] = accepted;
            }
        }
        return true;
    };
    if (!admit(basal, workspace.basalKilograms, flow ? &flow->basalTransfers : nullptr) ||
        !admit(surface, workspace.surfaceKilograms, flow ? &flow->surfaceTransfers : nullptr)) {
        return false;
    }
    if (flow) {
        for (std::size_t edge = 0; edge < edges; ++edge) {
            const auto sheet = flow->sheetTransfers[edge];
            auto& lower = flow->basalTransfers[edge];
            auto& upper = flow->surfaceTransfers[edge];
            if (__builtin_sub_overflow(lower, sheet, &lower) || __builtin_add_overflow(upper, sheet, &upper)) {
                return false;
            }
        }
    }
    return true;
}

} // namespace derivean::simulation::planet
