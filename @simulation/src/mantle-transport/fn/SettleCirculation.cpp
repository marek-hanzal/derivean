#include "mantle-transport/fn/SettleCirculation.hpp"

#include "mantle-exchange/fn/MixColumn.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {

bool settleCirculation(const MantleNetwork& network, std::span<const double> massKilograms,
                       std::span<const double> ratesCubicMetersPerSecond, double seconds, MantleWorkspace& workspace,
                       MantleFlow* flow) {
    const auto width = network.referenceSurfaceMassCounts.size();
    const auto edges = network.edges.size();
    const auto lateral = mantleLayers * edges;
    const auto top = (mantleLayers - 1) * width;
    if (!width || !(seconds > 0.) || !std::isfinite(seconds) || !(network.densityKilogramsPerCubicMeter > 0.) ||
        massKilograms.size() != width * mantleLayers ||
        ratesCubicMetersPerSecond.size() != edges * (mantleLayers - 1) || workspace.surfaceKilograms.size() != edges ||
        network.faces.size() != lateral + top) {
        return false;
    }
    const double factor = network.densityKilogramsPerCubicMeter * seconds;
    auto& demands = workspace.demands;
    demands.assign(massKilograms.size(), 0.);
    for (std::size_t loop = 0; loop < ratesCubicMetersPerSecond.size(); ++loop) {
        // One outgoing leg at each corner regardless of orientation.
        const auto [first, second] = network.faces[loop];
        const double demand = std::abs(ratesCubicMetersPerSecond[loop] * factor);
        demands[first] += demand;
        demands[second] += demand;
        demands[first + width] += demand;
        demands[second + width] += demand;
    }
    const auto surface = std::span{network.faces}.subspan(lateral - edges, edges);
    for (std::size_t edge = 0; edge < edges; ++edge) {
        const double demand = workspace.surfaceKilograms[edge];
        demands[demand > 0. ? surface[edge].first : surface[edge].second] += std::abs(demand);
    }
    // Backward Euler survival of opening material in a well mixed stock
    // (Danckwerts 1953, eq. 1). No incoming parcel is re-exported. Even
    // opposing requests compete for capacity before cancellation on a face.
    for (std::size_t index = 0; index < demands.size(); ++index) {
        const double available = massKilograms[index];
        const double total = available + demands[index];
        if (!(available > 0.) || !std::isfinite(total)) {
            return false;
        }
        demands[index] = available / total;
    }
    auto& counts = workspace.faceMassCounts;
    counts.assign(network.faces.size(), 0);
    for (std::size_t loop = 0; loop < ratesCubicMetersPerSecond.size(); ++loop) {
        const auto [first, second] = network.faces[loop];
        const double fraction =
            std::min({demands[first], demands[second], demands[first + width], demands[second + width]});
        world::QuantityCount accepted{};
        // A single integer for the four legs keeps every closed loop at zero
        // divergence. Shared faces then carry the signed net flow only once.
        if (!world::quantizeMass(ratesCubicMetersPerSecond[loop] * factor * fraction, accepted) ||
            __builtin_sub_overflow(counts[loop], accepted, &counts[loop]) ||
            __builtin_add_overflow(counts[loop + edges], accepted, &counts[loop + edges]) ||
            __builtin_add_overflow(counts[lateral + first], accepted, &counts[lateral + first]) ||
            __builtin_sub_overflow(counts[lateral + second], accepted, &counts[lateral + second])) {
            return false;
        }
    }
    if (flow) {
        flow->surfaceTransfers.resize(edges);
    }
    for (std::size_t edge = 0; edge < edges; ++edge) {
        const auto demand = workspace.surfaceKilograms[edge];
        const auto donor = demand > 0. ? surface[edge].first : surface[edge].second;
        auto& outward = counts[lateral - edges + edge];
        world::QuantityCount accepted{};
        if (!world::quantizeMass(demand * demands[donor], accepted) ||
            __builtin_add_overflow(outward, accepted, &outward)) {
            return false;
        }
        if (flow) {
            flow->surfaceTransfers[edge] = accepted;
        }
    }
    return true;
}

} // namespace derivean::simulation::planet
