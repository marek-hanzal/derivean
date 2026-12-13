#include "mantle-transport/fn/SettleCirculation.hpp"

#include "mantle-exchange/fn/MixColumn.hpp"
#include "silicate-strength/constant/StrengthReference.hpp"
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
    const auto basal = lateral - 2 * edges;
    const auto surface = lateral - edges;
    if (!width || !(seconds > 0.) || !std::isfinite(seconds) || !(network.densityKilogramsPerCubicMeter > 0.) ||
        massKilograms.size() != width * mantleLayers ||
        ratesCubicMetersPerSecond.size() != edges * (mantleLayers - 1) || workspace.surfaceKilograms.size() != edges ||
        (!workspace.basalKilograms.empty() && workspace.basalKilograms.size() != edges) ||
        network.faces.size() != lateral + top) {
        return false;
    }
    // A loop carries one mass around all four legs even at a density jump.
    const double factor = network.densityKilogramsPerCubicMeter * seconds;
    auto& demands = workspace.demands;
    demands.assign(massKilograms.size(), 0.);
    for (std::size_t loop = 0; loop < ratesCubicMetersPerSecond.size(); ++loop) {
        // One outgoing leg at each corner regardless of orientation.
        const auto [first, second] = network.faces[loop];
        if (first >= second || second >= top) {
            return false;
        }
        const double demand = std::abs(ratesCubicMetersPerSecond[loop] * factor);
        demands[first] += demand;
        demands[second] += demand;
        demands[first + width] += demand;
        demands[second + width] += demand;
    }
    const auto donor = [&](std::size_t face, double kilograms) {
        const auto [first, second] = network.faces[face];
        return kilograms > 0. ? first : second;
    };
    const auto collect = [&](std::size_t offset, std::span<const double> kilograms) {
        for (std::size_t edge = 0; edge < kilograms.size(); ++edge) {
            const auto stock = donor(offset + edge, kilograms[edge]);
            if (stock >= demands.size()) {
                return false;
            }
            demands[stock] += std::abs(kilograms[edge]);
        }
        return true;
    };
    if (!collect(basal, workspace.basalKilograms) || !collect(surface, workspace.surfaceKilograms)) {
        return false;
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
    const auto& sections = workspace.plate.sections;
    if (!sections.empty() && sections.size() != width) {
        return false;
    }
    for (const auto& section : sections) {
        const double modulus = section.strength.shearModulusPascals;
        if (!(modulus >= 0. && modulus <= intactShearModulusPascals)) {
            return false;
        }
    }
    if (flow) {
        flow->sheetTransfers.assign(edges, 0);
    }
    auto& counts = workspace.faceMassCounts;
    counts.assign(network.faces.size(), 0);
    for (std::size_t loop = 0; loop < ratesCubicMetersPerSecond.size(); ++loop) {
        const auto [first, second] = network.faces[loop];
        const double fraction =
            std::min({demands[first], demands[second], demands[first + width], demands[second + width]});
        // Keep the conservative four-donor bound. The connected part
        // moves horizontally without recrossing the base as fresh rock.
        // Its return displaces the shared interface instead (England &
        // McKenzie, 1982, equation 18). The rest circulates as before.
        const double kilograms = ratesCubicMetersPerSecond[loop] * factor * fraction;
        world::QuantityCount accepted{};
        if (!world::quantizeMass(kilograms, accepted)) {
            return false;
        }
        auto radial = accepted;
        if (loop >= basal && !sections.empty()) {
            const auto upperFirst = first + width - top;
            const auto upperSecond = second + width - top;
            if (upperFirst >= width || upperSecond >= width) {
                return false;
            }
            const double share = std::min(sections[upperFirst].strength.shearModulusPascals,
                                          sections[upperSecond].strength.shearModulusPascals) /
                                 intactShearModulusPascals;
            if (!world::quantizeMass(kilograms * (1. - share), radial)) {
                return false;
            }
            if (flow) {
                flow->sheetTransfers[loop - basal] = accepted - radial;
            }
        }
        if (__builtin_sub_overflow(counts[loop], accepted, &counts[loop]) ||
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
            const auto stock = donor(face, kilograms[edge]);
            world::QuantityCount accepted{};
            if (!world::quantizeMass(kilograms[edge] * demands[stock], accepted) ||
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
