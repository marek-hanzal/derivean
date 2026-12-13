#pragma once

#include "mantle-exchange/fn/MixColumn.hpp"
#include "mantle-flow/schema/MantleFlow.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "relief-profile/schema/ReliefTransfers.hpp"

#include <cmath>
#include <optional>

namespace derivean::simulation::planet {

// Closed circulation cancels within each stock. The accepted lateral totals already
// include the opposing contributions from sheet motion on the two layers.
[[nodiscard]] inline std::optional<ReliefTransfers> reliefTransfers(const MantleNetwork& network,
                                                                    const MantleFlow& flow, std::uint32_t width,
                                                                    std::uint32_t cell) {
    const auto edges = network.edges.size();
    if (cell >= width || network.edgeBySide.size() != width || edges != 2 * width ||
        flow.sheetTransfers.size() != edges || flow.surfaceTransfers.size() != edges ||
        flow.basalTransfers.size() != edges || flow.openingDynamicSupportMeters.size() != width ||
        flow.openingUpperSupportMeters.size() != width || flow.openingHeightsMeters.size() != width ||
        flow.openingBasalDisplacementsMeters.size() != width ||
        !std::isfinite(flow.openingDynamicSupportMeters[cell]) ||
        !std::isfinite(flow.openingUpperSupportMeters[cell]) || !std::isfinite(flow.openingHeightsMeters[cell]) ||
        !std::isfinite(flow.openingBasalDisplacementsMeters[cell]) || !(flow.durationSeconds > 0.) ||
        !std::isfinite(flow.durationSeconds)) {
        return {};
    }
    ReliefTransfers result;
    const auto& indices = network.edgeBySide[cell];
    for (unsigned side = 0; side < indices.size(); ++side) {
        const auto index = indices[side];
        if (index >= edges) {
            return {};
        }
        const auto& edge = network.edges[index];
        const bool first = edge.first == cell;
        if (edge.first >= edge.second || edge.second >= width || edge.firstSide >= indices.size() ||
            edge.secondSide >= indices.size() || (!first && edge.second != cell) ||
            (first ? edge.firstSide : edge.secondSide) != side ||
            network.edgeBySide[edge.first][edge.firstSide] != index ||
            network.edgeBySide[edge.second][edge.secondSide] != index) {
            return {};
        }
        const auto collect = [first](world::QuantityCount count, world::QuantityCount& outward,
                                     world::QuantityCount& gain) {
            outward = count;
            if (!first && __builtin_sub_overflow(world::QuantityCount{}, count, &outward)) {
                return false;
            }
            return !__builtin_sub_overflow(gain, outward, &gain);
        };
        if (!collect(flow.sheetTransfers[index], result.outwardSheetMassCounts[side], result.sheetMassGainCounts) ||
            !collect(flow.surfaceTransfers[index], result.outwardSurfaceMassCounts[side],
                     result.surfaceMassGainCounts) ||
            !collect(flow.basalTransfers[index], result.outwardBasalMassCounts[side], result.basalMassGainCounts)) {
            return {};
        }
    }
    if (flow.magmaPaths.empty()) {
        return result;
    }

    // surveyPlates visits every column. Recover the gross extraction from the divergence
    // of the accepted faces in constant time. The shared radial face alone also carries
    // circulation, whose mass cancels only after including the four lateral faces.
    constexpr auto upper = mantleLayers - 1;
    constexpr auto lower = upper - 1;
    if (flow.transfers.size() != mantleLayers * edges + upper * width) {
        return {};
    }
    const auto radial = mantleLayers * edges + lower * width + cell;
    auto upperGain = flow.transfers[radial].mass;
    world::QuantityCount lowerGain{};
    if (__builtin_sub_overflow(flow.transfers[radial - width].mass, upperGain, &lowerGain)) {
        return {};
    }
    for (const auto index : indices) {
        const auto accumulate = [&](std::size_t layer, world::QuantityCount& gain) {
            const auto mass = flow.transfers[layer * edges + index].mass;
            return network.edges[index].first == cell ? !__builtin_sub_overflow(gain, mass, &gain)
                                                      : !__builtin_add_overflow(gain, mass, &gain);
        };
        if (!accumulate(upper, upperGain) || !accumulate(lower, lowerGain)) {
            return {};
        }
    }
    world::QuantityCount basalLoss{};
    if (__builtin_sub_overflow(upperGain, result.surfaceMassGainCounts, &result.magmaMassGainCounts) ||
        __builtin_sub_overflow(result.basalMassGainCounts, lowerGain, &basalLoss) || basalLoss < 0 ||
        result.magmaMassGainCounts != basalLoss) {
        return {};
    }
    result.surfaceMassGainCounts = upperGain;
    result.basalMassGainCounts = lowerGain;
    return result;
}

} // namespace derivean::simulation::planet
