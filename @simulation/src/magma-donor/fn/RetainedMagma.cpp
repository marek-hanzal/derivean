#include "magma-donor/fn/RetainedMagma.hpp"

#include "mantle-exchange/fn/MixColumn.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"

#include <algorithm>
#include <array>
#include <limits>

namespace derivean::simulation::planet {
namespace {

bool debitOutflow(world::MagmaAmount& retained, const world::MaterialBalance& transfer, bool sourceFirst) {
    // No positive opening balance can supply the magnitude of the most negative count.
    constexpr auto minimum = std::numeric_limits<world::QuantityCount>::min();
    if (transfer.mass == minimum || transfer.internalEnergy == minimum ||
        transfer.momentum != std::array<world::QuantityCount, 3>{}) {
        return false;
    }
    const auto mass = sourceFirst ? transfer.mass : -transfer.mass;
    const auto energy = sourceFirst ? transfer.internalEnergy : -transfer.internalEnergy;
    // The correction can reduce carried energy to zero. Mass still determines direction.
    if (mass <= 0) {
        return mass < 0 ? energy <= 0 : energy == 0;
    }
    if (mass > retained.mass || energy < 0 || energy > retained.internalEnergy) {
        return false;
    }
    retained.mass -= mass;
    retained.internalEnergy -= energy;
    return true;
}

} // namespace

std::optional<MagmaDonor> retainedMagma(const MantleNetwork& network, std::span<const world::MaterialBalance> opening,
                                        std::span<const world::MaterialBalance> transfers, std::uint32_t cellIndex) {
    static_assert(mantleLayers == 4);
    constexpr auto sourceLayer = mantleLayers - 2;
    const auto columns = network.edgeBySide.size();
    const auto edges = network.edges.size();
    if (cellIndex >= columns || columns > std::numeric_limits<std::uint32_t>::max() / mantleLayers ||
        edges != 2 * columns || opening.size() != mantleLayers * columns ||
        network.faces.size() != mantleLayers * edges + (mantleLayers - 1) * columns ||
        transfers.size() != network.faces.size()) {
        return {};
    }

    const auto base = sourceLayer * columns;
    const auto source = base + cellIndex;
    const auto target = source + columns;
    const auto& stock = opening[source];
    if (stock.mass <= 0 || stock.internalEnergy <= 0 || stock.momentum != std::array<world::QuantityCount, 3>{}) {
        return {};
    }
    world::MagmaAmount retained{stock.mass, stock.internalEnergy};
    const auto settle = [&](std::size_t index, std::size_t first, std::size_t second) {
        const auto& face = network.faces[index];
        return face.first == first && face.second == second &&
               debitOutflow(retained, transfers[index], first == source);
    };

    const auto& sides = network.edgeBySide[cellIndex];
    std::array<std::uint32_t, 4> neighbors{};
    for (unsigned side = 0; side < sides.size(); ++side) {
        const auto index = sides[side];
        if (index >= edges) {
            return {};
        }
        const auto& edge = network.edges[index];
        const bool sourceFirst = edge.first == cellIndex;
        const auto neighbor = sourceFirst ? edge.second : edge.first;
        const auto opposite = sourceFirst ? edge.secondSide : edge.firstSide;
        const auto end = neighbors.begin() + side;
        if (edge.first >= edge.second || edge.second >= columns || (!sourceFirst && edge.second != cellIndex) ||
            (sourceFirst ? edge.firstSide : edge.secondSide) != side || opposite >= sides.size() ||
            network.edgeBySide[neighbor][opposite] != index || std::find(neighbors.begin(), end, neighbor) != end ||
            !settle(sourceLayer * edges + index, base + edge.first, base + edge.second)) {
            return {};
        }
        neighbors[side] = neighbor;
    }

    // Radial faces follow all lateral layers, indexed by the lower stock.
    const auto upper = mantleLayers * edges + source;
    const auto lower = upper - columns;
    if (!settle(lower, source - columns, source) || !settle(upper, source, target)) {
        return {};
    }
    const auto supply = transfers[lower].mass;
    return MagmaDonor{retained, supply > 0 ? supply : 0, upper, source, target};
}

} // namespace derivean::simulation::planet
