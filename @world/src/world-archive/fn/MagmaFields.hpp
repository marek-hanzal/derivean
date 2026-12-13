#pragma once

#include "world-grid/constant/Resolution.hpp"
#include "world-magma/schema/MagmaInventory.hpp"

#include <stdexcept>
#include <type_traits>

namespace derivean::world::archive {

struct Decoder;

// The opening and current accounts have the same representation. Bound each
// allocation by the packed payload. Several intervals can supply the same marker.
template <class Stream, class Inventory> void magmaFields(Stream& stream, Inventory& magma) {
    auto cellCount = magma.byCell.size();
    stream(cellCount);
    if (cellCount > planetSurfaceCellCount) {
        throw std::runtime_error("Too many checkpoint magma accounts");
    }
    if constexpr (std::is_same_v<Stream, Decoder>) {
        if (cellCount > stream.remaining.size() / (4 * sizeof(QuantityCount))) {
            throw std::runtime_error("Incomplete checkpoint magma accounts");
        }
        magma.byCell.resize(cellCount);
    }
    for (auto& budget : magma.byCell) {
        stream(budget.extracted.mass, budget.extracted.internalEnergy, budget.delivered.mass,
               budget.delivered.internalEnergy);
    }

    auto outletCount = magma.outlets.size();
    stream(outletCount);
    if (outletCount && !cellCount) {
        throw std::runtime_error("Missing checkpoint magma accounts");
    }
    if constexpr (std::is_same_v<Stream, Decoder>) {
        constexpr auto outletBytes = 2 * sizeof(std::uint32_t) + 5 * sizeof(double) + 2 * sizeof(QuantityCount);
        if (outletCount > stream.remaining.size() / outletBytes) {
            throw std::runtime_error("Incomplete checkpoint magma outlets");
        }
        magma.outlets.resize(outletCount);
    }
    for (auto& outlet : magma.outlets) {
        stream(outlet.cellIndex, outlet.markerIndex, outlet.direction, outlet.heightMeters, outlet.widthMeters,
               outlet.liquid.mass, outlet.liquid.internalEnergy);
    }
}

} // namespace derivean::world::archive
