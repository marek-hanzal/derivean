#include "silicate-motion/fn/ApplyTransport.hpp"
#include "parallel/fn/ParallelRanges.hpp"
#include "silicate-motion/fn/ConservativeFlux.hpp"
#include "world-flux/fn/Proportion.hpp"
#include "world-material/fn/TransportedStock.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::simulation::motion {
namespace {

// All mobile silicates in one finite volume share a velocity. Keep individual
// energies and share only the mechanical work. Return integer tails to the host.
bool finishCell(FlowCell& cell) {
    auto stock = cell.stock;
    auto target = cell.initial;
    if (!postChange(target, cell.change) || target.mass <= 0) {
        return false;
    }
    const double before = kineticEnergy(cell.mass, world::momentumKilogramMetersPerSecond(cell.initial));
    const double after = kineticEnergy(world::massKilograms(target), world::momentumKilogramMetersPerSecond(target));
    const double work = cell.mechanicalWork + (before - after);
    const auto correction = fluxPacket(0., work);
    if (!correction || !postChange(target, *correction)) {
        return false;
    }
    cell.mechanicalWork = work;
    auto difference = target;
    for (const auto& portion : stock) {
        if ((&portion == stock.data() || world::isAdvected(portion)) &&
            !postChange(difference, portion.balance, true)) {
            return false;
        }
    }
    if (difference.mass) {
        return false;
    }
    auto remaining = target;
    for (auto& portion : stock.subspan(1)) {
        if (!world::isAdvected(portion)) {
            continue;
        }
        auto& balance = portion.balance;
        const auto share = [&](world::QuantityCount quantity) {
            return world::flux::proportion(quantity, balance.mass, target.mass);
        };
        if (__builtin_add_overflow(balance.internalEnergy, share(difference.internalEnergy), &balance.internalEnergy)) {
            return false;
        }
        for (unsigned axis = 0; axis < 3; ++axis) {
            balance.momentum[axis] = share(target.momentum[axis]);
        }
        if (!postChange(remaining, balance, true)) {
            return false;
        }
    }
    stock.front().balance = remaining;
    return true;
}
} // namespace

bool applyTransport(Transport& transport, world::MaterialInventory& inventory, double& mechanicalChange) {
    for (auto& batch : transport.batches) {
        inventory.massResiduals.merge(batch.massResiduals);
    }
    std::size_t next = 0;
    std::vector<world::MaterialPortion> stock;
    while (next < transport.cells.size()) {
        auto& block = *transport.cells[next].plane;
        if (block.ranges.empty() || block.palette.size() != 1 || block.ranges.size() > transport.cells.size() - next) {
            return false;
        }
        stock.clear();
        stock.reserve(std::max(block.portions.size(), block.ranges.size() * 4));
        const auto begin = next;
        for (auto& range : block.ranges) {
            const auto& cell = transport.cells[next++];
            const auto start = stock.size();
            if (cell.plane != &block ||
                !world::receiveStock(inventory, cell.address, cell.stock,
                                     {{transport.batches[cell.radialBatch].deliveries, cell.firstRadialDelivery},
                                      {transport.batches[cell.depth].deliveries, cell.firstDelivery}},
                                     stock)) {
                return false;
            }
            const auto count = stock.size() - start;
            range = {start, count, count == 1 ? world::MaterialState::Single : world::MaterialState::Separate};
        }
        block.portions.swap(stock);
        auto index = begin;
        for (const auto& range : block.ranges) {
            transport.cells[index++].stock = std::span(block.portions).subspan(range.first, range.count);
        }
        std::get<std::vector<std::uint8_t>>(block.codes).resize(block.portions.size(), 1);
    }
    const auto finish = [&](std::uint32_t first, std::uint32_t last) {
        return std::ranges::all_of(std::span(transport.cells).subspan(first, last - first), finishCell);
    };
    if (!parallelRanges(transport.cells.size(), 1024, finish)) {
        return false;
    }
    for (const auto& cell : transport.cells) {
        mechanicalChange += cell.mechanicalWork;
    }
    return std::isfinite(mechanicalChange);
}
} // namespace derivean::simulation::motion
