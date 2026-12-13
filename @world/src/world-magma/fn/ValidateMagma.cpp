#include "world-magma/fn/ValidateMagma.hpp"

#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>

namespace derivean::world {
namespace {

bool validAmount(const MagmaAmount& amount) noexcept {
    return amount == MagmaAmount{} || (amount.mass > 0 && amount.internalEnergy > 0);
}

bool accumulate(MagmaAmount& total, const MagmaAmount& amount) noexcept {
    return !__builtin_add_overflow(total.mass, amount.mass, &total.mass) &&
           !__builtin_add_overflow(total.internalEnergy, amount.internalEnergy, &total.internalEnergy);
}

bool debit(QuantityCount& remaining, QuantityCount amount) noexcept {
    if (amount < 0 || amount > remaining) {
        return false;
    }
    remaining -= amount;
    return true;
}

bool validDeposit(const LavaDeposit& deposit) noexcept {
    const auto gap = deposit.gapVolumeCubicMeters;
    if (!deposit.pulses || deposit.delivered.mass < deposit.pulses ||
        deposit.delivered.internalEnergy < deposit.pulses || !std::isfinite(gap) || gap < 0. ||
        (gap > 0.) != (deposit.roofMass > 0) || (deposit.roofMass > 0 && deposit.floorMass <= 0)) {
        return false;
    }
    // Subtract each nonnegative share only while the original delivery covers it.
    auto remaining = deposit.delivered;
    if (!debit(remaining.internalEnergy, deposit.emittedEnergy) ||
        !debit(remaining.internalEnergy, deposit.conductedEnergy) || remaining.internalEnergy <= 0 ||
        !debit(remaining.mass, deposit.floorMass) || !debit(remaining.mass, deposit.roofMass)) {
        return false;
    }
    for (const auto mass : deposit.stationMass) {
        if (!debit(remaining.mass, mass)) {
            return false;
        }
    }
    return remaining.mass == 0;
}

bool validOutlet(const WorldGrid& grid, const MagmaOutlet& outlet) noexcept {
    // Match the roundoff allowed on a normalized fault marker. The marker may
    // have moved since delivery, but the archived ray still belongs to this cell.
    constexpr double tolerance = 64. * std::numeric_limits<double>::epsilon();
    return outlet.cellIndex < grid.totalCellCount && outlet.markerIndex < grid.totalCellCount &&
           std::abs(computeVectorLengthSquared(outlet.direction) - 1.) <= tolerance &&
           locateSurfaceCell(grid, outlet.direction) == outlet.cellIndex &&
           outlet.heightMeters > -grid.planetRadiusMeters &&
           outlet.heightMeters <= grid.outerRadiusMeters - grid.planetRadiusMeters && outlet.widthMeters > 0. &&
           std::isfinite(outlet.widthMeters) && outlet.liquid.mass > 0 && outlet.liquid.internalEnergy > 0;
}

bool fitsUpperStocks(const MaterialInventory& inventory, const std::vector<MagmaAmount>& active) {
    const auto& grid = *inventory.grid;
    const auto& radii = grid.sphericalRadiiMeters;
    const auto surface = std::ranges::find(radii, grid.planetRadiusMeters);
    if (surface == radii.end() || surface == radii.begin()) {
        return false;
    }
    const auto plane = grid.transitionIntervals + static_cast<std::uint32_t>(surface - radii.begin() - 1);
    // Visit hosts in panel order even when delivery order alternates panels
    // and only one clean plane can be resident at a time.
    for (std::uint32_t cell = 0; cell < grid.totalCellCount; ++cell) {
        const auto& claim = active[cell];
        if (!claim.mass) {
            continue;
        }
        const auto root = columnAddress(grid, plane, cell);
        const auto block = readBlock(inventory, root.block, plane);
        if (!block || inventory.layouts.contains(root) || inventory.partIndex.contains(root)) {
            return false;
        }
        const auto& range = block->ranges.at(root.root[1] * grid.panelWidth + root.root[0]);
        if (range.state != MaterialState::Single || range.count != 1) {
            return false;
        }
        const auto& host = block->portions.at(range.first);
        if (!validPortion(inventory, host) || claim.mass > host.balance.mass ||
            claim.internalEnergy > host.balance.internalEnergy) {
            return false;
        }
    }
    return true;
}

bool validate(const WorldGrid& grid, const MagmaInventory& magma, const MaterialInventory* inventory) noexcept try {
    if (magma.byCell.empty()) {
        return magma == MagmaInventory{};
    }
    if (!grid.panelWidth || grid.panelWidth > planetPanelWidth ||
        grid.totalCellCount != surfaceCellCount(grid.panelWidth) || magma.byCell.size() != grid.totalCellCount ||
        magma.lava.size() > grid.totalCellCount || magma.assimilated.mass < 0 || magma.assimilated.internalEnergy < 0) {
        return false;
    }
    MagmaBudget total{};
    for (const auto& budget : magma.byCell) {
        if (!validAmount(budget.extracted) || !validAmount(budget.delivered) ||
            budget.delivered.mass > budget.extracted.mass ||
            budget.delivered.internalEnergy > budget.extracted.internalEnergy ||
            !accumulate(total.extracted, budget.extracted) || !accumulate(total.delivered, budget.delivered)) {
            return false;
        }
    }
    if (!total.extracted.mass) {
        return false;
    }

    // Markers move between cells. Balance the original deliveries planet-wide,
    // before emplacement losses, and still check each live outlet in its host.
    auto accounted = magma.assimilated;
    std::uint64_t pulses{};
    std::uint32_t firstAvailableMarker{};
    for (const auto& deposit : magma.lava) {
        if (deposit.markerIndex < firstAvailableMarker || deposit.markerIndex >= grid.totalCellCount ||
            !validDeposit(deposit) || __builtin_add_overflow(pulses, deposit.pulses, &pulses) ||
            !accumulate(accounted, deposit.delivered)) {
            return false;
        }
        firstAvailableMarker = deposit.markerIndex + 1;
    }
    if (magma.outlets.empty()) {
        return accounted == total.delivered;
    }

    std::vector<MagmaAmount> active(grid.totalCellCount);
    for (const auto& outlet : magma.outlets) {
        if (!validOutlet(grid, outlet)) {
            return false;
        }
        auto& claim = active[outlet.cellIndex];
        const auto& delivered = magma.byCell[outlet.cellIndex].delivered;
        if (!accumulate(claim, outlet.liquid) || !accumulate(accounted, outlet.liquid) || claim.mass > delivered.mass ||
            claim.internalEnergy > delivered.internalEnergy) {
            return false;
        }
    }
    return accounted == total.delivered && (!inventory || fitsUpperStocks(*inventory, active));
} catch (const std::exception&) {
    // A missing range or unreadable plane cannot back an active batch.
    return false;
}

} // namespace

bool validMagma(const WorldGrid& grid, const MagmaInventory& magma) noexcept {
    return validate(grid, magma, nullptr);
}

bool validMagma(const MaterialInventory& inventory) noexcept {
    return inventory.grid && validate(*inventory.grid, inventory.magma, &inventory);
}

} // namespace derivean::world
