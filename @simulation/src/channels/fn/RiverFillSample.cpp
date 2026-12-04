#include "channels/fn/RiverWaterInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "channels/type/Channels.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "hydrology/fn/RiverSection.hpp"
#include "landform/type/Landform.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <utility>

namespace derivean::channels {
namespace {

void packReaches(const RiverWaterContext& ctx, const std::vector<detail::RiverReach>& reaches,
                 double scale, RiverWater& storage) {
    if (ctx.landform->channels) storage.channels.resize(ctx.landform->channels->cuts.size());
    storage.banks.clear();
    for (const detail::RiverReach& reach : reaches) {
        const hydrology::RiverSectionFlow water = hydrology::riverSectionAtDepth(reach.section, reach.water.depthM * scale);
        if (reach.channel >= 0) {
            const std::array wetted{
                reach.section.leftRun * water.depthM / reach.section.leftRise,
                reach.section.rightRun * water.depthM / reach.section.rightRise};
            storage.channels[size_t(reach.channel)] = {reach.uncutRiseM, wetted, water.depthM,
                                                       reach.axis * water.speedMps};
        } else {
            for (const detail::BankSide& bank : reach.banks)
                storage.banks.push_back({bank.face, bank.bankCorner, bank.riseM, water.depthM, bank.runM,
                                         reach.axis * water.speedMps});
        }
    }
    std::sort(storage.banks.begin(), storage.banks.end(),
        [](const RiverBank& a, const RiverBank& b) { return a.face < b.face; });
    storage.coarseFaces.assign(ctx.grid.triangles.size() + 1, 0);
    storage.supported.assign(size_t(ctx.grid.cells), 0);
    const int32_t desc = ctx.landform->grid->descendantsPerCoarseFace();
    for (const auto& bank : storage.banks) {
        const int32_t face = bank.face / desc;
        ++storage.coarseFaces[size_t(face + 1)];
        for (const int32_t corner : ctx.grid.triangles[size_t(face)].v) storage.supported[size_t(corner)] = 1;
    }
    std::partial_sum(storage.coarseFaces.begin(), storage.coarseFaces.end(), storage.coarseFaces.begin());
}

} // namespace

void drainRivers(RiverWaterContext& ctx) {
    if (!ctx.riverWater) return;
    const auto river = std::exchange(ctx.riverWater, {});
    if (ctx.ocean.marineCellM3.empty()) return;
    for (const auto& receipt : river->receipts) {
        const size_t cell = size_t(receipt.cell);
        if (cell < ctx.ocean.marineCellM3.size()) ctx.ocean.marineCellM3[cell] = receipt.priorMarineM3;
    }
    for (const auto& restore : river->marineRestores) {
        const size_t cell = size_t(restore.cell);
        if (cell < ctx.ocean.oceanWet.size()) ctx.ocean.oceanWet[cell] = restore.priorOceanWet;
        if (cell < ctx.ocean.marinePoolLevel.size()) ctx.ocean.marinePoolLevel[cell] = restore.priorPoolLevel;
    }
    for (const auto& restore : river->freshwaterRestores) {
        const size_t cell = size_t(restore.cell);
        if (cell < ctx.hydrology.freshwaterCellM3.size()) ctx.hydrology.freshwaterCellM3[cell] = restore.priorFreshM3;
        if (cell < ctx.hydrology.freshwaterLevel.size()) ctx.hydrology.freshwaterLevel[cell] = restore.priorFreshLevel;
    }
    ctx.ocean.surfaceWater = river->priorSurfaceWater;
    ctx.ocean.seaLevel = river->priorSeaLevel;
    ctx.hydrology.freshwaterVolume = river->priorFreshwaterVolume;
    ctx.ocean.marineSourceCell = river->priorMarineSourceCell;
}

void reserveRiverBudget(RiverWaterContext& ctx, const hydrology::RiverFunding& funding) {
    if (ctx.riverWater || !(funding.reservedBudgetM3 > 0.0)) return;
    const auto& allowance = funding.marineAllowanceM3;
    if (allowance.size() != ctx.ocean.marineCellM3.size()) return;
    const auto savedMarine = ctx.ocean.marineCellM3;
    double exposed = 0.0;
    for (size_t i = 0; i < savedMarine.size(); ++i) exposed += std::min(allowance[i], savedMarine[i]);
    if (exposed <= 0.0) return;

    const double share = std::min(1.0, funding.reservedBudgetM3 / exposed);
    std::vector<double> marine = savedMarine;
    double paid = 0.0;
    for (size_t i = 0; i < marine.size(); ++i) {
        const double before = marine[i];
        const double debit = share * std::min(allowance[i], before);
        marine[i] -= debit;
        if (before - marine[i] > debit) marine[i] = std::nextafter(marine[i], before);
        paid += before - marine[i];
    }
    if (paid <= 0.0) return;

    const auto beforeOceanWet = ctx.ocean.oceanWet;
    const auto beforePoolLevel = ctx.ocean.marinePoolLevel;
    const auto beforeFreshM3 = ctx.hydrology.freshwaterCellM3;
    const auto beforeFreshLevel = ctx.hydrology.freshwaterLevel;
    auto storage = std::make_shared<RiverWater>();
    storage->volumeM3 = paid;
    storage->allocatedM3 = 0.0;
    storage->reachesFilled = false;
    storage->priorSurfaceWater = ctx.ocean.surfaceWater;
    storage->priorSeaLevel = ctx.ocean.seaLevel;
    storage->priorFreshwaterVolume = ctx.hydrology.freshwaterVolume;
    storage->priorMarineSourceCell = ctx.ocean.marineSourceCell;

    ctx.ocean.marineCellM3 = std::move(marine);
    ctx.riverWater = storage;
    const ocean::StandingWaterInput waterIn{
        ctx.grid, ctx.topography.elevation, ctx.ocean,
        {ctx.hydrology.freshwaterCellM3, ctx.hydrology.freshwaterLevel, ctx.hydrology.freshwaterVolume},
        paid, ctx.waterInventory};
    if (!ocean::settleMarineDrawdownFast(waterIn, false))
        ocean::settleStandingWater(waterIn, false, false);

    for (size_t i = 0; i < savedMarine.size(); ++i) {
        if (ctx.ocean.marineCellM3[i] != savedMarine[i]) storage->receipts.push_back({int32_t(i), savedMarine[i]});
        const uint8_t priorWet = i < beforeOceanWet.size() ? beforeOceanWet[i] : 0;
        const double priorPool = i < beforePoolLevel.size() ? beforePoolLevel[i] : ocean::DryWaterLevel;
        if ((i < ctx.ocean.oceanWet.size() && ctx.ocean.oceanWet[i] != priorWet)
            || (i < ctx.ocean.marinePoolLevel.size() && ctx.ocean.marinePoolLevel[i] != priorPool)) {
            storage->marineRestores.push_back({int32_t(i), priorPool, priorWet});
        }
        const double priorFreshM3 = i < beforeFreshM3.size() ? beforeFreshM3[i] : 0.0;
        const double priorFreshLvl = i < beforeFreshLevel.size() ? beforeFreshLevel[i] : ocean::DryWaterLevel;
        if ((i < ctx.hydrology.freshwaterCellM3.size() && ctx.hydrology.freshwaterCellM3[i] != priorFreshM3)
            || (i < ctx.hydrology.freshwaterLevel.size() && ctx.hydrology.freshwaterLevel[i] != priorFreshLvl)) {
            storage->freshwaterRestores.push_back({int32_t(i), priorFreshM3, priorFreshLvl});
        }
    }
}

void fillRivers(RiverWaterContext& ctx, const hydrology::RiverFunding& funding, double years, core::Workers* workers) {
    if (!ctx.landform || !(years > 0.0)) return;
    if (ctx.riverWater && ctx.riverWater->reachesFilled) return;

    const bool preReserved = ctx.riverWater != nullptr;
    const double seconds = years * astronomy::JulianYear;
    if (preReserved) {
        // Strict one-way CatchmentGrid allocation within the pre-owned TectonicGrid budget:
        // never mutates ocean.marineCellM3, ocean.seaLevel, ocean.oceanWet, marinePoolLevel,
        // or freshwaterLevel, and never calls settleStandingWater.
        const double budgetM3 = ctx.riverWater->volumeM3;
        if (!(budgetM3 > 0.0)) return;
        auto reaches = detail::resolveRiverReaches(ctx, seconds, workers);
        const double initialScale = detail::riverDepthScale(reaches, budgetM3);
        for (detail::RiverReach& reach : reaches)
            reach.water = hydrology::riverSectionAtDepth(reach.section, reach.water.depthM * initialScale);
        std::erase_if(reaches, [&](const detail::RiverReach& reach) {
            return !detail::fitsReach(reach, reach.water, detail::reachVolume(reach, reach.water.depthM), seconds);
        });
        double allocated = 0.0;
        double scale = 1.0;
        while (!reaches.empty()) {
            double wanted = 0.0;
            for (const detail::RiverReach& reach : reaches) wanted += detail::reachVolume(reach, reach.water.depthM);
            if (wanted <= 0.0) break;
            allocated = std::min(wanted, budgetM3);
            scale = detail::riverDepthScale(reaches, allocated);
            const size_t beforeCount = reaches.size();
            std::erase_if(reaches, [&](const detail::RiverReach& reach) {
                const hydrology::RiverSectionFlow water = hydrology::riverSectionAtDepth(reach.section, reach.water.depthM * scale);
                return !detail::fitsReach(reach, water, detail::reachVolume(reach, water.depthM), seconds);
            });
            if (reaches.size() == beforeCount) break;
        }
        auto storage = std::make_shared<RiverWater>(*ctx.riverWater);
        if (!reaches.empty()) {
            packReaches(ctx, reaches, scale, *storage);
            storage->allocatedM3 = allocated;
        } else {
            storage->allocatedM3 = 0.0;
        }
        storage->reachesFilled = true;
        ctx.riverWater = std::move(storage);
        return;
    }

    // Standalone direct-funding path (used by focused valley fixtures): debits only
    // within funding.availableM3 without calling settleStandingWater or mutating upstream heads.
    if (!(funding.availableM3 > 0.0)) return;
    const auto& allowance = funding.marineAllowanceM3;
    if (allowance.size() != ctx.ocean.marineCellM3.size()) return;
    const auto& beforeMarine = ctx.ocean.marineCellM3;
    double exposed = 0.0;
    for (size_t i = 0; i < beforeMarine.size(); ++i) exposed += std::min(allowance[i], beforeMarine[i]);
    if (exposed <= 0.0) return;

    auto reaches = detail::resolveRiverReaches(ctx, seconds, workers);
    const double initialScale = detail::riverDepthScale(reaches, std::min(funding.availableM3, exposed));
    for (detail::RiverReach& reach : reaches)
        reach.water = hydrology::riverSectionAtDepth(reach.section, reach.water.depthM * initialScale);
    std::erase_if(reaches, [&](const detail::RiverReach& reach) {
        return !detail::fitsReach(reach, reach.water, detail::reachVolume(reach, reach.water.depthM), seconds);
    });
    std::vector<double> marine;
    double paid = 0.0;
    double scale = 0.0;
    while (!reaches.empty()) {
        double wanted = 0.0;
        for (const detail::RiverReach& reach : reaches) wanted += detail::reachVolume(reach, reach.water.depthM);
        if (wanted <= 0.0) return;
        const double share = std::min({1.0, wanted / exposed, funding.availableM3 / exposed});
        marine = beforeMarine;
        paid = 0.0;
        for (size_t i = 0; i < marine.size(); ++i) {
            const double before = marine[i];
            const double debit = share * std::min(allowance[i], before);
            marine[i] -= debit;
            if (before - marine[i] > debit) marine[i] = std::nextafter(marine[i], before);
            paid += before - marine[i];
        }
        if (paid <= 0.0) return;
        scale = detail::riverDepthScale(reaches, paid);
        const size_t beforeCount = reaches.size();
        std::erase_if(reaches, [&](const detail::RiverReach& reach) {
            const hydrology::RiverSectionFlow water = hydrology::riverSectionAtDepth(reach.section, reach.water.depthM * scale);
            return !detail::fitsReach(reach, water, detail::reachVolume(reach, water.depthM), seconds);
        });
        if (reaches.size() == beforeCount) break;
    }
    if (reaches.empty()) return;

    auto storage = std::make_shared<RiverWater>();
    storage->volumeM3 = paid;
    storage->allocatedM3 = paid;
    storage->reachesFilled = true;
    storage->priorSurfaceWater = ctx.ocean.surfaceWater;
    storage->priorSeaLevel = ctx.ocean.seaLevel;
    storage->priorFreshwaterVolume = ctx.hydrology.freshwaterVolume;
    storage->priorMarineSourceCell = ctx.ocean.marineSourceCell;
    packReaches(ctx, reaches, scale, *storage);
    for (size_t i = 0; i < beforeMarine.size(); ++i)
        if (marine[i] != beforeMarine[i]) storage->receipts.push_back({int32_t(i), beforeMarine[i]});
    ctx.ocean.marineCellM3 = std::move(marine);
    ctx.riverWater = std::move(storage);
}

} // namespace derivean::channels
