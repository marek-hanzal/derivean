#include "hydrology/fn/RiverWaterInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "geomorphology/type/Landform.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "hydrology/fn/ChannelMesh.hpp"
#include "hydrology/fn/ChannelProfile.hpp"
#include "hydrology/fn/RiverSection.hpp"
#include "hydrology/type/Channels.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "planet/type/Planet.hpp"
#include "ocean/fn/Marine.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <utility>

namespace derivean::hydrology {

void drainRivers(planet::Planet& planet) {
    if (!planet.riverWater) return;
    const auto river = std::exchange(planet.riverWater, {});
    if (planet.ocean.marineCellM3.empty()) return;
    for (const auto& receipt : river->receipts) {
        const size_t cell = size_t(receipt.cell);
        if (cell < planet.ocean.marineCellM3.size()) planet.ocean.marineCellM3[cell] = receipt.priorMarineM3;
    }
    for (const auto& restore : river->marineRestores) {
        const size_t cell = size_t(restore.cell);
        if (cell < planet.ocean.oceanWet.size()) planet.ocean.oceanWet[cell] = restore.priorOceanWet;
        if (cell < planet.ocean.marinePoolLevel.size()) planet.ocean.marinePoolLevel[cell] = restore.priorPoolLevel;
    }
    for (const auto& restore : river->freshwaterRestores) {
        const size_t cell = size_t(restore.cell);
        if (cell < planet.hydrology.freshwaterCellM3.size()) planet.hydrology.freshwaterCellM3[cell] = restore.priorFreshM3;
        if (cell < planet.hydrology.freshwaterLevel.size()) planet.hydrology.freshwaterLevel[cell] = restore.priorFreshLevel;
    }
    planet.ocean.surfaceWater = river->priorSurfaceWater;
    planet.ocean.seaLevel = river->priorSeaLevel;
    planet.hydrology.freshwaterVolume = river->priorFreshwaterVolume;
    planet.ocean.marineSourceCell = river->priorMarineSourceCell;
}

void fillRivers(planet::Planet& planet, const RiverFunding& funding, double years, core::Workers* workers) {
    if (!planet.landform || planet.riverWater || !(funding.availableM3 > 0.0) || !(years > 0.0)) return;
    const auto& allowance = funding.marineAllowanceM3;
    if (allowance.size() != planet.ocean.marineCellM3.size()) return;
    const auto& beforeMarine = planet.ocean.marineCellM3;
    double exposed = 0.0;
    for (size_t i = 0; i < beforeMarine.size(); ++i) exposed += std::min(allowance[i], beforeMarine[i]);
    if (exposed <= 0.0) return;
    const double seconds = years * astronomy::JulianYear;
    auto reaches = detail::resolveRiverReaches(planet, seconds, workers);
    const double initialScale = detail::riverDepthScale(reaches, std::min(funding.availableM3, exposed));
    for (detail::RiverReach& reach : reaches)
        reach.water = riverSectionAtDepth(reach.section, reach.water.depthM * initialScale);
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
            const RiverSectionFlow water = riverSectionAtDepth(reach.section, reach.water.depthM * scale);
            return !detail::fitsReach(reach, water, detail::reachVolume(reach, water.depthM), seconds);
        });
        if (reaches.size() == beforeCount) break;
    }
    if (reaches.empty()) return;

    const auto savedMarine = beforeMarine;
    const auto beforeOceanWet = planet.ocean.oceanWet;
    const auto beforePoolLevel = planet.ocean.marinePoolLevel;
    const auto beforeFreshM3 = planet.hydrology.freshwaterCellM3;
    const auto beforeFreshLevel = planet.hydrology.freshwaterLevel;
    auto storage = std::make_shared<RiverWater>();
    if (planet.landform->channels) storage->channels.resize(planet.landform->channels->cuts.size());
    storage->priorSurfaceWater = planet.ocean.surfaceWater;
    storage->priorSeaLevel = planet.ocean.seaLevel;
    storage->priorFreshwaterVolume = planet.hydrology.freshwaterVolume;
    storage->priorMarineSourceCell = planet.ocean.marineSourceCell;
    for (const detail::RiverReach& reach : reaches) {
        const RiverSectionFlow water = riverSectionAtDepth(reach.section, reach.water.depthM * scale);
        if (reach.channel >= 0) {
            const std::array wetted{
                reach.section.leftRun * water.depthM / reach.section.leftRise,
                reach.section.rightRun * water.depthM / reach.section.rightRise};
            storage->channels[size_t(reach.channel)] = {reach.uncutRiseM, wetted, water.depthM,
                                                        reach.axis * water.speedMps};
        } else {
            for (const detail::BankSide& bank : reach.banks)
                storage->banks.push_back({bank.face, bank.bankCorner, bank.riseM, water.depthM, bank.runM,
                                          reach.axis * water.speedMps});
        }
    }
    storage->volumeM3 = paid;
    std::sort(storage->banks.begin(), storage->banks.end(),
        [](const RiverBank& a, const RiverBank& b) { return a.face < b.face; });
    storage->coarseFaces.resize(planet.grid->triangles.size() + 1);
    storage->supported.resize(size_t(planet.grid->cells));
    for (const auto& bank : storage->banks) {
        const int32_t face = bank.face / 16;
        ++storage->coarseFaces[size_t(face + 1)];
        for (const int32_t corner : planet.grid->triangles[size_t(face)].v) storage->supported[size_t(corner)] = 1;
    }
    std::partial_sum(storage->coarseFaces.begin(), storage->coarseFaces.end(), storage->coarseFaces.begin());
    planet.ocean.marineCellM3 = std::move(marine);
    planet.riverWater = storage;
    const ocean::StandingWaterInput waterIn{
        *planet.grid, planet.topography.elevation, planet.ocean,
        {planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel, planet.hydrology.freshwaterVolume},
        planet.riverWater ? planet.riverWater->volumeM3 : 0.0, planet.ledger.waterInventory};
    if (!ocean::settleMarineDrawdownFast(waterIn, false))
        ocean::settleStandingWater(waterIn, false, false);
    // Record exact pre-river values for every modified cell so drainRivers restores
    // the pre-river standing equilibrium bit-for-bit without pumping ocean water into lakes.
    for (size_t i = 0; i < savedMarine.size(); ++i) {
        if (planet.ocean.marineCellM3[i] != savedMarine[i]) storage->receipts.push_back({int32_t(i), savedMarine[i]});
        const uint8_t priorWet = i < beforeOceanWet.size() ? beforeOceanWet[i] : 0;
        const double priorPool = i < beforePoolLevel.size() ? beforePoolLevel[i] : ocean::DryWaterLevel;
        if ((i < planet.ocean.oceanWet.size() && planet.ocean.oceanWet[i] != priorWet)
            || (i < planet.ocean.marinePoolLevel.size() && planet.ocean.marinePoolLevel[i] != priorPool)) {
            storage->marineRestores.push_back({int32_t(i), priorPool, priorWet});
        }
        const double priorFreshM3 = i < beforeFreshM3.size() ? beforeFreshM3[i] : 0.0;
        const double priorFreshLvl = i < beforeFreshLevel.size() ? beforeFreshLevel[i] : ocean::DryWaterLevel;
        if ((i < planet.hydrology.freshwaterCellM3.size() && planet.hydrology.freshwaterCellM3[i] != priorFreshM3)
            || (i < planet.hydrology.freshwaterLevel.size() && planet.hydrology.freshwaterLevel[i] != priorFreshLvl)) {
            storage->freshwaterRestores.push_back({int32_t(i), priorFreshM3, priorFreshLvl});
        }
    }
}

RiverWaterSample sampleRiver(const planet::Planet& planet, const grid::TriangleSample& coarse,
                             geometry::Vec3 direction, double footprintM, int32_t coarseFace) {
    if (!planet.riverWater || !planet.landform) return {};
    const auto& storage = *planet.riverWater;
    const auto& cuts = planet.landform->channels;
    if (cuts && !cuts->supported.empty() && storage.channels.size() == cuts->cuts.size() &&
        cuts->supported[size_t(coarse.v[0])] && cuts->supported[size_t(coarse.v[1])] &&
        cuts->supported[size_t(coarse.v[2])]) {
        const int32_t cf = coarseFace >= 0 ? coarseFace : grid::coarseFaceOf(*planet.grid, coarse.v);
        for (uint32_t slot = cuts->faceOffsets[size_t(cf)]; slot < cuts->faceOffsets[size_t(cf) + 1]; ++slot) {
            const uint32_t i = cuts->faceIndices[slot];
            const auto& water = storage.channels[i];
            if (water.depthM <= 0.0 || footprintM > std::max(water.wettedRunM[0], water.wettedRunM[1])) continue;
            const auto& channel = cuts->cuts[i];
            const double incision = std::accumulate(channel.depthM.begin(), channel.depthM.end(), 0.0);
            for (int side = 0; side < 2; ++side) {
                if (footprintM > water.wettedRunM[size_t(side)]) continue;
                const auto point = channelWeights(channel, side, direction);
                if (!point.inside) continue;
                const double depth = sampleChannelWaterDepth(point.bary, channel.fraction[size_t(side)], incision,
                                                             water.uncutRiseM[size_t(side)], water.depthM);
                if (depth > 0.0) return {depth, cross(water.flowAxis, direction)};
            }
        }
    }
    if (storage.supported.empty() || !storage.supported[size_t(coarse.v[0])] ||
        !storage.supported[size_t(coarse.v[1])] || !storage.supported[size_t(coarse.v[2])]) return {};
    const auto& detail = *planet.landform->grid;
    if (footprintM > 0.5 * detail.meanSpacing) return {};
    int32_t face = -1;
    const auto fine = grid::locateDetailTriangle(detail, coarse, &face, coarseFace);
    const auto begin = storage.banks.begin() + storage.coarseFaces[size_t(face / 16)];
    const auto end = storage.banks.begin() + storage.coarseFaces[size_t(face / 16 + 1)];
    const auto bank = std::lower_bound(begin, end, face,
        [](const RiverBank& candidate, int32_t id) { return candidate.face < id; });
    if (bank == end || bank->face != face) return {};
    const double fraction = bank->depthM / bank->riseM;
    if (footprintM > bank->runM * fraction) return {};
    const double depth = bank->depthM - bank->riseM * fine.w[bank->bankCorner];
    if (depth <= 0.0) return {};
    return {depth, cross(bank->flowAxis, direction)};
}

} // namespace derivean::hydrology
