#include "terrain/fn/TerrainInternal.hpp"
#include "terrain/fn/TerrainImpactInternal.hpp"

#include "impacts/fn/Impacts.hpp"
#include "ocean/constant/SeaLevel.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::terrain {
namespace {

struct SpanKey {
    const void* ptr{};
    size_t size{};
    bool operator==(const SpanKey&) const = default;
};

template <typename C> SpanKey spanKey(const C& c) { return {c.data(), c.size()}; }

struct ContextHeader {
    const grid::IcoGrid* gridPtr{};
    size_t gridCells{};
    const landform::Landform* landformPtr{};
    SpanKey landformRelief{};
    double landformYears{}, filterMeters{}, seaLevel{}, surfaceWater{};
    SpanKey elev{}, mask{}, pool{}, fresh{}, craters{};
    std::array<double, 6> landformScalars{};
    std::array<SpanKey, 15> landformSpans{};
    bool operator==(const ContextHeader&) const = default;
};

ContextHeader makeContextHeader(const TerrainContext& ctx, double filterMeters) {
    ContextHeader h{};
    h.gridPtr = &ctx.grid;
    h.gridCells = size_t(ctx.grid.cells);
    h.landformPtr = ctx.landform;
    if (ctx.landform) {
        h.landformRelief = spanKey(ctx.landform->relief);
        h.landformYears = ctx.landform->years;
        h.filterMeters = filterMeters;
        h.landformScalars = {ctx.lithosphereM, ctx.surfaceThermalResponse, ctx.mantlePotentialKelvin,
                             ctx.surfacePressurePa, ctx.time, ctx.climate.surfaceKelvin};
        h.landformSpans = {
            spanKey(ctx.crust.magmaShare), spanKey(ctx.crust.felsic), spanKey(ctx.crust.basalt),
            spanKey(ctx.crust.sediment), spanKey(ctx.crust.basaltSediment), spanKey(ctx.crust.alteredCrust),
            spanKey(ctx.crust.magmaticCrust), spanKey(ctx.crust.geotherm), spanKey(ctx.crust.cratonKeel),
            spanKey(ctx.crust.underplateAnomalyK), spanKey(ctx.crust.crustAge), spanKey(ctx.lid.solidLid),
            spanKey(ctx.mantleTemp), spanKey(ctx.hydrology.freshwaterCellM3), spanKey(ctx.ocean.marineCellM3),
        };
    }
    h.seaLevel = ctx.ocean.seaLevel;
    h.surfaceWater = ctx.ocean.surfaceWater;
    h.elev = spanKey(ctx.topography.elevation);
    h.mask = spanKey(ctx.ocean.oceanMask);
    h.pool = spanKey(ctx.ocean.marinePoolLevel);
    h.fresh = spanKey(ctx.hydrology.freshwaterLevel);
    h.craters = spanKey(ctx.impacts.craters);
    return h;
}

uint64_t hashTouchedCells(const TerrainContext& ctx, std::span<const int32_t> cells) {
    uint64_t h = 0xcbf29ce484222325ULL;
    auto mix64 = [&](uint64_t v) { h = (h ^ v) * 0x100000001b3ULL; };
    auto mixF = [&](float v) { mix64(uint64_t(std::bit_cast<uint32_t>(v))); };
    auto mixD = [&](double v) { mix64(std::bit_cast<uint64_t>(v)); };
    const bool hasMask = !ctx.ocean.oceanMask.empty();
    const bool hasPool = !ctx.ocean.marinePoolLevel.empty();
    const bool hasFresh = !ctx.hydrology.freshwaterLevel.empty();
    const bool hasLandform = ctx.landform != nullptr;
    for (int32_t idx : cells) {
        const size_t i = size_t(idx);
        mixF(ctx.topography.elevation[i]);
        if (hasMask) mixF(ctx.ocean.oceanMask[i]);
        if (hasPool) mixD(ctx.ocean.marinePoolLevel[i]);
        if (hasFresh) mixF(ctx.hydrology.freshwaterLevel[i]);
        if (hasLandform) {
            mixF(ctx.crust.magmaShare[i]);
            mixD(ctx.crust.felsic[i]);
            mixD(ctx.crust.basalt[i]);
            mixD(ctx.crust.sediment[i]);
            if (i < ctx.crust.basaltSediment.size()) mixD(ctx.crust.basaltSediment[i]);
            if (i < ctx.crust.geotherm.size()) mixF(ctx.crust.geotherm[i]);
            if (i < ctx.crust.cratonKeel.size()) mixF(ctx.crust.cratonKeel[i]);
            if (i < ctx.crust.underplateAnomalyK.size()) mixF(ctx.crust.underplateAnomalyK[i]);
            if (i < ctx.crust.crustAge.size()) mixF(ctx.crust.crustAge[i]);
            if (i < ctx.lid.solidLid.size()) mixF(ctx.lid.solidLid[i]);
            if (i < ctx.mantleTemp.size()) mixF(ctx.mantleTemp[i]);
            if (i < ctx.hydrology.freshwaterCellM3.size()) mixD(ctx.hydrology.freshwaterCellM3[i]);
            if (i < ctx.ocean.marineCellM3.size()) mixD(ctx.ocean.marineCellM3[i]);
            if (i < ctx.crust.alteredCrust.size()) {
                const auto& a = ctx.crust.alteredCrust[i];
                mixD(a.granulite); mixD(a.residue); mixD(a.sedimentPoreWater);
            }
            if (i < ctx.crust.magmaticCrust.size()) {
                const auto& m = ctx.crust.magmaticCrust[i];
                mixD(m.lava.volume); mixD(m.felsic.volume); mixD(m.intrusion.volume);
            }
        }
    }
    return h;
}

struct CachedCraterEntry {
    bool boundsReady{}, statusReady{}, scaleReady{};
    impacts::CraterReliefBounds bounds{};
    FootprintWaterStatus status{};
    std::vector<int32_t> touchedCells;
    uint64_t touchedHash{};
    double scale{1.0};
    std::vector<size_t> overlapIndices;
};

struct ImpactGuardSlot {
    bool valid{};
    uint64_t lastUsed{};
    ContextHeader header{};
    std::vector<impacts::ImpactCrater> craters;
    std::vector<CachedCraterEntry> entries;
    std::vector<double> scales;
};

constexpr size_t kCacheSlots = 4;
struct ImpactGuardCache {
    std::array<ImpactGuardSlot, kCacheSlots> slots{};
    uint64_t useClock{};
    ImpactFootprintScratch scratch{};
};

ImpactGuardCache& guardCache() { static thread_local ImpactGuardCache tls; return tls; }

ImpactGuardSlot& acquireSlot(ImpactGuardCache& cache, const ContextHeader& hdr,
                             const std::vector<impacts::ImpactCrater>& craters) {
    size_t lru = 0;
    for (size_t s = 0; s < kCacheSlots; ++s) {
        if (cache.slots[s].valid && cache.slots[s].header == hdr) {
            cache.slots[s].lastUsed = ++cache.useClock;
            return cache.slots[s];
        }
        if (!cache.slots[s].valid || cache.slots[s].lastUsed < cache.slots[lru].lastUsed) lru = s;
    }
    auto& slot = cache.slots[lru];
    slot.valid = true;
    slot.lastUsed = ++cache.useClock;
    slot.header = hdr;
    slot.craters = craters;
    slot.entries.resize(craters.size());
    for (auto& e : slot.entries) e.boundsReady = e.statusReady = e.scaleReady = false;
    slot.scales.assign(craters.size(), 1.0);
    return slot;
}

} // namespace

void applyImpactRelief(const TerrainContext& ctx, geometry::Vec3 u, int32_t,
                       double filterMeters, TerrainColumn& column, geometry::Vec3& gradient,
                       TerrainBreakdown* breakdown) {
    const auto& craters = ctx.impacts.craters;
    if (craters.empty()) return;
    auto& cache = guardCache();
    auto& sc = cache.scratch;
    sc.reaching.clear();
    const size_t n = craters.size();
    for (size_t i = 0; i < n; ++i)
        if (isActiveCrater(craters[i]) && dot(u, craters[i].unitDir) >= craters[i].cosReach) sc.reaching.push_back(i);
    if (sc.reaching.empty()) return;

    const bool hasAnyWater = (ctx.ocean.surfaceWater > 0.0 && ctx.ocean.seaLevel != ocean::DryWaterLevel)
        || !ctx.ocean.marinePoolLevel.empty() || !ctx.hydrology.freshwaterLevel.empty();
    std::span<const double> scaleSpan{};
    if (hasAnyWater) {
        auto& slot = acquireSlot(cache, makeContextHeader(ctx, filterMeters), craters);
        bool anyCraterChanged = false;
        for (size_t j = 0; j < n; ++j) {
            if (!(slot.craters[j] == craters[j])) {
                slot.craters[j] = craters[j];
                auto& e = slot.entries[j];
                e.boundsReady = e.statusReady = e.scaleReady = false;
                anyCraterChanged = true;
            }
        }
        if (anyCraterChanged) for (auto& e : slot.entries) e.scaleReady = false;

        const auto getBounds = [&](size_t idx) -> const impacts::CraterReliefBounds& {
            auto& e = slot.entries[idx];
            if (!e.boundsReady) { e.bounds = impacts::craterReliefBounds(craters[idx]); e.boundsReady = true; }
            return e.bounds;
        };
        const auto validateStatus = [&](size_t idx) -> bool {
            auto& e = slot.entries[idx];
            if (e.statusReady) {
                if (hashTouchedCells(ctx, e.touchedCells) == e.touchedHash) return true;
                e.statusReady = e.scaleReady = false;
            }
            e.status = classifyCraterFootprint(ctx, craters[idx], getBounds(idx), filterMeters, sc, e.touchedCells);
            e.touchedHash = hashTouchedCells(ctx, e.touchedCells);
            e.statusReady = true;
            return false;
        };

        // Enforce water-volume conservation on the final composed terrain for both resolved
        // (`excavatedOnGrid`) and unresolved craters via a cached spatially constant per-crater scale.
        for (size_t i : sc.reaching) {
            auto& ei = slot.entries[i];
            const bool selfUnchanged = validateStatus(i);
            bool scaleValid = ei.scaleReady && selfUnchanged;
            if (scaleValid) {
                for (size_t j : ei.overlapIndices)
                    if (!validateStatus(j)) scaleValid = false;
            }
            if (!scaleValid) {
                const auto& bi = getBounds(i);
                const auto& si = ei.status;
                ei.overlapIndices.clear();
                if (si.regime == WaterRegime::ShorelineCrossing) { ei.scale = 0.0; }
                else if (si.regime == WaterRegime::NoWater || si.singleScale <= 0.0) { ei.scale = si.singleScale; }
                else {
                    const bool wet = (si.regime == WaterRegime::AllWet);
                    const auto ampOf = [wet](const impacts::CraterReliefBounds& b) { return wet ? b.maxPositiveM : b.maxNegativeM; };
                    double budgetSum = si.singleScale * ampOf(bi);
                    for (size_t j = 0; j < n; ++j) {
                        if (j == i || !isActiveCrater(craters[j])) continue;
                        if (!footprintsOverlap(craters[i], bi.activeRadiusM, craters[j], craters[j].ejectaRadiusM)) continue;
                        const auto& bj = getBounds(j);
                        if (!footprintsOverlap(craters[i], bi.activeRadiusM, craters[j], bj.activeRadiusM)) continue;
                        ei.overlapIndices.push_back(j);
                        validateStatus(j);
                        if (const auto& sj = slot.entries[j].status; sj.regime == si.regime)
                            budgetSum += sj.singleScale * ampOf(bj);
                    }
                    ei.scale = budgetSum > 0.0 ? si.singleScale * std::min(1.0, si.minMarginM / budgetSum) : si.singleScale;
                }
                ei.scaleReady = true;
            }
            slot.scales[i] = ei.scale;
        }
        scaleSpan = slot.scales;
    }
    const impacts::ImpactRelief impact = impacts::evaluateImpactRelief(craters, u, filterMeters, ctx.time, scaleSpan);
    if (impact.offset != 0.0 || impact.residualHeatK > 0.0) {
        column.ground += impact.offset; gradient = gradient + impact.grad; column.impactHeatK = impact.residualHeatK;
        if (breakdown) breakdown->impactOffsetM = impact.offset;
    }
}

} // namespace derivean::terrain
