#include "volcanism/fn/VolcanicFlowInternal.hpp"

#include "geometry/constant/Sphere.hpp"
#include "petrology/fn/TephraFall.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::volcanism {
namespace {

VolcanicFlowRegion& regionFor(VolcanicFlowState& state, const PlannedFlow& flow) {
    const auto [it, fresh] = state.regions.try_emplace(flow.event.cell);
    auto& region = it->second;
    if (fresh) {
        region.site = flow.event.cell;
        region.anchor = geometry::anchorAt(flow.event.unitDir);
        region.silicic = flow.event.silicic;
        constexpr double overlapChord = 2.0 * VolcanicFlowCellM * (VolcanicFlowHalfCells + 1) * 1.42 / geometry::PlanetRadius;
        for (const auto& [otherSite, other] : state.regions) {
            if (otherSite == region.site) continue;
            const geometry::Vec3 separation = region.anchor.up - other.anchor.up;
            if (dot(separation, separation) >= overlapChord * overlapChord) continue;
            state.overlappingSites.insert(region.site);
            state.overlappingSites.insert(otherSite);
        }
        auto& snapshot = editVolcanicSnapshot(state);
        size_t existingIdx = snapshot.regions.size();
        for (size_t idx = 0; idx < snapshot.regions.size(); ++idx) {
            const auto& dep = snapshot.regions[idx];
            if (!dep) continue;
            const geometry::Vec3 sep = region.anchor.up - dep->anchor.up;
            const double sep2 = dot(sep, sep);
            if (sep2 <= 1.0e-20 && existingIdx == snapshot.regions.size()) {
                existingIdx = idx;
                region.anchor = dep->anchor;
            } else if (sep2 < overlapChord * overlapChord) {
                state.overlappingSites.insert(region.site);
            }
        }
        if (existingIdx < snapshot.regions.size()) {
            region.depositIndex = existingIdx;
        } else {
            region.depositIndex = snapshot.regions.size();
            auto deposits = std::make_shared<VolcanicDepositRegion>();
            deposits->anchor = region.anchor;
            snapshot.regions.push_back(std::move(deposits));
        }
    }
    region.source = flow.event.id;
    return region;
}

void layProximal(VolcanicDepositRegion& deposits, double volume, double totalVolume, VolcanicFlowEdits& edits) {
    if (!(volume > 0.0)) return;
    // Use the existing vent-centred fallout law, caching the normalized stencil by totalVolume
    // so 12 s LavaTicks do not recompute up to 3,249 fallThickness evaluations or heap-allocate.
    struct ProximalStencilCache {
        double cachedTotal{-1.0};
        std::vector<std::pair<uint32_t, double>> cells;
        double weightSum{1.0};
    };
    static thread_local ProximalStencilCache cache;
    if (cache.cachedTotal != totalVolume || cache.cells.empty()) {
        cache.cachedTotal = totalVolume;
        cache.cells.clear();
        cache.weightSum = 0.0;
        const petrology::Fall fall = petrology::coneFall({}, totalVolume);
        const petrology::FallLaw law = petrology::fallLaw(fall);
        const int radius = std::min(28, std::max(1, int(std::ceil(5.0 * fall.length / VolcanicFlowCellM))));
        for (int z = -radius; z <= radius; ++z) for (int x = -radius; x <= radius; ++x) {
            const double weight = petrology::fallThickness(fall, law, {x * VolcanicFlowCellM, z * VolcanicFlowCellM});
            if (weight <= 0.0) continue;
            cache.cells.emplace_back(volcanicFlowCell(x, z), weight);
            cache.weightSum += weight;
        }
        if (cache.cells.empty()) { cache.cells.emplace_back(SourceCell, 1.0); cache.weightSum = 1.0; }
    }
    const double thickness = volcanicMobileHeight(VolcanicFlowKind::Pyroclastic, volume) / cache.weightSum;
    for (const auto& [cell, weight] : cache.cells) {
        auto& deposit = editVolcanicDepositCell(deposits, cell);
        deposit.pyroclastM += float(thickness * weight);
        deposit.pyroclastMaterial = material::Material::LapilliTuff;
        deposit.surfaceMaterial = deposit.pyroclastMaterial;
        deposit.lastLayerSeconds = edits.timeSeconds;
        edits.touch(cell);
    }
}

struct VolcanicDebit {
    double felsicM3{};
    double basaltM3{};
    double total() const { return felsicM3 + basaltM3; }
};

// Conservatively debit emitted dense-rock volcanic volume (lava + pyroclast + proximal + ash)
// from local ctx.crust.magmaticCrust (or deep mantle feeder ledger) into ctx.liveVolcanic*
// rather than double-crediting ctx.crust.{felsic,basalt,sediment} alongside VolcanicDepositRegion.
// Exsolved magmatic H2O enters atmospheric vapour directly without mutating dry freshwaterCellM3.
VolcanicDebit debitVolcanicEmission(VolcanicFlowContext& ctx, int32_t siteCell, bool silicic, double totalM3) {
    if (!(totalM3 > 0.0) || !ctx.grid || siteCell < 0) return {};
    const size_t n = size_t(ctx.grid->cells);
    const size_t i = size_t(siteCell);
    if (i >= n) return {};

    auto takeStock = [&](tectonics::MagmaticStock& stock, double wanted) {
        if (!(wanted > 0.0) || !(stock.volume > 0.0)) return 0.0;
        const double taken = std::min(stock.volume, wanted);
        const double frac = taken / stock.volume;
        stock.volume = std::max(0.0, stock.volume - taken);
        stock.enthalpy = std::max(0.0, stock.enthalpy * (1.0 - frac));
        const double releasedW = stock.water * frac;
        stock.water = std::max(0.0, stock.water - releasedW);
        if (releasedW > 0.0) {
            // Exsolved volcanic steam enters the atmospheric vapour residual directly.
            const double debited = std::min(ctx.magmaticWater, releasedW);
            ctx.magmaticWater -= debited;
        }
        return taken;
    };

    double remaining = totalM3;
    VolcanicDebit debit;
    if (ctx.crust.magmaticCrust.size() == n) {
        auto& mc = ctx.crust.magmaticCrust[i];
        if (silicic) {
            const double fromFelsic = takeStock(mc.felsic, remaining);
            debit.felsicM3 += fromFelsic;
            remaining -= fromFelsic;
        } else {
            const double fromLava = takeStock(mc.lava, remaining);
            debit.basaltM3 += fromLava;
            remaining -= fromLava;
            const double fromInt = takeStock(mc.intrusion, remaining);
            debit.basaltM3 += fromInt;
            remaining -= fromInt;
        }
    }
    if (remaining > 0.0) {
        if (silicic && ctx.interiorFelsic > 0.0) {
            const double takeF = std::min(ctx.interiorFelsic, remaining);
            ctx.interiorFelsic -= takeF;
            debit.felsicM3 += takeF;
            remaining -= takeF;
        }
        if (remaining > 0.0 && ctx.interiorBasalt > 0.0) {
            const double takeB = std::min(ctx.interiorBasalt, remaining);
            ctx.interiorBasalt -= takeB;
            debit.basaltM3 += takeB;
            remaining -= takeB;
        }
    }
    ctx.liveVolcanicFelsic += debit.felsicM3;
    ctx.liveVolcanicBasalt += debit.basaltM3;
    return debit;
}

} // namespace

VolcanicDepositSnapshot& editVolcanicSnapshot(VolcanicFlowState& state) {
    auto& snapshot = state.deposits;
    if (!snapshot) snapshot = std::make_shared<VolcanicDepositSnapshot>();
    else if (snapshot.use_count() > 1) snapshot = std::make_shared<VolcanicDepositSnapshot>(*snapshot);
    return *snapshot;
}

VolcanicDepositRegion& editVolcanicRegion(VolcanicFlowState& state, size_t index) {
    auto& region = editVolcanicSnapshot(state).regions[index];
    if (region.use_count() > 1) region = std::make_shared<VolcanicDepositRegion>(*region);
    return *region;
}

std::vector<PlannedFlow> planVolcanicFlows(std::span<const seismology::GeoSite> sites, double from, double to, double& nextStart) {
    std::vector<PlannedFlow> into;
    for (const seismology::GeoSite& site : sites) {
        if (site.submarine) continue;
        const auto forecast = volcanicForecast(site, from);
        if (!forecast) continue;
        const double start = forecast->event.startSeconds;
        if (start > to) nextStart = std::min(nextStart, start);
        const auto cycleStages = volcanicFlowStages(forecast->event);
        const double lookback = std::max(forecast->event.durationSec + cycleStages.lavaDurationSeconds,
                                         cycleStages.pyroclastStartSeconds + cycleStages.pyroclastDurationSeconds - start);
        std::vector<seismology::GeoEvent> events;
        appendEruptions(std::span{&site, 1}, from - lookback, to, events);
        for (const auto& event : events) {
            const auto stages = volcanicFlowStages(event);
            const double end = std::max(stages.lavaStartSeconds + stages.lavaDurationSeconds,
                                        stages.pyroclastStartSeconds + stages.pyroclastDurationSeconds);
            if (end <= from) continue;
            const double height = plinianColumnOf(event).heightM;
            const double head = std::clamp(0.045 * height, 0.0, 550.0);
            into.push_back({event, stages, head});
            if (event.startSeconds > from) nextStart = std::min(nextStart, event.startSeconds);
            if (stages.lavaStartSeconds > from) nextStart = std::min(nextStart, stages.lavaStartSeconds);
            if (stages.pyroclastStartSeconds > from) nextStart = std::min(nextStart, stages.pyroclastStartSeconds);
        }
    }
    return into;
}

void emitVolcanicFlow(VolcanicFlowState& state, VolcanicFlowContext& ctx, const PlannedFlow& flow,
                      double from, double to, bool lavaWindow, std::map<int32_t, VolcanicFlowEdits>& changes) {
    constexpr double DenseAshRockKgM3 = 2600.0;
    const auto& s = flow.stages;
    double current = s.pyroclastRateM3S * flowOverlap(from, to, s.pyroclastStartSeconds, s.pyroclastDurationSeconds);
    double lava = lavaWindow ? s.lavaRateM3S * flowOverlap(to - LavaTick, to, s.lavaStartSeconds, s.lavaDurationSeconds) : 0.0;
    double proximal = lavaWindow ? s.proximalRateM3S * flowOverlap(to - LavaTick, to, flow.event.startSeconds, flow.event.durationSec) : 0.0;
    const double ash = lavaWindow ? (flow.event.ashRateKgS / DenseAshRockKgM3) * flowOverlap(to - LavaTick, to, flow.event.startSeconds, flow.event.durationSec) : 0.0;
    const double requested = current + lava + proximal + ash;
    if (!(requested > 0.0)) return;
    const VolcanicDebit debit = debitVolcanicEmission(ctx, flow.event.cell, flow.event.silicic, requested);
    const double sourced = debit.total();
    if (!(sourced > 0.0)) return;
    const double scale = std::min(1.0, sourced / requested);
    current *= scale;
    lava *= scale;
    proximal *= scale;
    if (!(current > 0.0 || lava > 0.0 || proximal > 0.0)) return;
    const double silica = flow.event.silicic
        ? std::lerp(0.49, flow.event.silicaMassFraction, debit.felsicM3 / sourced)
        : flow.event.silicaMassFraction;
    auto& region = regionFor(state, flow);
    if (lava > 0.0) {
        mixVolcanicMobile(region.mobile[0][SourceCell], {.volumeM3 = lava, .kelvin = flow.event.ventTemperatureK,
                          .silicaMassFraction = silica}, lava);
        state.emittedM3[0] += lava;
    }
    if (current > 0.0) {
        const double temperature = 288.0 + (flow.event.ventTemperatureK - 288.0) * 0.78;
        mixVolcanicMobile(region.mobile[1][SourceCell], {current, temperature, flow.collapseHeadM}, current);
        state.emittedM3[1] += current;
    }
    if (proximal > 0.0) {
        auto& deposit = editVolcanicRegion(state, region.depositIndex);
        auto& edits = changes[region.site];
        edits.timeSeconds = to;
        layProximal(deposit, proximal, s.proximalRateM3S * flow.event.durationSec, edits);
        state.emittedM3[1] += proximal;
        state.settledM3[1] += proximal;
    }
}

} // namespace derivean::volcanism
