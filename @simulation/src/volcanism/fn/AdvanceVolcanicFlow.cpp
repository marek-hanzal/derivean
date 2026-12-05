#include "volcanism/fn/VolcanicFlow.hpp"
#include "volcanism/fn/VolcanicFlowInternal.hpp"

#include "weather/fn/SpectralAir.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <unordered_map>

namespace derivean::volcanism {
namespace {

VolcanicFlowGround sampleGroundAt(const VolcanicFlowContext& ctx, geometry::Vec3 dir) {
    const auto surface = ctx.surface(dir, 0.0);
    const auto& d = surface.deposit;
    const double base = surface.ground - d.lavaM - d.pyroclastM + d.iceMeltM;
    const auto substrate = d.lavaM + d.pyroclastM > 0.0 ? surface.preVolcanicSurface : surface.surface;
    const double cover = d.lavaM + d.pyroclastM > 0.0 ? surface.preVolcanicCoverM : surface.coverM;
    const double ice = substrate == material::Material::Snow || substrate == material::Material::Ice ? cover + d.iceMeltM : 0.0;
    return VolcanicFlowGround{base, surface.water, surface.temperatureK, ice, substrate};
}

VolcanicFlowWeather sampleAmbientAt(const VolcanicFlowContext& ctx, const weather::SpectralAir& air, geometry::Vec3 up) {
    const auto surface = ctx.surface(up, VolcanicFlowCellM);
    const auto ambient = weather::sampleAmbientSpectralAir(air, up, surface.ground - ctx.weatherDatumM);
    return {ambient.temperature, length(ambient.wind), ambient.precipitation * (1.0 - ambient.snowShare), air.timeSeconds};
}

void insertWeatherSample(std::vector<VolcanicFlowWeather>& history, const VolcanicFlowWeather& sample) {
    const auto it = std::lower_bound(history.begin(), history.end(), sample.timeSeconds,
                                     [](const VolcanicFlowWeather& w, double t) { return w.timeSeconds < t; });
    if (it != history.end() && it->timeSeconds == sample.timeSeconds) *it = sample;
    else history.insert(it, sample);
}

void updateRegionWeather(VolcanicFlowState& state, const VolcanicFlowContext& ctx,
                         VolcanicFlowRegion& region, double from, const weather::SpectralAir* air) {
    const weather::SpectralAir* bestAir = nullptr;
    const weather::SpectralAir* earliestAir = nullptr;
    auto considerAir = [&](const weather::SpectralAir* snap) {
        if (!snap || snap->basis.nLat <= 0) return;
        if (!earliestAir || snap->timeSeconds < earliestAir->timeSeconds) earliestAir = snap;
        if (snap->timeSeconds <= from && (!bestAir || snap->timeSeconds > bestAir->timeSeconds)) bestAir = snap;
    };
    for (const weather::SpectralAir* snap : ctx.weatherBatch) considerAir(snap);
    considerAir(air);

    auto& history = state.weatherHistory[region.site];
    if (bestAir) {
        const bool alreadyCached = std::ranges::any_of(history, [&](const VolcanicFlowWeather& w) {
            return w.timeSeconds == bestAir->timeSeconds;
        });
        if (!alreadyCached) insertWeatherSample(history, sampleAmbientAt(ctx, *bestAir, region.anchor.up));
    }

    const VolcanicFlowWeather* causal = nullptr;
    for (const VolcanicFlowWeather& w : history) {
        if (w.timeSeconds <= from) causal = &w;
        else break;
    }
    if (causal) {
        region.weather = *causal;
        return;
    }
    // Fresh region with no causal snapshot <= from (e.g. caller batched weather ahead without
    // recording intermediate states): initialize from the earliest available snapshot rather than
    // falling back to stale hardcoded 288 K / 0 wind / 0 rain defaults.
    if (region.weather.timeSeconds <= -1e20) {
        if (!history.empty()) region.weather = history.front();
        else if (earliestAir) region.weather = sampleAmbientAt(ctx, *earliestAir, region.anchor.up);
    }
}

void addCooling(VolcanicFlowState& state, const VolcanicCoolingOutput& c) {
    state.lavaHeatLostJ += c.lavaHeatLostJ;
    state.groundHeatJ += c.groundHeatJ;
    state.airHeatJ += c.airHeatJ;
    state.waterHeatJ += c.waterHeatJ;
    state.steamMassKg += c.steamMassKg;
    state.iceHeatJ += c.iceHeatJ;
    state.meltWaterM3 += c.meltWaterM3;
}

} // namespace

void seedVolcanicFlowDeposits(VolcanicFlowState& state,
                              const std::shared_ptr<const VolcanicDepositSnapshot>& deposits) {
    if (!deposits || deposits->regions.empty()) return;
    auto copy = std::make_shared<VolcanicDepositSnapshot>();
    copy->revision = deposits->revision;
    copy->regions.reserve(deposits->regions.size());
    for (const auto& region : deposits->regions) {
        if (region) copy->regions.push_back(std::make_shared<VolcanicDepositRegion>(*region));
    }
    if (!copy->regions.empty()) state.deposits = std::move(copy);
}

void invalidateVolcanicGroundCache(VolcanicFlowState& state, uint64_t geologyRevision) {
    for (auto& [site, region] : state.regions) {
        (void)site;
        region.ground.clear();
    }
    state.geologyRevision = geologyRevision;
}

void recordVolcanicFlowWeather(VolcanicFlowState& state, const VolcanicFlowContext& ctx,
                               std::span<const seismology::GeoSite> sites,
                               const weather::SpectralAir& air) {
    if (air.basis.nLat <= 0) return;
    for (const seismology::GeoSite& site : sites) {
        if (site.kind != seismology::GeoEventKind::Eruption || site.submarine) continue;
        insertWeatherSample(state.weatherHistory[site.cell], sampleAmbientAt(ctx, air, site.unitDir));
    }
    for (const auto& [siteId, region] : state.regions) {
        insertWeatherSample(state.weatherHistory[siteId], sampleAmbientAt(ctx, air, region.anchor.up));
    }
}

void mergeVolcanicFlowWeather(VolcanicFlowState& state,
                              const std::map<int32_t, std::vector<VolcanicFlowWeather>>& history) {
    for (const auto& [siteId, samples] : history) {
        auto& dst = state.weatherHistory[siteId];
        for (const VolcanicFlowWeather& sample : samples) {
            insertWeatherSample(dst, sample);
        }
        size_t keep = 0;
        while (keep + 1 < dst.size() && dst[keep + 1].timeSeconds <= state.solvedSeconds) ++keep;
        if (keep > 0) dst.erase(dst.begin(), dst.begin() + ptrdiff_t(keep));
    }
}

VolcanicFlowUpdate advanceVolcanicFlows(VolcanicFlowState& state, VolcanicFlowContext& ctx,
                                        std::span<const seismology::GeoSite> sites,
                                        double target, int maxQuanta, const weather::SpectralAir* air) {
    if (!state.deposits && ctx.volcanicDeposits && !ctx.volcanicDeposits->regions.empty()) {
        seedVolcanicFlowDeposits(state, ctx.volcanicDeposits);
    }
    if (ctx.geologyRevision != state.geologyRevision) {
        invalidateVolcanicGroundCache(state, ctx.geologyRevision);
    }
    if (!state.initialized && std::isfinite(target)) {
        state.initialized = true;
        state.solvedSeconds = std::floor(target / LavaTick) * LavaTick;
    }
    VolcanicFlowUpdate out{state.deposits ? state.deposits->revision : 0, state.solvedSeconds, {}, target - state.solvedSeconds < CurrentTick};
    if (!std::isfinite(target) || target - state.solvedSeconds < CurrentTick || maxQuanta <= 0) return out;
    std::map<int32_t, VolcanicFlowEdits> changes;
    double from = state.solvedSeconds;
    double horizon = from;
    double future = NoTime;
    std::vector<PlannedFlow> flows;
    for (int completed = 0; completed < maxQuanta && target - from >= CurrentTick;) {
        if (from >= horizon) {
            horizon = std::min(target + LavaTick, from + PlanningWindow);
            future = NoTime;
            flows = planVolcanicFlows(sites, from, horizon, future);
        }
        const double lavaEnd = (std::floor(from / LavaTick) + 1.0) * LavaTick;
        const auto currentNear = [&](const PlannedFlow& flow) { return currentFeeds(flow, from, lavaEnd); };
        const bool pyro = std::ranges::any_of(state.regions, [](const auto& entry) { return currentPresent(entry.second); })
                       || std::ranges::any_of(flows, currentNear);
        const bool lava = std::ranges::any_of(state.regions, [](const auto& entry) { return lavaPresent(entry.second); });
        const bool sourceFeeds = std::ranges::any_of(flows, [&](const PlannedFlow& flow) {
            const auto& s = flow.stages;
            return s.lavaRateM3S * flowOverlap(from, lavaEnd, s.lavaStartSeconds, s.lavaDurationSeconds) > 0.0
                || s.proximalRateM3S * flowOverlap(from, lavaEnd, flow.event.startSeconds, flow.event.durationSec) > 0.0
                || flow.event.ashRateKgS * flowOverlap(from, lavaEnd, flow.event.startSeconds, flow.event.durationSec) > 0.0;
        });
        if (!pyro && !lava && !sourceFeeds) {
            double nextActive = future;
            for (const auto& flow : flows) {
                if (flow.event.startSeconds > from) nextActive = std::min(nextActive, flow.event.startSeconds);
                if (flow.stages.lavaStartSeconds > from) nextActive = std::min(nextActive, flow.stages.lavaStartSeconds);
                if (flow.stages.pyroclastStartSeconds > from) nextActive = std::min(nextActive, flow.stages.pyroclastStartSeconds);
            }
            const double skip = std::floor(std::min(target, nextActive) / LavaTick) * LavaTick;
            if (skip > from) { from = skip; horizon = std::min(horizon, from); ++completed; continue; }
        }
        const double to = pyro ? from + CurrentTick : lavaEnd;
        if (to > target) { out.ready = true; break; }
        const bool lavaWindow = to == lavaEnd;
        for (const auto& flow : flows) emitVolcanicFlow(state, ctx, flow, from, to, changes);
        const std::shared_ptr<const VolcanicDepositSnapshot> otherTerrain = state.overlappingSites.empty() ? nullptr : state.deposits;
        for (auto& [site, region] : state.regions) {
            if (!currentPresent(region) && !(lavaWindow && lavaPresent(region))) continue;
            auto& deposits = editVolcanicRegion(state, region.depositIndex);
            auto& edited = changes[site];
            edited.timeSeconds = to;
            updateRegionWeather(state, ctx, region, from, air);
            const auto ground = [&](uint32_t cell) {
                return sampleGroundAt(ctx, volcanicFlowDirection(region.anchor, cell));
            };
            VolcanicExternalHeight otherHeight;
            std::unordered_map<uint32_t, double> externalCache;
            if (state.overlappingSites.contains(site)) otherHeight = [&](uint32_t cell) {
                const auto [cache, fresh] = externalCache.try_emplace(cell);
                if (fresh) {
                    const auto deposit = sampleVolcanicDeposit(*otherTerrain, volcanicFlowDirection(region.anchor, cell), 0.0, region.depositIndex);
                    cache->second = deposit.lavaM + deposit.pyroclastM - deposit.iceMeltM;
                }
                return cache->second;
            };
            if (lavaWindow && !region.cooling.empty()) {
                addCooling(state, coolVolcanicLava(region, deposits, LavaTick, edited, otherHeight, ground));
            }
            for (const auto kind : {VolcanicFlowKind::Lava, VolcanicFlowKind::Pyroclastic}) {
                if (kind == VolcanicFlowKind::Lava && !lavaWindow) continue;
                if (region.mobile[size_t(kind)].empty()) continue;
                const auto balance = stepVolcanicMedium(region, deposits, kind, kind == VolcanicFlowKind::Lava ? LavaTick : CurrentTick,
                                                        ground, edited, otherHeight);
                state.settledM3[size_t(kind)] += balance.settledM3;
                state.boundaryM3[size_t(kind)] += balance.boundaryM3;
                addCooling(state, balance.cooling);
            }
        }
        from = to;
        ++completed;
    }
    state.solvedSeconds = out.solvedSeconds = from;
    out.ready = out.ready || target - from < CurrentTick;
    for (auto& [site, history] : state.weatherHistory) {
        (void)site;
        size_t keep = 0;
        while (keep + 1 < history.size() && history[keep + 1].timeSeconds <= state.solvedSeconds) ++keep;
        if (keep > 0) history.erase(history.begin(), history.begin() + ptrdiff_t(keep));
    }
    for (const auto& [site, edited] : changes) {
        if (!edited.empty()) out.changedPatches.push_back(edited.patch(state.regions.at(site).anchor));
    }
    if (!out.changedPatches.empty()) {
        out.revision = ++editVolcanicSnapshot(state).revision;
        ctx.volcanicDeposits = state.deposits;
    }
    return out;
}

} // namespace derivean::volcanism
