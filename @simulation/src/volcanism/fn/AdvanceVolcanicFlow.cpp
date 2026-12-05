#include "volcanism/fn/VolcanicFlow.hpp"
#include "volcanism/fn/VolcanicFlowInternal.hpp"

#include "weather/fn/SpectralAir.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <unordered_map>

namespace derivean::volcanism {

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

VolcanicFlowUpdate advanceVolcanicFlows(VolcanicFlowState& state, VolcanicFlowContext& ctx,
                                        std::span<const seismology::GeoSite> sites,
                                        double target, int maxQuanta, const weather::SpectralAir* air) {
    if (!state.deposits && ctx.volcanicDeposits && !ctx.volcanicDeposits->regions.empty()) {
        seedVolcanicFlowDeposits(state, ctx.volcanicDeposits);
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
            return s.lavaRateM3S * flowOverlap(lavaEnd - LavaTick, lavaEnd, s.lavaStartSeconds, s.lavaDurationSeconds) > 0.0
                || s.proximalRateM3S * flowOverlap(lavaEnd - LavaTick, lavaEnd, flow.event.startSeconds, flow.event.durationSec) > 0.0;
        });
        if (!pyro && !lava && !sourceFeeds) {
            // Dormant calendar intervals have no state to integrate. Forecast directly to the
            // nearest future source and leave a full timing tick before its first emission.
            const double skip = std::floor(std::min(target, future) / LavaTick) * LavaTick;
            if (skip > from) { from = skip; horizon = std::min(horizon, from); ++completed; continue; }
        }
        const double to = pyro ? from + CurrentTick : lavaEnd;
        if (to > target) { out.ready = true; break; }
        const bool lavaWindow = to == lavaEnd;
        for (const auto& flow : flows) emitVolcanicFlow(state, ctx, flow, from, to, lavaWindow, changes);
        // Large real-world vent spacing normally leaves charts disjoint. If a second chart
        // overlaps, constrain this step with the same previous-tick terrain regardless of order.
        const std::shared_ptr<const VolcanicDepositSnapshot> otherTerrain = state.overlappingSites.empty() ? nullptr : state.deposits;
        for (auto& [site, region] : state.regions) {
            if (!currentPresent(region) && !(lavaWindow && lavaPresent(region))) continue;
            auto& deposits = editVolcanicRegion(state, region.depositIndex);
            auto& edited = changes[site];
            edited.timeSeconds = to;
            if (air && air->basis.nLat > 0 && region.weather.timeSeconds != air->timeSeconds && air->timeSeconds <= from) {
                const auto surface = ctx.surface(region.anchor.up, VolcanicFlowCellM);
                const auto ambient = weather::sampleAmbientSpectralAir(*air, region.anchor.up, surface.ground - ctx.weatherDatumM);
                region.weather = {ambient.temperature, length(ambient.wind), ambient.precipitation * (1.0 - ambient.snowShare), air->timeSeconds};
            }
            const auto ground = [&](uint32_t cell) {
                const geometry::Vec3 dir = volcanicFlowDirection(region.anchor, cell);
                const auto surface = ctx.surface(dir, 0.0);
                const auto& d = surface.deposit;
                const double base = surface.ground - d.lavaM - d.pyroclastM + d.iceMeltM;
                const auto substrate = d.lavaM + d.pyroclastM > 0.0 ? surface.preVolcanicSurface : surface.surface;
                const double cover = d.lavaM + d.pyroclastM > 0.0 ? surface.preVolcanicCoverM : surface.coverM;
                const double ice = substrate == material::Material::Snow || substrate == material::Material::Ice ? cover + d.iceMeltM : 0.0;
                return VolcanicFlowGround{base, surface.water, surface.temperatureK, ice, substrate};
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
            if (lavaWindow && !region.cooling.empty()) coolVolcanicLava(region, deposits, LavaTick, edited, otherHeight);
            for (const auto kind : {VolcanicFlowKind::Lava, VolcanicFlowKind::Pyroclastic}) {
                if (kind == VolcanicFlowKind::Lava && !lavaWindow) continue;
                if (region.mobile[size_t(kind)].empty()) continue;
                const auto balance = stepVolcanicMedium(region, deposits, kind, kind == VolcanicFlowKind::Lava ? LavaTick : CurrentTick,
                                                        ground, edited, otherHeight);
                state.settledM3[size_t(kind)] += balance.settledM3;
                state.boundaryM3[size_t(kind)] += balance.boundaryM3;
            }
        }
        from = to;
        ++completed;
    }
    state.solvedSeconds = out.solvedSeconds = from;
    out.ready = out.ready || target - from < CurrentTick;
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
