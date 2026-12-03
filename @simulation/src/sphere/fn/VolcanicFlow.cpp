// Cohesive integration owner (367 lines): source calendar, region allocation, exact quanta
// and publication. Motion, cooling, geometry and rendering queries have separate owners.
#include "sphere/fn/VolcanicFlow.hpp"

#include "sphere/fn/SphereQuery.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "sphere/constant/Weather.hpp"
#include "sphere/fn/VolcanicFlowStep.hpp"
#include "sphere/fn/VolcanicSource.hpp"
#include "petrology/fn/TephraFall.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::sim {
namespace {

constexpr double CurrentTick = 2.0;
constexpr double LavaTick = 12.0;
constexpr double PlanningWindow = 86400.0;
constexpr double NoTime = std::numeric_limits<double>::infinity();
constexpr uint32_t SourceCell = uint32_t(VolcanicFlowHalfCells * VolcanicFlowSide + VolcanicFlowHalfCells);

struct PlannedFlow {
    seismology::GeoEvent event;
    VolcanicFlowStages stages;
    double collapseHeadM{};
};

double overlap(double from, double to, double start, double duration) {
    return std::max(0.0, std::min(to, start + duration) - std::max(from, start));
}

bool currentPresent(const VolcanicFlowRegion& region) {
    return !region.mobile[size_t(VolcanicFlowKind::Pyroclastic)].empty();
}

bool lavaPresent(const VolcanicFlowRegion& region) {
    return !region.mobile[size_t(VolcanicFlowKind::Lava)].empty() || !region.cooling.empty();
}

bool currentFeeds(const PlannedFlow& flow, double from, double to) {
    const auto& s = flow.stages;
    return s.pyroclastRateM3S > 0.0 && overlap(from, to, s.pyroclastStartSeconds, s.pyroclastDurationSeconds) > 0.0;
}

VolcanicDepositSnapshot& editSnapshot(VolcanicFlowState& state) {
    auto& snapshot = state.deposits;
    if (!snapshot) snapshot = std::make_shared<VolcanicDepositSnapshot>();
    else if (snapshot.use_count() > 1) snapshot = std::make_shared<VolcanicDepositSnapshot>(*snapshot);
    return *snapshot;
}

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
        auto& snapshot = editSnapshot(state);
        region.depositIndex = snapshot.regions.size();
        auto deposits = std::make_shared<VolcanicDepositRegion>();
        deposits->anchor = region.anchor;
        snapshot.regions.push_back(std::move(deposits));
    }
    region.source = flow.event.id;
    return region;
}

VolcanicDepositRegion& editRegion(VolcanicFlowState& state, size_t index) {
    auto& region = editSnapshot(state).regions[index];
    if (region.use_count() > 1) region = std::make_shared<VolcanicDepositRegion>(*region);
    return *region;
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

std::vector<PlannedFlow> plan(std::span<const seismology::GeoSite> sites, double from, double to, double& nextStart) {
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

struct VolcanicDebit {
    double felsicM3{};
    double basaltM3{};
    double total() const { return felsicM3 + basaltM3; }
};

// Conservatively debit emitted dense-rock volcanic volume (lava + pyroclast + proximal + ash)
// from local planet.magmaticCrust (or deep mantle feeder ledger) into planet.ledger.liveVolcanic*
// rather than double-crediting planet.felsic/basalt/sediment alongside VolcanicDepositRegion.
// Exsolved magmatic H2O enters atmospheric vapour directly without mutating dry freshwaterCellM3.
VolcanicDebit debitVolcanicEmission(planet::Planet& planet, int32_t siteCell, bool silicic, double totalM3) {
    if (!(totalM3 > 0.0) || !planet.grid || siteCell < 0) return {};
    const size_t n = size_t(planet.grid->cells);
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
            const double debited = std::min(planet.ledger.magmaticWater, releasedW);
            planet.ledger.magmaticWater -= debited;
        }
        return taken;
    };

    double remaining = totalM3;
    VolcanicDebit debit;
    if (planet.crust.magmaticCrust.size() == n) {
        auto& mc = planet.crust.magmaticCrust[i];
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
        if (silicic && planet.ledger.interiorFelsic > 0.0) {
            const double takeF = std::min(planet.ledger.interiorFelsic, remaining);
            planet.ledger.interiorFelsic -= takeF;
            debit.felsicM3 += takeF;
            remaining -= takeF;
        }
        if (remaining > 0.0 && planet.ledger.interiorBasalt > 0.0) {
            const double takeB = std::min(planet.ledger.interiorBasalt, remaining);
            planet.ledger.interiorBasalt -= takeB;
            debit.basaltM3 += takeB;
            remaining -= takeB;
        }
    }
    planet.ledger.liveVolcanicFelsic += debit.felsicM3;
    planet.ledger.liveVolcanicBasalt += debit.basaltM3;
    return debit;
}

void emit(VolcanicFlowState& state, planet::Planet& planet, const PlannedFlow& flow, double from, double to, bool lavaWindow,
          std::map<int32_t, VolcanicFlowEdits>& changes) {
    constexpr double DenseAshRockKgM3 = 2600.0;
    const auto& s = flow.stages;
    double current = s.pyroclastRateM3S * overlap(from, to, s.pyroclastStartSeconds, s.pyroclastDurationSeconds);
    double lava = lavaWindow ? s.lavaRateM3S * overlap(to - LavaTick, to, s.lavaStartSeconds, s.lavaDurationSeconds) : 0.0;
    double proximal = lavaWindow ? s.proximalRateM3S * overlap(to - LavaTick, to, flow.event.startSeconds, flow.event.durationSec) : 0.0;
    const double ash = lavaWindow ? (flow.event.ashRateKgS / DenseAshRockKgM3) * overlap(to - LavaTick, to, flow.event.startSeconds, flow.event.durationSec) : 0.0;
    const double requested = current + lava + proximal + ash;
    if (!(requested > 0.0)) return;
    const VolcanicDebit debit = debitVolcanicEmission(planet, flow.event.cell, flow.event.silicic, requested);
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
        auto& deposit = editRegion(state, region.depositIndex);
        auto& edits = changes[region.site];
        edits.timeSeconds = to;
        layProximal(deposit, proximal, s.proximalRateM3S * flow.event.durationSec, edits);
        state.emittedM3[1] += proximal;
        state.settledM3[1] += proximal;
    }
}

} // namespace

VolcanicFlowUpdate advanceVolcanicFlows(VolcanicFlowState& state, planet::Planet& planet, std::span<const seismology::GeoSite> sites,
                                        double target, int maxQuanta, const SpectralAir* air) {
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
            flows = plan(sites, from, horizon, future);
        }
        const double lavaEnd = (std::floor(from / LavaTick) + 1.0) * LavaTick;
        const auto currentNear = [&](const PlannedFlow& flow) { return currentFeeds(flow, from, lavaEnd); };
        const bool pyro = std::ranges::any_of(state.regions, [](const auto& entry) { return currentPresent(entry.second); })
                       || std::ranges::any_of(flows, currentNear);
        const bool lava = std::ranges::any_of(state.regions, [](const auto& entry) { return lavaPresent(entry.second); });
        const bool sourceFeeds = std::ranges::any_of(flows, [&](const PlannedFlow& flow) {
            const auto& s = flow.stages;
            return s.lavaRateM3S * overlap(lavaEnd - LavaTick, lavaEnd, s.lavaStartSeconds, s.lavaDurationSeconds) > 0.0
                || s.proximalRateM3S * overlap(lavaEnd - LavaTick, lavaEnd, flow.event.startSeconds, flow.event.durationSec) > 0.0;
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
        for (const auto& flow : flows) emit(state, planet, flow, from, to, lavaWindow, changes);
        // Large real-world vent spacing normally leaves charts disjoint. If a second chart
        // overlaps, constrain this step with the same previous-tick terrain regardless of order.
        const std::shared_ptr<const VolcanicDepositSnapshot> otherTerrain = state.overlappingSites.empty() ? nullptr : state.deposits;
        for (auto& [site, region] : state.regions) {
            if (!currentPresent(region) && !(lavaWindow && lavaPresent(region))) continue;
            auto& deposits = editRegion(state, region.depositIndex);
            auto& edited = changes[site];
            edited.timeSeconds = to;
            if (air && air->basis.nLat > 0 && region.weather.timeSeconds != air->timeSeconds && air->timeSeconds <= from) {
                const auto terrain = sampleSphereTerrain(planet, region.anchor.up, nullptr, VolcanicFlowCellM);
                const auto ambient = sampleAmbientSpectralAir(*air, region.anchor.up, terrain.ground - weatherDatum(planet));
                region.weather = {ambient.temperature, length(ambient.wind), ambient.precipitation * (1.0 - ambient.snowShare), air->timeSeconds};
            }
            const auto ground = [&](uint32_t cell) {
                const geometry::Vec3 dir = volcanicFlowDirection(region.anchor, cell);
                const auto terrain = sampleSphereTerrain(planet, dir);
                const auto& d = terrain.volcanicDeposit;
                const double base = terrain.ground - d.lavaM - d.pyroclastM + d.iceMeltM;
                const double water = std::max({terrain.oceanConnected ? terrain.seaLevel : ocean::DryWaterLevel,
                    terrain.freshwaterLevel, terrain.riverLevel});
                const auto substrate = d.lavaM + d.pyroclastM > 0.0 ? terrain.preVolcanicSurface : terrain.surface;
                const double cover = d.lavaM + d.pyroclastM > 0.0 ? terrain.preVolcanicCoverM : terrain.cover;
                const double ice = substrate == material::Material::Snow || substrate == material::Material::Ice ? cover + d.iceMeltM : 0.0;
                return VolcanicFlowGround{base, water, terrain.temperatureK, ice, substrate};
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
        out.revision = ++editSnapshot(state).revision;
        planet.volcanicDeposits = state.deposits;
    }
    return out;
}

VolcanicFlowUpdate advanceVolcanicFlows(SphereWorld& world, double target, int maxQuanta) {
    return advanceVolcanicFlows(world.volcanicFlows, world.planet, world.geoSites, target, maxQuanta, &world.air);
}

} // namespace derivean::sim
