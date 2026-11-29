#include "water/type/WaterTransfer.hpp"

#include <cmath>

namespace derivean {
namespace {

constexpr Cell Up{0, 1, 0};
constexpr double UnitsPerMetre = WaterUnits / double(VoxelSize);

using SkyCeiling = std::unordered_map<Cell, int, CellHash>;

SkyCeiling occupiedCeilings(const VoxelWorld& world) {
    SkyCeiling ceilings;
    for (const auto& [key, chunk] : world.chunks) {
        const auto [entry, inserted] = ceilings.try_emplace({key.x, 0, key.z}, key.y);
        if (!inserted) entry->second = std::max(entry->second, key.y);
    }
    return ceilings;
}

bool openToSky(const VoxelWorld& world, const SkyCeiling& ceilings, Cell surface) {
    const Cell first = chunkOf(surface + Up), column{first.x, 0, first.z};
    int last = first.y - 1;
    if (const auto height = ceilings.find(column); height != ceilings.end()) last = height->second;
    if (world.streamed) {
        const auto sky = world.streamed->sky.find(column);
        if (sky == world.streamed->sky.end()) return false;
        last = std::max(last, sky->second - 1);
    }
    for (int y = first.y; y <= last; ++y) {
        const Cell key{first.x, y, first.z};
        if (!known(world, key)) return false;
        if (!world.chunks.contains(key)) continue;
        const auto bounds = chunkBounds(key);
        for (int height = std::max(bounds.min.y, surface.y + 1); height < bounds.max.y; ++height)
            if (materialAt(world, {surface.x, height, surface.z}) != Material::Air) return false;
    }
    return true;
}

int takeWholeUnits(double& credit, double earned, int limit) {
    credit += earned;
    const int units = int(std::min(double(limit), std::floor(credit)));
    credit = units == limit ? 0.0 : credit - units;
    return units;
}

int poreCapacity(const MaterialInfo& soil) {
    if (soil.matter == Matter::Gas || soil.matter == Matter::Liquid || soil.conductivity <= 0.0f) return 0;
    return int(std::clamp(soil.porosity, 0.0f, 1.0f) * WaterUnits);
}

int infiltrate(WaterState& state, const VoxelWorld& world, Cell ground, int bulk, double seconds, double& credit) {
    const auto& soil = materialInfo(materialAt(world, ground));
    const int capacity = poreCapacity(soil);
    if (!known(world, chunkOf(ground)) || !capacity) {
        credit = 0.0;
        return 0;
    }
    const auto stored = state.poreWater.find(ground);
    const int pores = stored == state.poreWater.end() ? 0 : stored->second;
    const int limit = std::min(bulk, std::max(0, capacity - pores));
    // Unit-gradient Darcy flux into one finite porous voxel. Initial pore water and deeper or
    // lateral flow are omitted. See docs/credits/hydrology.md#voxel-water-at-play-time.
    const int units = takeWholeUnits(credit, soil.conductivity * seconds * UnitsPerMetre, limit);
    if (units) {
        state.poreOrigins.erase(ground);
        state.poreWater[ground] = pores + units;
    }
    return units;
}

struct WetSample {
    Cell point;
    double seconds;
};

} // namespace

// Penman's combination of an energy and a vapour-pressure-deficit term. Absorbed shortwave
// approximates net radiation for the small outdoor reservoir. The result is water depth in m/s.
// See docs/credits/hydrology.md#voxel-water-at-play-time for the terms and source units.
double openWaterEvaporation(double temperatureC, double humidity, double windSpeed, double solarIrradiance, double pressurePa) {
    if (temperatureC <= 0.0) return 0.0; // liquid surface approximation, frozen surfaces have no liquid evaporation
    constexpr double SecondsPerDay = 86400.0, MetresPerMile = 1609.344, PaPerMmHg = 133.322;
    constexpr double LatentHeat = 2.45e6, WaterDensity = 1000.0, Albedo = 0.08;
    const double temperature = std::min(temperatureC, 60.0);
    const double tempTerm = temperature + 237.3;
    const double saturation = 610.8 * std::exp(17.27 * temperature / tempTerm);
    const double slope = 17.27 * 237.3 * saturation / (tempTerm * tempTerm); // Pa/K
    const double gamma = 0.000665 * std::clamp(pressurePa, 1000.0, 200000.0); // Pa/K
    const double deficit = saturation * (1.0 - std::clamp(humidity, 0.0, 1.0));
    const double milesPerDay = std::max(0.0, windSpeed) * SecondsPerDay / MetresPerMile;
    const double aerodynamic = 0.00035 * (1.0 + 0.0098 * milesPerDay) * (deficit / PaPerMmHg) / SecondsPerDay;
    const double radiative = (1.0 - Albedo) * std::max(0.0, solarIrradiance) / (LatentHeat * WaterDensity);
    return (slope * radiative + gamma * aerodynamic) / (slope + gamma);
}

void exchangeWaterAtSurface(WaterState& state, const VoxelWorld& world, const WaterEnvironment& env) {
    const uint64_t phase = state.ticks % WaterExchangeTicks;
    if (!phase && !state.pendingPoreRelease.empty()) {
        const std::vector<Cell> pending(state.pendingPoreRelease.begin(), state.pendingPoreRelease.end());
        for (Cell point : pending) reconcilePoreWater(state, world, point);
    }

    std::vector<std::vector<WetSample>> selected;
    for (auto& [tile, brick] : state.bricks) {
        if (!brick.wet || CellHash{}(tile) % WaterExchangeTicks != phase) continue;
        const uint64_t sinceLastSample = state.ticks - brick.exchangedAt;
        brick.exchangedAt = state.ticks;
        auto& wet = selected.emplace_back();
        wet.reserve(size_t(brick.wet));
        const Cell origin = tile * VoxelsPerMeter;
        for (int i = 0; i < TerrainTile::CellCount; ++i) {
            if (brick.amount[size_t(i)] == 0) continue;
            const double elapsed = std::min(WaterExchangeTicks, sinceLastSample - brick.wetSinceExchange[size_t(i)]) * WaterTick;
            brick.wetSinceExchange[size_t(i)] = 0;
            if (elapsed <= 0.0) continue;
            const Cell point = origin + Cell{i % VoxelsPerMeter, i / (VoxelsPerMeter * VoxelsPerMeter), i / VoxelsPerMeter % VoxelsPerMeter};
            wet.push_back({point, elapsed});
        }
    }
    if (selected.empty()) return;
    std::optional<SkyCeiling> ceilings;
    const double uniformRate = env.evaporationAt ? 0.0
        : openWaterEvaporation(env.temperatureC, env.humidity, env.windSpeed, env.solarIrradiance, env.pressurePa);
    for (const auto& wet : selected) {
        std::optional<double> rate;
        for (const auto& [point, seconds] : wet) {
            const int held = waterAt(state, point);
            if (held == 0) continue;
            // Credits count unused physical flux at this cell. No integer water is stored in them.
            WaterExchangeCredit credit{};
            if (const auto prior = state.exchangeCredit.find(point); prior != state.exchangeCredit.end()) credit = prior->second;
            const int soak = infiltrate(state, world, point - Up, held, seconds, credit.infiltration);
            int evaporated = 0;
            const Cell above = point + Up;
            if (held > soak && !waterAt(state, above) && materialAt(world, above) == Material::Air) {
                if (!ceilings) ceilings = occupiedCeilings(world);
                if (openToSky(world, *ceilings, point)) {
                    if (!rate) rate = env.evaporationAt ? env.evaporationAt(point) : uniformRate;
                    evaporated = takeWholeUnits(credit.evaporation, *rate * seconds * UnitsPerMetre, held - soak);
                } else {
                    credit.evaporation = 0.0;
                }
            } else {
                credit.evaporation = 0.0;
            }
            if (credit.evaporation || credit.infiltration) state.exchangeCredit[point] = credit;
            else state.exchangeCredit.erase(point);
            state.budget.infiltrated += uint64_t(soak);
            state.budget.evaporated += uint64_t(evaporated);
            addWater(state, point, -(soak + evaporated));
        }
    }
}

void reconcilePoreWater(WaterState& state, const VoxelWorld& world, Cell point) {
    if (const auto credit = state.exchangeCredit.find(point + Up); credit != state.exchangeCredit.end())
        credit->second.infiltration = 0.0;
    const auto stored = state.poreWater.find(point);
    if (stored == state.poreWater.end()) {
        state.pendingPoreRelease.erase(point);
        return;
    }
    if (!known(world, chunkOf(point))) {
        state.pendingPoreRelease.insert(point);
        return;
    }
    const Material material = materialAt(world, point);
    const int capacity = poreCapacity(materialInfo(material));
    const int before = stored->second;
    int excess = std::max(0, stored->second - capacity);
    const auto release = [&](Cell target) {
        if (excess == 0 || materialAt(world, target) != Material::Air) return;
        const int units = std::min(excess, WaterUnits - waterAt(state, target));
        excess -= units;
        stored->second -= units;
        state.budget.infiltrated -= uint64_t(units);
        addWater(state, target, units);
    };
    release(point);
    for (Cell direction : Neighbors) release(point + direction);
    if (excess > 0) state.pendingPoreRelease.insert(point);
    else state.pendingPoreRelease.erase(point);
    if (stored->second != before) state.poreOrigins.erase(point);
    if (!stored->second) state.poreWater.erase(stored);
}

} // namespace derivean
