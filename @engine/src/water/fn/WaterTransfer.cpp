#include "water/type/WaterTransfer.hpp"
#include "particles/type/VoxelContact.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <utility>

namespace derivean {
namespace {

constexpr Cell Down{0, -1, 0};
constexpr std::array<Cell, 4> Lateral{{{1, 0, 0}, {0, 0, 1}, {-1, 0, 0}, {0, 0, -1}}};
constexpr int MaxLateralUnits = WaterUnits / 4;

int64_t waterHead(const WaterState& state, Cell at) {
    int amount = waterAt(state, at);
    while (amount == WaterUnits) {
        const int above = waterAt(state, at - Down);
        if (!above) break;
        at = at - Down;
        amount = above;
    }
    return int64_t(at.y) * WaterUnits + amount;
}

void fall(WaterState& state, const VoxelWorld& world, Cell from, int units) {
    const Cell below = from + Down;
    if (materialAt(world, below) != Material::Air) return;
    if (!waterAt(state, below) && !waterAt(state, below + Down) &&
        materialAt(world, below + Down) == Material::Air) {
        addWater(state, from, -units);
        state.parcels.push_back({cellCenter(below), {0, 0, 0}, units});
        state.budget.airborne += uint64_t(units);
        return;
    }

    const int transfer = std::min(units, WaterUnits - waterAt(state, below));
    addWater(state, from, -transfer);
    addWater(state, below, transfer);
}

// The cells woken since the last tick, each once, their wakes cleared. A brick that kept only wakes goes.
std::vector<Cell> takeAwake(WaterState& state) {
    std::vector<Cell> active;
    for (Cell tile : state.rousing) {
        WaterBrick* found = brickAt(state, tile);
        if (!found || !found->listed) continue;
        WaterBrick& brick = *found;
        brick.listed = false;
        const Cell origin = tile * VoxelsPerMeter;
        for (size_t word = 0; word < brick.awake.size(); ++word) {
            for (uint64_t bits = brick.awake[word]; bits; bits &= bits - 1) {
                const int i = int(word * 64) + std::countr_zero(bits);
                active.push_back(origin + Cell{i % VoxelsPerMeter, i / (VoxelsPerMeter * VoxelsPerMeter), i / VoxelsPerMeter % VoxelsPerMeter});
            }
            brick.awake[word] = 0;
        }
        if (!brick.wet) dropBrick(state, tile);
    }
    state.rousing.clear();
    return active;
}

} // namespace

void tickWater(WaterState& state, const VoxelWorld& world, const WaterEnvironment& env) {
    const size_t rotation = size_t(state.ticks++ % Lateral.size());
    if (!state.rousing.empty()) {
        std::vector<Cell> active = takeAwake(state);
        std::sort(active.begin(), active.end(), [](Cell a, Cell b) {
            if (a.y != b.y) return a.y < b.y;
            return std::pair(a.x, a.z) < std::pair(b.x, b.z);
        });

        for (Cell from : active) {
            const int amount = waterAt(state, from);
            if (amount) fall(state, world, from, amount);
        }
        for (Cell from : active) {
            for (size_t i = 0; i < Lateral.size() && waterAt(state, from); ++i) {
                const Cell to = from + Lateral[(i + rotation) % Lateral.size()];
                if (materialAt(world, to) != Material::Air) continue;
                const int available = WaterUnits - waterAt(state, to);
                if (available == 0) continue;
                const int slope = int(std::clamp((waterHead(state, from) - waterHead(state, to)) / 2, int64_t(0), int64_t(MaxLateralUnits)));
                if (slope <= 0) continue;
                const int transfer = std::min({slope, available, waterAt(state, from), MaxLateralUnits});
                addWater(state, from, -transfer);
                addWater(state, to, transfer);
            }
        }
        applyBackwater(state, world, active);
    }

    // Physical porous infiltration (vsakovani) and aerodynamic solar/wind evaporation (odparovani)
    // run continuously over ALL wet cells (including sleeping standing pools and full exposed top cells; DREV-018).
    if (!env.active || state.bricks.empty()) return;
    const double dryAir = std::clamp(1.0 - env.humidity, 0.05, 1.0);
    const double thermal = std::clamp((env.temperatureC + 4.0) / 24.0, 0.0, 2.2);
    const double solar = 0.55 + std::clamp(env.solarIrradiance / 700.0, 0.0, 1.4);
    const double wind = 0.45 + 0.14 * std::min(env.windSpeed, 25.0);
    // Stride across large wet brick counts to cap per-tick CPU while scaling rate proportionally to preserve flux.
    const size_t stride = std::max<size_t>(1, (state.bricks.size() + 63) / 64);
    const size_t phase = size_t(state.ticks % stride);
    const double evapRate = thermal * dryAir * solar * wind * 0.18 * double(stride);

    std::vector<Cell> wetCells;
    size_t brickIdx = 0;
    for (const auto& [tile, brick] : state.bricks) {
        if ((brickIdx++ % stride) != phase || !brick.wet) continue;
        const Cell origin = tile * VoxelsPerMeter;
        for (int i = 0; i < TerrainTile::CellCount; ++i) {
            if (brick.amount[size_t(i)] > 0) {
                wetCells.push_back(origin + Cell{i % VoxelsPerMeter, i / (VoxelsPerMeter * VoxelsPerMeter), i / VoxelsPerMeter % VoxelsPerMeter});
            }
        }
    }

    for (Cell from : wetCells) {
        int held = waterAt(state, from);
        if (held <= 0) continue;

        // Deterministic per-cell phase hash so fractional unit losses stay smooth without RNG overhead.
        const uint64_t h = (uint64_t(uint32_t(from.x)) * 0x9e3779b185ebca87ULL)
                         ^ (uint64_t(uint32_t(from.z)) * 0xc2b2ae3d27d4eb4fULL)
                         ^ (state.ticks * 0x165667b19e3779f9ULL);
        const double u = double((h ^ (h >> 32)) & 0xFFFFU) / 65536.0;

        // 1. Infiltration into porous permeable ground directly beneath (Sand, Gravel, Soil, Regolith, etc.).
        const Material below = materialAt(world, from + Down);
        if (below != Material::Air) {
            const MaterialInfo& info = materialInfo(below);
            if (info.conductivity > 1e-7f && info.porosity > 0.05f) {
                const double soakRate = std::min(6.0 * double(stride), std::sqrt(double(info.conductivity)) * double(info.porosity) * 58.0 * double(stride));
                const int soak = std::min(held, int(std::floor(soakRate + u)));
                if (soak > 0) {
                    addWater(state, from, -soak);
                    state.budget.infiltrated += uint64_t(soak);
                    held -= soak;
                }
            }
        }
        if (held <= 0) continue;

        // 2. Evaporation from open-air top surface cells (including full exposed cells `held == WaterUnits`; DREV-018).
        const Cell above = from - Down;
        if (materialAt(world, above) == Material::Air && waterAt(state, above) == 0) {
            const double thinBoost = held < WaterUnits / 4 ? 1.8 : 1.0;
            const int evap = std::min(held, int(std::floor(evapRate * thinBoost + u)));
            if (evap > 0) {
                addWater(state, from, -evap);
                state.budget.evaporated += uint64_t(evap);
            }
        }
    }
}

} // namespace derivean
