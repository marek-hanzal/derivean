#include "water/type/WaterTransfer.hpp"
#include "particles/type/VoxelContact.hpp"

#include <algorithm>
#include <bit>

namespace derivean {
namespace {

constexpr Cell Down{0, -1, 0};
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
    ++state.ticks;
    if (!state.rousing.empty()) {
        std::vector<Cell> active = takeAwake(state);
        std::sort(active.begin(), active.end(), waterCellOrder);

        for (Cell from : active) {
            const int amount = waterAt(state, from);
            if (amount) fall(state, world, from, amount);
        }
        flowLaterally(state, world, active);
        applyBackwater(state, world, active);
    }

    if (env.active) {
        exchangeWaterAtSurface(state, world, env);
        applyRainPonding(state, world, env);
    }
}

} // namespace derivean
