#include "water/type/WaterTransfer.hpp"

#include "WaterChecks.hpp"

#include <cmath>

using namespace derivean;

namespace {

void step(WaterState& water, const VoxelWorld& world, int ticks, const WaterEnvironment& env = {}) {
    for (int i = 0; i < ticks; ++i) advanceWater(water, world, WaterTick, nullptr, 1e100, env);
    uint64_t bulk = 0, pores = 0, parcels = 0;
    forEachWater(water, [&](Cell, int amount) {
        expect(amount > 0 && amount <= WaterUnits, "Every water cell remains within capacity");
        bulk += amount;
    });
    for (const auto& [point, units] : water.poreWater) pores += units;
    for (const auto& parcel : water.parcels) parcels += parcel.amount;
    const auto& b = water.budget;
    expect(bulk == b.bulk && pores == b.infiltrated && parcels == b.airborne, "Water stores match their ledger");
    expect(b.initial == bulk + pores + parcels + b.escaped + b.evaporated, "Voxel water volume is accounted for");
}

void channel(VoxelWorld& world, int lo, int hi) {
    fillBox(world, {{lo - 1, 0, -1}, {hi + 2, 3, 2}}, Material::Basalt);
    fillBox(world, {{lo, 1, 0}, {hi + 1, 3, 1}}, Material::Air);
}

void reflection() {
    VoxelWorld world;
    WaterState water;
    channel(world, -8, 8);
    seedWater(water, world, {{-8, 1, 0}, {9, 2, 1}}, 64);
    seedWater(water, world, {{0, 1, 0}, {1, 2, 1}}, 192);
    step(water, world, 1);
    for (int x = 1; x <= 8; ++x)
        expect(waterAt(water, {-x, 1, 0}) == waterAt(water, {x, 1, 0}), "Lateral flow preserves a mirrored initial state");
    expect(waterAt(water, {1, 1, 0}) > 64 && waterAt(water, {2, 1, 0}) == 64,
           "A face uses the state before transfers and cannot relay incoming water in the same tick");
}

void quantizedSlope() {
    VoxelWorld world;
    WaterState water;
    channel(world, 0, 254);
    for (int x = 0; x <= 254; ++x) seedWater(water, world, {{x, 1, 0}, {x + 1, 2, 1}}, x + 1);
    step(water, world, 300);
    for (int x = 0; x <= 254; ++x)
        expect(waterAt(water, {x, 1, 0}) == 128, "In a level channel, rounding cannot hold a staircase of water");
    expect(water.rousing.empty(), "The settled channel goes back to sleep");
}

void shallowSpill() {
    VoxelWorld world;
    WaterState water;
    fillBox(world, {{-1, 1, -1}, {1, 3, 2}}, Material::Basalt);
    setVoxel(world, {0, 2, 0}, Material::Air);
    seedWater(water, world, {{0, 2, 0}, {1, 3, 1}}, 4);
    step(water, world, 3);
    expect(waterAt(water, {0, 2, 0}) < 4 && water.budget.airborne > 0,
           "A shallow film at a ledge can drain under gravity below the normal face quantum");
}

std::pair<int, int> forkedPipe(int left, int right) {
    VoxelWorld world;
    WaterState water;
    fillBox(world, {{-left - 1, 0, -1}, {right + 2, 8, 2}}, Material::Basalt);
    fillBox(world, {{-left, 1, 0}, {right + 1, 2, 1}}, Material::Air);
    for (const int x : {-left, 0, right}) fillBox(world, {{x, 2, 0}, {x + 1, 8, 1}}, Material::Air);
    seedWater(water, world, {{-left, 1, 0}, {right + 1, 2, 1}});
    seedWater(water, world, {{0, 2, 0}, {1, 6, 1}});
    step(water, world, 1);
    return {waterAt(water, {-left, 2, 0}), waterAt(water, {right, 2, 0})};
}

void pressure() {
    const auto shortPipe = forkedPipe(3, 3), longPipe = forkedPipe(128, 128);
    expect(shortPipe.first == shortPipe.second && longPipe.first == longPipe.second,
           "Both identical branches of a full pipe receive the same flow");
    expect(shortPipe.first > longPipe.first && longPipe.first > 0, "Long passages have higher pressure losses");
    const auto unequal = forkedPipe(128, 3);
    expect(unequal.second > unequal.first && unequal.first > 0, "Short branch wins over coordinate ordering");
}

void boundedPressure() {
    VoxelWorld world;
    WaterState water;
    constexpr int last = 70;
    fillBox(world, {{-1, -1, -1}, {last + 2, 3, 3}}, Material::Basalt);
    fillBox(world, {{0, 0, 0}, {last + 1, 1, 1}}, Material::Air);
    seedWater(water, world, {{0, 0, 0}, {last + 1, 1, 1}});
    for (int x = 0; x <= last; x += 2) {
        fillBox(world, {{x, 1, 0}, {x + 1, 3, 1}}, Material::Air);
        seedWater(water, world, {{x, 1, 0}, {x + 1, 2, 1}}, x ? 250 : 255);
    }
    const Cell deep{19, 0, 1};
    setVoxel(world, deep, Material::Air);
    seedWater(water, world, {deep, deep + Cell{1, 1, 1}}, 251);
    const std::array active{Cell{0, 0, 0}};
    applyBackwater(water, world, active);
    checkBalance(water);
    expect(waterAt(water, {0, 1, 0}) == 253, "A deep outlet cannot make a shared source fall below near-level branches");
    for (int x = 2; x <= last; x += 2)
        expect(waterAt(water, {x, 1, 0}) <= 252, "Pressure cannot overshoot the head of the donor");
}

void standingEvaporation() {
    const WaterEnvironment env{true, 20.0, 0.5, 2.0, 500.0};
    const double rate = openWaterEvaporation(env.temperatureC, env.humidity, env.windSpeed, env.solarIrradiance, env.pressurePa);
    expect(rate * 3.6e6 > 0.5 && rate * 3.6e6 < 0.6, "Penman terms give a physical outdoor rate in m/s");
    for (bool roofed : {false, true}) {
        VoxelWorld world;
        WaterState water;
        channel(world, 0, 0);
        if (roofed) setVoxel(world, {0, ChunkSide + 1, 0}, Material::Basalt);
        else setVoxel(world, {1, ChunkSide + 1, 0}, Material::Basalt);
        seedWater(water, world, {{0, 1, 0}, {1, 2, 1}});
        step(water, world, 300, env);
        expect(water.budget.evaporated == 0 && water.budget.bulk == WaterUnits,
               "Ten seconds earns less than one water quantum in any tank");
        step(water, world, 215700, env);
        const auto expected = uint64_t(std::floor(rate * 7200.0 * WaterUnits / VoxelSize));
        expect(water.budget.evaporated == (roofed ? 0 : expected), "Only the actual sky column controls solar and outdoor air exchange");
        expect(roofed || expected > 0, "Sleeping exposed water loses whole units once enough fractional flux accumulates");
    }
}

void sealedSand() {
    VoxelWorld world;
    WaterState water;
    fillBox(world, {{-1, -1, -1}, {2, 3, 2}}, Material::Basalt);
    const Cell ground{0, 0, 0}, surface{0, 1, 0};
    setVoxel(world, ground, Material::Sand);
    setVoxel(world, surface, Material::Air);
    const WaterEnvironment env{true, 20.0, 0.5, 2.0, 500.0};
    const auto& sand = materialInfo(Material::Sand);
    const int capacity = int(sand.porosity * WaterUnits);
    for (int i = 0; i < 900; ++i) {
        seedWater(water, world, {surface, surface + Cell{1, 1, 1}});
        step(water, world, 30, env);
        if (i == 59) {
            const int expected = int(sand.conductivity * 60.0 * WaterUnits / VoxelSize);
            expect(water.budget.infiltrated == uint64_t(expected), "Ponded infiltration follows the declared SI conductivity");
        }
    }
    expect(water.poreWater.at(ground) == capacity && water.budget.infiltrated == uint64_t(capacity),
           "A sealed porous voxel stops absorbing at its finite pore volume");
    setVoxel(world, ground, Material::Air);
    reconcilePoreWater(water, world, ground);
    expect(water.poreWater.empty() && !water.budget.infiltrated && waterAt(water, ground) == capacity,
           "Excavation puts stored pore water back into the opened cell");
    step(water, world, 1, env);
}

void waitForPoreGeometry() {
    VoxelWorld world;
    world.streamed.emplace();
    WaterState water;
    const Cell point{0, 0, 0};
    water.poreWater[point] = 8;
    water.budget.initial = water.budget.infiltrated = 8;
    const WaterEnvironment env{true};
    reconcilePoreWater(water, world, point);
    expect(water.budget.bulk == 0 && water.pendingPoreRelease.contains(point),
           "An unresolved water-bearing cell keeps its pores through streaming");
    world.streamed->loaded.insert(chunkOf(point));
    step(water, world, 30, env);
    expect(water.poreWater.empty() && water.pendingPoreRelease.empty() && waterAt(water, point) == 8,
           "Once the pore cell resolves as air, its water is available to the bulk solver");
}

} // namespace

void testVoxelWater() {
    reflection();
    quantizedSlope();
    shallowSpill();
    pressure();
    boundedPressure();
    standingEvaporation();
    sealedSand();
    waitForPoreGeometry();
}
