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
    expect(b.initial + b.oceanInflow + b.rainInflow == bulk + pores + parcels + b.escaped + b.evaporated + b.stashed,
           "Voxel water volume is accounted for");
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

void rainPondingAndRunoff() {
    auto budgetClosed = [](const WaterState& w) {
        const auto& b = w.budget;
        return b.bulk + b.airborne + b.escaped + b.infiltrated + b.evaporated + b.stashed
            == b.initial + b.oceanInflow + b.rainInflow;
    };

    // 1. Impermeable granite pit + roofed shelter: rain ponds in open sky, roofed floor stays completely dry.
    {
        VoxelWorld world;
        WaterState water;
        fillBox(world, {{-2, 0, -2}, {4, 1, 3}}, Material::Granite);
        // Perimeter walls keeping water inside the open courtyard (x in [-1, 0]) and enclosed covered bay (x == 2).
        for (int z = -2; z <= 2; ++z) {
            setVoxel(world, {-2, 1, z}, Material::Granite);
            for (int y = 1; y <= 4; ++y) {
                setVoxel(world, {1, y, z}, Material::Granite);
                setVoxel(world, {3, y, z}, Material::Granite);
            }
        }
        for (int x = -2; x <= 3; ++x) {
            setVoxel(world, {x, 1, -2}, Material::Granite);
            setVoxel(world, {x, 1, 2}, Material::Granite);
            if (x >= 1) {
                for (int y = 2; y <= 4; ++y) {
                    setVoxel(world, {x, y, -2}, Material::Granite);
                    setVoxel(world, {x, y, 2}, Material::Granite);
                }
            }
        }
        // Solid stone roof spanning wall-to-wall over x == 2 bay at y == 4 (rain runs off outside, never into bay).
        fillBox(world, {{1, 4, -2}, {4, 5, 3}}, Material::Granite);

        WaterEnvironment env{};
        env.active = true;
        env.humidity = 1.0;        // saturated storm air -> zero evaporation
        env.solarIrradiance = 0.0;
        env.rainRateMs = 5.0e-4;   // intense cloudburst for fast test convergence (~1.024 units/s)
        env.rainCenter = Cell{0, 1, 0};
        env.rainRadiusVoxels = 3;

        step(water, world, 150, env); // 5 seconds
        expect(water.budget.rainInflow > 0 && budgetClosed(water),
               "Rainfall ponding on impermeable granite maintains exact closed WaterBudget");
        expect(waterAt(water, {0, 1, 0}) > 0, "Sky-exposed granite courtyard accumulates rain puddle");
        expect(waterAt(water, {2, 1, 0}) == 0, "Roofed granite bay stays completely dry during rainfall");
        expect(waterAt(water, {2, 5, 0}) > 0, "Top of solid roof catches rainfall exposed to the sky");
    }

    // 2. Horton (1933) infiltration-excess & Dunne (1970) saturation-excess on Soil (K_sat = 1e-5 m/s).
    {
        VoxelWorld world;
        WaterState water;
        fillBox(world, {{-1, -1, -1}, {2, 2, 2}}, Material::Granite);
        const Cell soilCell{0, 0, 0}, airAbove{0, 1, 0};
        setVoxel(world, soilCell, Material::Soil);
        setVoxel(world, airAbove, Material::Air);
        const int soilCap = int(materialInfo(Material::Soil).porosity * WaterUnits);

        // Phase A: light rain below Soil K_sat (8e-6 <= 1e-5 m/s) infiltrates into pores without ponding.
        WaterEnvironment light{};
        light.active = true;
        light.humidity = 1.0;
        light.solarIrradiance = 0.0;
        light.rainRateMs = 8.0e-6;
        light.rainCenter = airAbove;
        light.rainRadiusVoxels = 0;
        step(water, world, 30 * 120, light); // 120 s -> ~1.96 units earned (< soilCap)
        expect(water.budget.rainInflow > 0 && water.budget.infiltrated == water.budget.rainInflow && waterAt(water, airAbove) == 0,
               "Sub-conductivity rain infiltrates into unsaturated soil pores without surface ponding");
        expect(budgetClosed(water), "Light-rain infiltration keeps closed WaterBudget");

        // Phase B: cloudburst exceeding K_sat (5e-4 >> 1e-5 m/s) ponds immediately (Horton excess) and fills pores.
        WaterEnvironment storm = light;
        storm.rainRateMs = 5.0e-4;
        step(water, world, 30 * 5, storm); // 5 s
        expect(waterAt(water, airAbove) > 0, "Cloudburst exceeding soil K_sat triggers Horton surface ponding");
        expect(budgetClosed(water), "Horton excess ponding keeps closed WaterBudget");

        // Phase C: once pores saturate completely, even light rain ponds on top (Dunne saturation-excess).
        water.poreWater[soilCell] = soilCap;
        const uint64_t addedPore = uint64_t(soilCap) - water.budget.infiltrated;
        water.budget.infiltrated = uint64_t(soilCap);
        water.budget.initial += addedPore;
        const int beforeDunne = waterAt(water, airAbove);
        step(water, world, 30 * 120, light);
        expect(waterAt(water, airAbove) > beforeDunne && budgetClosed(water),
               "Saturated soil ponds even light rain (Dunne saturation-excess) with exact budget closure");
    }

    // 3. Underwater ocean seabed below rainSeaLevel receives zero rain voxels.
    {
        VoxelWorld world;
        WaterState water;
        fillBox(world, {{-1, 0, -1}, {2, 1, 2}}, Material::Sand);
        WaterEnvironment sea{};
        sea.active = true;
        sea.humidity = 1.0;
        sea.solarIrradiance = 0.0;
        sea.rainRateMs = 5.0e-4;
        sea.rainCenter = Cell{0, 1, 0};
        sea.rainRadiusVoxels = 2;
        sea.rainSeaLevel = 2.0; // seabed top at 0.125 m is submerged beneath sea surface
        step(water, world, 150, sea);
        expect(water.budget.rainInflow == 0 && water.budget.bulk == 0,
               "Submerged seabed below rainSeaLevel does not spawn voxel rain puddles");
    }

    // 4. Loaded Material::Bedrock ponds rain, exposed Material::Magma (liquid) rejects rain, and excavation
    //    reconciles rain-infiltrated pores back to bulk cleanly with closed WaterBudget.
    {
        VoxelWorld world;
        WaterState water;
        fillBox(world, {{-1, -1, -1}, {4, 2, 2}}, Material::Granite);
        setVoxel(world, {0, 0, 0}, Material::Bedrock);
        setVoxel(world, {0, 1, 0}, Material::Air);
        setVoxel(world, {2, 0, 0}, Material::Magma);
        setVoxel(world, {2, 1, 0}, Material::Air);
        WaterEnvironment env{};
        env.active = true;
        env.humidity = 1.0;
        env.solarIrradiance = 0.0;
        env.rainRateMs = 5.0e-4;
        env.rainCenter = Cell{0, 1, 0};
        env.rainRadiusVoxels = 0;
        step(water, world, 150, env);
        expect(waterAt(water, {0, 1, 0}) > 0 && budgetClosed(water),
               "Loaded exposed Material::Bedrock must pond rainfall");

        env.rainCenter = Cell{2, 1, 0};
        step(water, world, 150, env);
        expect(waterAt(water, {2, 1, 0}) == 0, "Exposed liquid Material::Magma must not pond rainfall");

        // Excavation after rain infiltration reconciles pore water back into bulk cleanly.
        VoxelWorld soilWorld;
        WaterState soilWater;
        fillBox(soilWorld, {{-1, -1, -1}, {2, 2, 2}}, Material::Granite);
        setVoxel(soilWorld, {0, 0, 0}, Material::Soil);
        setVoxel(soilWorld, {0, 1, 0}, Material::Air);
        env.rainRateMs = 8.0e-6;
        env.rainCenter = Cell{0, 1, 0};
        step(soilWater, soilWorld, 30 * 120, env);
        const uint64_t soaked = soilWater.budget.infiltrated;
        expect(soaked > 0 && soilWater.budget.rainInflow == soaked, "Soil soaked rain before excavation");
        setVoxel(soilWorld, {0, 0, 0}, Material::Air);
        reconcilePoreWater(soilWater, soilWorld, {0, 0, 0});
        expect(soilWater.budget.infiltrated == 0 && waterAt(soilWater, {0, 0, 0}) == int(soaked) && budgetClosed(soilWater),
               "Excavating rain-infiltrated soil returns pore water to bulk with closed WaterBudget");

        // > 6 km rainCenter jump (100,000 voxels = 12.5 km) prunes rainCredit cleanly without int32 overflow.
        soilWater.rainCredit[{0, 0, 0}] = 0.5;
        env.rainCenter = Cell{100000, 1, 100000};
        env.rainRadiusVoxels = 16;
        step(soilWater, soilWorld, 30, env);
        expect(!soilWater.rainCredit.contains(Cell{0, 0, 0}),
               "Distant rainCredit entries > 6 km away prune cleanly with 64-bit distance math");
    }

    // 5. Streamed world rejects rain when sky column is missing or an unknown chunk intervenes above terrain,
    //    and shallow puddle over Soil infiltrates at <= K_sat (no double-infiltration from RainPonding + SurfaceExchange).
    {
        VoxelWorld streamed;
        streamed.streamed.emplace();
        streamed.streamed->loaded.insert(chunkOf({0, 0, 0}));
        setVoxel(streamed, {0, 0, 0}, Material::Granite);
        expect(materialAt(streamed, {0, 0, 0}) == Material::Granite, "Loaded streamed chunk accepts granite placement");
        WaterState sw;
        WaterEnvironment env{};
        env.active = true;
        env.humidity = 1.0;
        env.solarIrradiance = 0.0;
        env.rainRateMs = 5.0e-4;
        env.rainCenter = Cell{0, 1, 0};
        env.rainRadiusVoxels = 0;
        step(sw, streamed, 150, env);
        expect(sw.budget.rainInflow == 0, "Missing streamed sky column receives zero rainfall");

        streamed.streamed->sky[{0, 0, 0}] = 2; // chunk y=1 is NOT in loaded -> unknown chunk above terrain!
        step(sw, streamed, 150, env);
        expect(sw.budget.rainInflow == 0, "Unknown chunk between terrain and streamed sky blocks rainfall");

        streamed.streamed->loaded.insert({0, 1, 0}); // resolve intervening air chunk -> sky proof now succeeds
        step(sw, streamed, 150, env);
        expect(sw.budget.rainInflow > 0 && waterAt(sw, {0, 1, 0}) > 0 && budgetClosed(sw),
               "Once intervening streamed air chunk resolves, rainfall ponds with exact budget closure");

        // Shallow puddle over Soil under light rain must not exceed single-K_sat infiltration rate.
        VoxelWorld wetSoil;
        WaterState wetWater;
        fillBox(wetSoil, {{-1, -1, -1}, {2, 2, 2}}, Material::Granite);
        setVoxel(wetSoil, {0, 0, 0}, Material::Soil);
        setVoxel(wetSoil, {0, 1, 0}, Material::Air);
        seedWater(wetWater, wetSoil, {{0, 1, 0}, {1, 2, 1}}, 64); // partial puddle (64 < 256)
        env.rainRateMs = 8.0e-6;
        step(wetWater, wetSoil, 30 * 60, env); // 60 s -> K_sat * 60 s = 1.2288 units (floor = 1 unit, never 2!)
        const uint64_t maxSingleKsat = uint64_t(std::floor(double(materialInfo(Material::Soil).conductivity) * 60.0 * WaterUnits / VoxelSize));
        expect(wetWater.budget.infiltrated == maxSingleKsat && budgetClosed(wetWater),
               "Shallow puddle over soil under light rain does not double-infiltrate above K_sat");
    }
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
    rainPondingAndRunoff();
}
