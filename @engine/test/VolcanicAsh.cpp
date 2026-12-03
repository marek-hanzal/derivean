#include "Expect.hpp"
#include "game/type/Game.hpp"
#include "game/type/TerrainCover.hpp"
#include "volcanism/fn/VolcanicAsh.hpp"

#include <chrono>
#include <thread>

using namespace derivean;

namespace {

template<class Condition>
void waitFor(Game& game, Condition condition, const char* message) {
    for (int attempt = 0; attempt < 160 && !condition(); ++attempt) {
        advance(game, {});
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }
    expect(condition(), message);
}

} // namespace

void testVolcanicAsh() {
    PlanetOptions options{};
    options.seed = 42;
    options.cubeReach = 64;
    Game game(options);
    const geometry::TangentAnchor initial = game.anchor;
    const Cell feet = cellAt(game.physics.feet());
    // Sample 1 m beside the player's capsule so sub-voxel spawn rounding cannot block promotion via overlapsMovingVoxel.
    const auto surface = [&] { return coverSurface(game, feet.x + 8, feet.z); };
    waitFor(game, [&] { return surface().has_value(); }, "the initial dry voxel column must stream");
    const Cell original = *surface();
    const Cell key = chunkOf(original);
    const auto direction = geometry::normalized(geometry::localToEcef(
        initial, (key.x + 0.5) * ChunkMeters, 0.0, (key.z + 0.5) * ChunkMeters));
    constexpr double sigma = 2000.0;
    const double stepMass = materialInfo(Material::VolcanicAsh).density * CoverStepHeight;
    // Measure the deposited dose at this raster phase so the fixture can cross the cover
    // boundary precisely regardless of the position of the spawn in the spherical raster.
    weather::SpectralAir calibration;
    volcanism::recordVolcanicFall(calibration.volcanic, direction, sigma, 1.0);
    const double perKg = volcanism::volcanicAshFallAt(calibration, direction);
    expect(perKg > 0.0, "solid ash fixture must land at the test footprint");
    game.nature.sphere.air.volcanic.fall = {};
    const auto addFall = [&](double sixteenths) {
        auto& air = game.nature.sphere.air.volcanic;
        volcanism::recordVolcanicFall(air, direction, sigma, stepMass * sixteenths / perKg);
        ++air.fallRevision;
    };
    const auto stepsAt = [&](Cell cell) { return int(coverAt(game.world.cover, cell).steps); };
    addFall(15.5);
    waitFor(game, [&] { return stepsAt(original) == 15; }, "the game applies fifteen sixteenths to its loaded ground");
    expect(materialAt(game.world, original + Cell{0, 1, 0}) == Material::Air,
           "fifteen sixteenths leave a fractional cover on the original support");

    addFall(2.0);
    const Cell promoted = original + Cell{0, 1, 0};
    waitFor(game, [&] { return materialAt(game.world, promoted) == Material::VolcanicAsh; },
            "sustained fallout promotes one ordinary ash voxel");
    expect(stepsAt(promoted) == 1, "fallout above sixteen sixteenths promotes one voxel and retains the remainder");

    Command teleport{};
    teleport.teleportSphere = geometry::normalized(initial.up + initial.east * 0.1);
    advance(game, teleport);
    teleport.teleportSphere = initial.up;
    advance(game, teleport);
    waitFor(game, [&] { return surface() == promoted; }, "the promoted ash voxel survives a round trip");
    for (int i = 0; i < 12; ++i) advance(game, {});
    expect(surface() == promoted && stepsAt(promoted) == 1,
           "returning to the loaded surface restores its ash exactly once");
}
