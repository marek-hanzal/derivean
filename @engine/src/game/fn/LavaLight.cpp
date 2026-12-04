#include "planet/fn/SurfaceContext.hpp"
#include "game/type/LavaLight.hpp"
#include "terrain/fn/Terrain.hpp"

#include "game/type/Game.hpp"
#include "planet/fn/WorldQuery.hpp"

#include <cmath>

namespace derivean {

void projectPrimordialLight(Game& game, Frame& frame) {
    const auto& planet = game.nature.sphere.planet;
    if (planet.tectonics.nucleated || planet.climate.surfaceKelvin <= 1250.0) return;
    auto& light = game.primordialLight;
    constexpr double Step = 8.0;
    const double x0 = (std::floor(frame.eye[0] / Step) + 0.5) * Step;
    const double z0 = (std::floor(frame.eye[2] / Step) + 0.5) * Step;
    if (!light.sampled || light.epoch != game.anchorEpoch || light.x != x0 || light.z != z0) {
        light.sampled = true;
        light.epoch = game.anchorEpoch;
        light.x = x0;
        light.z = z0;
        light.count = 0;
        light.localKelvin = float(planet.climate.surfaceKelvin);
        int32_t hint = -1;
        const auto& anchor = game.anchor;
        const auto sample = [&](double x, double z, float radius) {
            const auto u = geometry::normalized(anchor.up * anchor.radius + anchor.east * x + anchor.south * z);
            const auto col = terrain::sampleTerrain(planet::planetTerrainContext(planet), u, &hint);
            if (!material::voxelIsMolten(col.surface)) return;
            // At full melt the absolute temperature can exceed the upper phase boundary.
            const float kelvin = col.primordialMeltFraction < 1.0
                ? float(std::lerp(double(material::definition::Basalt.solidus), double(material::definition::Komatiite.liquidus),
                                  col.primordialMeltFraction))
                : light.localKelvin;
            light.samples[light.count++] = {{x, col.ground + 0.16, z}, radius, kelvin};
        };
        for (int z = -2; z <= 2; ++z)
            for (int x = -2; x <= 2; ++x) sample(x0 + x * Step, z0 + z * Step, float(Step * 0.5));
        // Disjoint larger patches carry radiance to the walls around a lake or a broad fissure.
        const double lakeX = (std::floor(x0 / 64.0) + 0.5) * 64.0;
        const double lakeZ = (std::floor(z0 / 64.0) + 0.5) * 64.0;
        for (int z = -3; z <= 3; ++z)
            for (int x = -3; x <= 3; ++x)
                if (x < -1 || x > 1 || z < -1 || z > 1) sample(lakeX + x * 64.0, lakeZ + z * 64.0, 32.0f);
    }
    frame.primordialTemperatureK = light.localKelvin;
    frame.primordialLavaLights.assign(light.samples.begin(), light.samples.begin() + light.count);
}

} // namespace derivean
