#include "sphere/fn/SphereQuery.hpp"

#include "geometry/constant/Sphere.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::sim {

GlobeMeshData buildGlobeMesh(const SphereWorld& world) {
    const SpherePlanet& planet = world.planet;
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    GlobeMeshData mesh;
    mesh.radius = PlanetRadius;
    mesh.seaLevel = planet.seaLevel;
    mesh.positions.resize(n * 3);
    mesh.elevations.resize(n);
    mesh.crust.resize(n);
    mesh.colors.resize(n * 3);
    mesh.indices.reserve(grid.triangles.size() * 3);

    const bool hasOcean = planet.surfaceWater > 0.0;
    for (size_t i = 0; i < n; ++i) {
        const Vec3 u = grid.centre[i];
        const double elev = double(planet.elevation[i]);
        mesh.positions[i * 3 + 0] = float(u.x);
        mesh.positions[i * 3 + 1] = float(u.y);
        mesh.positions[i * 3 + 2] = float(u.z);
        // Preserve true bathymetry and underlying felsic continental crust thickness for the 3D globe map.
        mesh.elevations[i] = float(elev);
        mesh.crust[i] = float(planet.felsic[i] / grid.area[i]);

        const double above = hasOcean ? (elev - planet.seaLevel) : (elev + 4000.0);
        const double temp = double(planet.temperature[i]);
        const double prec = double(planet.precipitation[i]);
        const float magma = planet.magmaShare[i];

        float r = 0.24f, g = 0.38f, b = 0.18f;
        if (magma > 0.35f) {
            // Molten Hadean magma ocean & active spreading rifts glow incandescent orange-red.
            const float glow = std::clamp((magma - 0.35f) / 0.65f, 0.0f, 1.0f);
            r = 0.22f + 0.76f * glow;
            g = 0.06f + 0.36f * glow * glow;
            b = 0.04f + 0.06f * glow;
        } else if (!hasOcean) {
            // Cooling primordial basaltic crust.
            r = 0.22f, g = 0.21f, b = 0.20f;
        } else if (temp < 269.0 || above > 2800.0) {
            r = 0.87f, g = 0.90f, b = 0.94f;
        } else {
            // Smooth physical biome transition: lush rainforest -> temperate green -> golden arid desert -> alpine rock.
            const float lush = float(std::clamp((prec - 0.55) / 1.25, 0.0, 1.0));
            const float arid = float(std::clamp((0.58 - prec) / 0.34, 0.0, 1.0));
            const float high = float(std::clamp(std::max(0.0, above) / 1800.0, 0.0, 1.0));
            const float rock = float(std::clamp((above - 1350.0) / 1400.0, 0.0, 1.0));
            float gr = 0.30f - 0.14f * lush;
            float gg = 0.43f - 0.05f * lush;
            float gb = 0.19f - 0.07f * lush;
            // Blend smoothly into warm ochre savanna/desert in dry Hadley subsidence belts (zero sharp lat stripe!).
            gr = gr * (1.0f - arid) + 0.72f * arid;
            gg = gg * (1.0f - arid) + 0.61f * arid;
            gb = gb * (1.0f - arid) + 0.39f * arid;
            // Blend smoothly into highland/alpine rock with elevation.
            const float rMix = std::clamp(0.20f * high + 0.72f * rock, 0.0f, 0.92f);
            r = gr * (1.0f - rMix) + 0.48f * rMix;
            g = gg * (1.0f - rMix) + 0.44f * rMix;
            b = gb * (1.0f - rMix) + 0.38f * rMix;
        }
        mesh.colors[i * 3 + 0] = r;
        mesh.colors[i * 3 + 1] = g;
        mesh.colors[i * 3 + 2] = b;
    }
    for (const IcoTriangle& t : grid.triangles) {
        mesh.indices.push_back(uint32_t(t.v[0]));
        mesh.indices.push_back(uint32_t(t.v[1]));
        mesh.indices.push_back(uint32_t(t.v[2]));
    }
    return mesh;
}

} // namespace derivean::sim
