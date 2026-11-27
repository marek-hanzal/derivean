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
    mesh.colors.resize(n * 3);
    mesh.indices.reserve(grid.triangles.size() * 3);

    const bool hasOcean = planet.surfaceWater > 0.0;
    for (size_t i = 0; i < n; ++i) {
        const Vec3 u = grid.centre[i];
        const double elev = double(planet.elevation[i]);
        mesh.positions[i * 3 + 0] = float(u.x);
        mesh.positions[i * 3 + 1] = float(u.y);
        mesh.positions[i * 3 + 2] = float(u.z);
        // Preserve true bathymetry so the 3D globe shader renders smooth sub-pixel coastlines and trenches.
        mesh.elevations[i] = float(elev);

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
        } else if (above > 1500.0) {
            const float rock = float(std::clamp((above - 1500.0) / 1300.0, 0.0, 1.0));
            r = 0.40f + 0.20f * rock;
            g = 0.37f + 0.17f * rock;
            b = 0.31f + 0.17f * rock;
        } else if (prec < 0.48) {
            const float arid = float(std::clamp((0.48 - prec) / 0.30, 0.0, 1.0));
            r = 0.56f + 0.18f * arid;
            g = 0.50f + 0.12f * arid;
            b = 0.32f + 0.08f * arid;
        } else {
            // Continents & shelves carry terrestrial biome colour cleanly up to the shoreline;
            // ocean bathymetry is shaded per-pixel from exact interpolated `elev - seaLevel`.
            const float lush = float(std::clamp((prec - 0.48) / 1.3, 0.0, 1.0));
            const float high = float(std::clamp(std::max(0.0, above) / 1500.0, 0.0, 1.0));
            r = (0.31f - 0.15f * lush) * (1.0f - 0.25f * high) + 0.38f * 0.25f * high;
            g = (0.44f - 0.06f * lush) * (1.0f - 0.28f * high) + 0.36f * 0.28f * high;
            b = (0.20f - 0.07f * lush) * (1.0f - 0.20f * high) + 0.28f * 0.20f * high;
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
