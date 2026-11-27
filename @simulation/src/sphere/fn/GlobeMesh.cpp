#include "sphere/fn/SphereQuery.hpp"

#include "geometry/constant/Sphere.hpp"

#include <algorithm>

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

    for (size_t i = 0; i < n; ++i) {
        const Vec3 u = grid.centre[i];
        const double elev = double(planet.elevation[i]);
        const double drawnElev = std::max(elev, planet.seaLevel);
        mesh.positions[i * 3 + 0] = float(u.x);
        mesh.positions[i * 3 + 1] = float(u.y);
        mesh.positions[i * 3 + 2] = float(u.z);
        mesh.elevations[i] = float(drawnElev);

        const double above = elev - planet.seaLevel;
        const double temp = double(planet.temperature[i]);
        const double prec = double(planet.precipitation[i]);
        const float magma = planet.magmaShare[i];
        float r = 0.06f, g = 0.22f, b = 0.42f;
        if (magma > 0.35f) {
            // Molten Hadean magma ocean & active spreading rifts glow incandescent orange-red.
            const float glow = std::clamp((magma - 0.35f) / 0.65f, 0.0f, 1.0f);
            r = 0.22f + 0.76f * glow;
            g = 0.06f + 0.36f * glow * glow;
            b = 0.04f + 0.06f * glow;
        } else if (above <= 0.0) {
            const float shallow = float(std::clamp(1.0 + above / 2800.0, 0.0, 1.0));
            r = 0.02f + 0.06f * shallow;
            g = 0.10f + 0.24f * shallow;
            b = 0.24f + 0.30f * shallow;
        } else if (temp < 269.0 || above > 2800.0) {
            r = 0.86f, g = 0.89f, b = 0.93f;
        } else if (above > 1400.0) {
            r = 0.42f, g = 0.39f, b = 0.36f;
        } else if (prec < 0.45) {
            r = 0.68f, g = 0.58f, b = 0.38f;
        } else {
            const float lush = float(std::clamp((prec - 0.45) / 1.2, 0.0, 1.0));
            r = 0.28f - 0.14f * lush;
            g = 0.42f - 0.06f * lush;
            b = 0.18f - 0.06f * lush;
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
