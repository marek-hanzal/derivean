#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/GlobeMeshInternal.hpp"

#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "material/constant/Materials.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "terrain/fn/Terrain.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::planet {
namespace {

int globeSubdivideSteps(const grid::IcoGrid& grid, GlobeMeshQuality quality) {
    if (quality == GlobeMeshQuality::Coarse) return 0;
    const double targetSpacingM = quality == GlobeMeshQuality::High ? 30'000.0 : 60'000.0;
    int steps = 0;
    double spacing = grid.meanSpacing;
    while (steps < 2 && spacing > targetSpacingM * 1.35) {
        spacing *= 0.5;
        ++steps;
    }
    return steps;
}

} // namespace

GlobeMeshData buildGlobeMesh(const Planet& planet, GlobeMeshQuality quality, core::Workers* workers) {
    if (quality == GlobeMeshQuality::Coarse) return buildPreviewGlobeMesh(planet, workers);
    const grid::IcoGrid& grid = *planet.grid;
    const int subdivideSteps = globeSubdivideSteps(grid, quality);
    const auto topoPtr = cachedGlobeTopology(grid, subdivideSteps);
    const GlobeTopology& topo = *topoPtr;
    const auto& verts = topo.verts;
    const auto& samples = topo.samples;

    const size_t n = verts.size();
    GlobeMeshData mesh;
    mesh.radius = geometry::PlanetRadius;
    mesh.seaLevel = planet.ocean.seaLevel;
    mesh.surfaceKelvin = planet.climate.surfaceKelvin;
    mesh.positions.resize(n * 3);
    mesh.normals.resize(n * 3);
    mesh.elevations.resize(n);
    mesh.waterLevel.resize(n);
    mesh.crust.resize(n);
    mesh.tectonics.resize(n * 3);
    mesh.meltShare.resize(n);
    mesh.diagnostics.resize(n * 4);
    mesh.oceanFlow.assign(n * 4, 0.0f);
    mesh.colors.resize(n * 3);
    mesh.indices = topo.indices;

    std::vector<float> fineValley(n, 0.0f);
    std::vector<float> fineRidge(n, 0.0f);

    const double meshSpacing = grid.meanSpacing * std::sqrt(double(grid.cells) / double(n));
    const double globeFilter = 0.5 * meshSpacing;
    const auto sampleRange = [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t i = size_t(idx);
            const geometry::Vec3 u = verts[i];
            const grid::TriangleSample& tri = samples[i];
            const terrain::TerrainColumn col = terrain::sampleTerrain(planetTerrainContext(planet), tri, u, globeFilter, topo.coarseFace[i]);
            const double elev = col.ground;

            mesh.positions[i * 3 + 0] = float(u.x);
            mesh.positions[i * 3 + 1] = float(u.y);
            mesh.positions[i * 3 + 2] = float(u.z);
            mesh.elevations[i] = float(elev);
            const double water = terrain::waterSurface(col);
            mesh.waterLevel[i] = float(water);
            const double marineHead = terrain::marineSurface(col);
            auto marine = tri;
            const bool marineSample = marineHead != ocean::DryWaterLevel && ocean::restrictMarineTriangle(planet.ocean, planet.topography.elevation, marineHead, marine);
            const double hf = tri.w[0] * (planet.crust.felsic[size_t(tri.v[0])] / grid.area[size_t(tri.v[0])])
                            + tri.w[1] * (planet.crust.felsic[size_t(tri.v[1])] / grid.area[size_t(tri.v[1])])
                            + tri.w[2] * (planet.crust.felsic[size_t(tri.v[2])] / grid.area[size_t(tri.v[2])]);
            mesh.crust[i] = float(hf);
            const double divergence = planet.lid.divergence.size() == size_t(grid.cells) ? grid::sampleField(planet.lid.divergence, tri) : 0.0;
            const double shear = planet.lid.shearRate.size() == size_t(grid.cells) ? grid::sampleField(planet.lid.shearRate, tri) : 0.0;
            mesh.tectonics[i * 3 + 0] = float(std::max(0.0, -divergence) * 1.0e8);
            mesh.tectonics[i * 3 + 1] = float(std::max(0.0, divergence) * 1.0e8);
            mesh.tectonics[i * 3 + 2] = float(std::max(0.0, shear - 0.5 * std::abs(divergence)) * 1.0e8);

            const bool hasSst = marineSample && planet.ocean.seaSurfaceTemp.size() == size_t(grid.cells);
            const double temp = hasSst ? grid::sampleField(planet.ocean.seaSurfaceTemp, marine) : col.temperatureK;
            const double prec = col.precipitation;
            const double relief = std::max(1.0, col.slope * meshSpacing);
            double lavaCover = 0.0;
            const bool lavaSurface = col.geologicalLavaM > 0.0 && material::voxelIsMolten(col.surface);
            if (lavaSurface) {
                for (int k = 0; k < 3; ++k) {
                    const size_t cell = size_t(tri.v[k]);
                    const auto& lava = planet.crust.magmaticCrust[cell].lava;
                    const double moltenVolume = std::min(lava.volume, lava.enthalpy / (petrology::BasaltDensity * petrology::SilicateFusionJkg));
                    const double cover = std::clamp(moltenVolume / (grid.area[cell] * relief), 0.0, 1.0);
                    lavaCover += tri.w[k] * cover;
                }
            }
            const float magma = float(std::clamp(std::max(lavaCover, grid::sampleField(planet.crust.magmaShare, tri)), 0.0, 1.0));
            mesh.meltShare[i] = magma;
            const material::Material surface = lavaSurface ? col.preVolcanicSurface : col.surface;
            const auto& material = material::definitionOf(surface);
            uint32_t substrate = material.color;
            float coverage = 1.0f;
            if ((surface == material::Material::Gravel || surface == material::Material::Silt) && col.preVolcanicCoverM > 0.0) {
                constexpr double filling = petrology::SedimentDensity / (0.5 * (petrology::BasaltDensity + petrology::FelsicDensity));
                const double thickness = 1.5 * filling * col.preVolcanicCoverM / material.grainSize;
                const double slopeExpose = core::approx::exp(-col.slope / 0.030);
                coverage = float(-core::approx::expm1(-thickness) * slopeExpose);
                if (coverage < 1.0f) substrate = material::definitionOf(terrain::bedrockAt(col, u)).color;
            }
            const double aboveSea = (planet.ocean.surfaceWater > 0.0 && planet.ocean.seaLevel > -50000.0)
                ? (col.ground - planet.ocean.seaLevel) : 0.0;
            const float snow = (!marineSample && magma < 0.1f)
                ? float(terrain::snowCover(col.temperatureK, aboveSea, col.slope, col.precipitation))
                : 0.0f;
            const uint32_t snowRgb = material::definitionOf(material::Material::Snow).color;
            const uint32_t melt = material::definitionOf(material::Material::Magma).color;
            for (int channel = 0; channel < 3; ++channel) {
                const int shift = 16 - 8 * channel;
                const float rockColor = float((substrate >> shift) & 0xff) / 255.0f;
                const float coverColor = float((material.color >> shift) & 0xff) / 255.0f;
                const float dryColor = std::fma(coverage, coverColor - rockColor, rockColor);
                const float snowColor = float((snowRgb >> shift) & 0xff) / 255.0f;
                const float solidColor = std::fma(snow, snowColor - dryColor, dryColor);
                const float meltColor = float((melt >> shift) & 0xff) / 255.0f;
                mesh.colors[i * 3 + channel] = std::fma(magma, meltColor - solidColor, solidColor);
            }
            mesh.diagnostics[i * 4 + 0] = float(col.slope);
            mesh.diagnostics[i * 4 + 2] = float(temp - 273.15);
            mesh.diagnostics[i * 4 + 3] = float(prec);
            if (marineSample) {
                const geometry::SurfaceFrame frame = geometry::geographicFrame(u);
                const geometry::Vec3 cur = (planet.ocean.oceanCurrent.size() == size_t(grid.cells))
                    ? (planet.ocean.oceanCurrent[size_t(marine.v[0])] * marine.w[0]
                     + planet.ocean.oceanCurrent[size_t(marine.v[1])] * marine.w[1]
                     + planet.ocean.oceanCurrent[size_t(marine.v[2])] * marine.w[2])
                    : geometry::Vec3{};
                const double ice = (planet.ocean.seaIce.size() == size_t(grid.cells))
                    ? std::clamp(grid::sampleField(planet.ocean.seaIce, marine), 0.0, 1.0) : 0.0;
                const double upw = (planet.ocean.oceanUpwelling.size() == size_t(grid.cells))
                    ? grid::sampleField(planet.ocean.oceanUpwelling, marine) * 86400.0 : 0.0;
                mesh.oceanFlow[i * 4 + 0] = float(dot(cur, frame.first));
                mesh.oceanFlow[i * 4 + 1] = float(dot(cur, frame.second));
                mesh.oceanFlow[i * 4 + 2] = float(ice);
                mesh.oceanFlow[i * 4 + 3] = float(upw);
            }
            fineValley[i] = float(col.valley);
            fineRidge[i] = float(col.ridge);
        }
    };
    if (workers && int(n) >= 512) workers->parallelFor(int(n), sampleRange, 512);
    else sampleRange(0, int(n));

    computeGlobeNormalsAndTpi(mesh, topo, fineValley, fineRidge, workers);
    return mesh;
}

GlobeMeshData buildGlobeMesh(const Planet& planet, core::Workers* workers, bool subdivide) {
    return buildGlobeMesh(planet, subdivide ? GlobeMeshQuality::Standard : GlobeMeshQuality::Coarse, workers);
}

GlobeMeshData buildGlobeMesh(const World& world, core::Workers* workers) {
    return buildGlobeMesh(world.planet, GlobeMeshQuality::Standard, workers);
}

} // namespace derivean::planet
