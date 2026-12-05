// Cohesive SphereLandform conservation, Priority-Flood continuity, coastal/aeolian
// exchange, multi-tributary incision, LOD fade and worker-determinism suite (753 lines).
#include "planet/fn/SurfaceContext.hpp"
#include "core/service/Workers.hpp"
#include "terrain/fn/Terrain.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Metric.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/SedimentCompaction.hpp"
#include "aeolian/fn/AeolianWind.hpp"
#include "geomorphology/fn/Landform.hpp"
#include "landform/fn/LandformCoastline.hpp"
#include "landform/fn/LandformFlow.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "channels/fn/ChannelEvolution.hpp"
#include "channels/fn/ChannelMesh.hpp"
#include "coast/fn/CoastErosion.hpp"
#include "hydrology/fn/ChannelProfile.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "geomorphology/fn/Landform.hpp"
#include "landform/fn/LandformFlow.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "channels/fn/ChannelEvolution.hpp"
#include "channels/fn/ChannelMesh.hpp"
#include "hydrology/fn/ChannelProfile.hpp"
#include "hydrology/fn/Rivers.hpp"
#include "channels/type/Channels.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/Ocean.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/fn/GlobeMesh.hpp"
#include "weather/fn/Climate.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <vector>

using namespace derivean;
using namespace derivean::planet;
using namespace derivean::hydrology;
using namespace derivean::geomorphology;
using namespace derivean::landform;
using namespace derivean::channels;

namespace {

void require(bool pass, const char* message) {
    if (pass) return;
    std::fprintf(stderr, "SphereLandform FAILED: %s\n", message);
    std::exit(1);
}

planet::Planet slopedDrainage() {
    planet::Planet world;
    world.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(3));
    const auto& grid = *world.grid;
    world.time = 16e6;
    world.ocean.seaLevel = -1800.0;
    world.topography.elevation.resize(grid.cells);
    world.crust.felsic.resize(grid.cells);
    world.crust.basalt.resize(grid.cells);
    world.crust.sediment.resize(grid.cells);
    world.crust.basaltSediment.resize(grid.cells);
    world.topography.macroGrad.resize(grid.cells);
    world.ocean.oceanWet.resize(grid.cells);
    world.ocean.oceanMask.resize(grid.cells);
    world.crust.basement.resize(grid.cells);
    world.crust.magmaShare.resize(grid.cells);
    world.climate.temperature.assign(grid.cells, 293.15f);
    world.climate.precipitation.assign(grid.cells, 2.3f);
    world.crust.geotherm.assign(grid.cells, 0.04f);
    world.crust.digFloor.assign(grid.cells, 4000.0f);
    world.hydrology.landformExchange.resize(grid.cells);
    const geometry::Vec3 height{4200.0, 0.0, 900.0};
    for (int i = 0; i < grid.cells; ++i) {
        const geometry::Vec3 u = grid.centre[i];
        const double area = grid.area[i];
        world.topography.elevation[i] = float(dot(u, height));
        world.topography.macroGrad[i] = (height - u * dot(u, height)) * (1.0 / geometry::PlanetRadius);
        world.crust.felsic[i] = u.z > 0.0 ? area * 8000.0 : 0.0;
        world.crust.basalt[i] = area * 9000.0;
        world.crust.sediment[i] = area * 4.0;
        world.crust.basaltSediment[i] = area * 3.0;
        world.crust.basement[i] = u.z > 0.0 ? petrology::Basement::Craton : petrology::Basement::Oceanic;
        if (world.topography.elevation[i] < world.ocean.seaLevel) {
            world.ocean.oceanWet[i] = 1;
            world.ocean.oceanMask[i] = 1.0f;
            world.ocean.surfaceWater += (world.ocean.seaLevel - world.topography.elevation[i]) * area;
        }
    }
    return world;
}

std::array<double, 4> checkLayerVolumes(const Landform& landform) {
    const auto& grid = *landform.grid;
    const double tolerance = 32.0 * std::numeric_limits<float>::epsilon();
    const auto cutBulk = landform.channels
        ? channels::channelCutBulkByOwner(*grid.coarse, *landform.channels)
        : std::vector<std::array<double, 4>>{};
    std::array<double, 4> totalMoved{};
    for (int owner = 0; owner < grid.coarse->cells; ++owner) {
        std::array<double, 4> net{}, moved{};
        for (int k = grid.ownerOffsets[owner]; k < grid.ownerOffsets[owner + 1]; ++k) {
            const int i = grid.ownedVertices[k];
            for (size_t layer = 0; layer < net.size(); ++layer) {
                const double volume = double(landform.relief[i][layer]) * grid.area[i];
                net[layer] += volume;
                moved[layer] += std::abs(volume);
            }
        }
        for (size_t layer = 0; layer < net.size(); ++layer) {
            const double cut = cutBulk.empty() ? 0.0 : cutBulk[size_t(owner)][layer];
            require(std::abs(net[layer] - cut) <= tolerance * (moved[layer] + cut),
                    "each owner's layer retains its regional volume");
            totalMoved[layer] += moved[layer];
        }
    }
    return totalMoved;
}

geometry::Vec3 directionAt(const std::vector<geometry::Vec3>& positions, const grid::TriangleSample& sample) {
    return normalized(positions[sample.v[0]] * sample.w[0] + positions[sample.v[1]] * sample.w[1] +
                      positions[sample.v[2]] * sample.w[2]);
}

void checkTerrainSampling(const planet::Planet& regional, const planet::Planet& detailed) {
    const auto& fine = *detailed.landform->grid;
    int best = -1;
    double largest = 0.0;
    for (int i = 0; i < int(fine.centre.size()); ++i) {
        const auto& layers = detailed.landform->relief[i];
        const double height = std::abs(std::accumulate(layers.begin(), layers.end(), 0.0));
        if (height <= largest) continue;
        const auto col = terrain::sampleTerrain(planet::planetTerrainContext(regional), fine.centre[i]);
        if (terrain::waterSurface(col) > col.ground) continue;
        best = i;
        largest = height;
    }
    require(best >= 0 && largest > 0.01, "actual river exchange creates measurable dry relief");

    const geometry::Vec3 u = fine.centre[best];
    const auto anchor = grid::detailAnchorAt(fine, best);
    const auto coarse = grid::locateTriangle(*regional.grid, u);
    const auto local = grid::locateDetailTriangle(fine, coarse);
    require(length(u - directionAt(regional.grid->centre, anchor)) < 1e-12 &&
            length(u - directionAt(fine.centre, local)) < 1e-12,
            "the owning coarse face and nested fine triangles locate the same ECEF point");
    const auto original = terrain::sampleTerrain(planet::planetTerrainContext(regional), u);
    const auto refined = terrain::sampleTerrain(planet::planetTerrainContext(detailed), u);
    const auto layers = detailed.landform->relief[best];
    constexpr double ToleranceM = 1e-5;
    require(std::abs((refined.felsicM - original.felsicM) - layers[0]) < ToleranceM &&
            std::abs((refined.basaltM - original.basaltM) - layers[1]) < ToleranceM &&
            std::abs((refined.cover - original.cover) - (layers[2] + layers[3])) < ToleranceM &&
            std::abs((refined.ground - original.ground) - std::accumulate(layers.begin(), layers.end(), 0.0)) < ToleranceM,
            "the queried bed and constituent layers use the stored refinement");
    const double contact = std::midpoint(original.ground, refined.ground);
    require((terrain::solidAt(original, u, contact) == material::Material::Air) !=
            (terrain::solidAt(refined, u, contact) == material::Material::Air), "solid material follows the refined surface");

    const auto horizon = terrain::sampleTerrain(planet::planetTerrainContext(detailed), u, nullptr, 0.5 * fine.meanSpacing);
    const auto midLod = terrain::sampleTerrain(planet::planetTerrainContext(detailed), u, nullptr, 0.75 * fine.meanSpacing);
    const auto globeLod = terrain::sampleTerrain(planet::planetTerrainContext(detailed), u, nullptr, 2.0 * fine.meanSpacing);
    const auto coarseLod = terrain::sampleTerrain(planet::planetTerrainContext(detailed), u, nullptr, regional.grid->meanSpacing);
    const double horizonDelta = horizon.ground - original.ground;
    const double midDelta = midLod.ground - original.ground;
    require(std::abs(midDelta - 0.5 * horizonDelta) < 1e-4 * std::max(1.0, std::abs(horizonDelta)) &&
            globeLod.ground == original.ground && globeLod.cover == original.cover &&
            coarseLod.ground == original.ground && coarseLod.cover == original.cover &&
            coarseLod.felsicM == original.felsicM && coarseLod.basaltM == original.basaltM,
            "Nyquist window fades broad relief cleanly over [0.5, 1.0] spacing and coarse globe footprints avoid sub-Nyquist aliasing");
    // On an unchanneled dry vertex, 0 m and 0.5 * spacing share the exact same material surface.
    const auto cutOwners = detailed.landform->channels
        ? channels::channelCutBulkByOwner(*regional.grid, *detailed.landform->channels)
        : std::vector<std::array<double, 4>>{};
    for (int i = 0; i < int(fine.centre.size()); ++i) {
        const auto& l = detailed.landform->relief[size_t(i)];
        if (std::abs(double(l[0]) + l[1] + l[2] + l[3]) <= 0.01) continue;
        const int ow = fine.anchors[size_t(i)].owner;
        if (!cutOwners.empty() && cutOwners[size_t(ow)] != std::array<double, 4>{}) continue;
        const auto regCol = terrain::sampleTerrain(planet::planetTerrainContext(regional), fine.centre[size_t(i)]);
        if (terrain::waterSurface(regCol) > regCol.ground) continue;
        const auto fine0 = terrain::sampleTerrain(planet::planetTerrainContext(detailed), fine.centre[size_t(i)], nullptr, 0.0);
        const auto fineH = terrain::sampleTerrain(planet::planetTerrainContext(detailed), fine.centre[size_t(i)], nullptr, 0.5 * fine.meanSpacing);
        require(fineH.ground == fine0.ground && fineH.cover == fine0.cover,
                "unchanneled dry vertices keep identical material surface at 0 m and 0.5 * spacing");
        break;
    }

    // 2x-subdivided GlobeMesh aligns 1:1 with SphereDetailGrid and surfaces landform relief without aliasing,
    // while unsubdivided preview GlobeMesh stays at the regional balance.
    const GlobeMeshData regionalMesh = buildGlobeMesh(regional, nullptr, true);
    const GlobeMeshData detailedMesh = buildGlobeMesh(detailed, nullptr, true);
    const GlobeMeshData previewReg = buildGlobeMesh(regional, nullptr, false);
    const GlobeMeshData previewDet = buildGlobeMesh(detailed, nullptr, false);
    require(detailedMesh.indices.size() == regional.grid->triangles.size() * 16 * 3 &&
            detailedMesh.elevations.size() == fine.centre.size(),
            "2x-subdivided globe mesh matches SphereDetailGrid vertex and triangle counts");
    size_t matchIdx = 0;
    double bestDot = -2.0;
    for (size_t i = 0; i < detailedMesh.elevations.size(); ++i) {
        const geometry::Vec3 p{detailedMesh.positions[i * 3 + 0], detailedMesh.positions[i * 3 + 1], detailedMesh.positions[i * 3 + 2]};
        const double d = dot(p, u);
        if (d > bestDot) { bestDot = d; matchIdx = i; }
    }
    const double globeDelta = double(detailedMesh.elevations[matchIdx]) - double(regionalMesh.elevations[matchIdx]);
    require(bestDot > 1.0 - 1.0e-6 &&
            std::abs(globeDelta - horizonDelta) <= 1.0e-3 * std::max(1.0, std::abs(horizonDelta)) &&
            previewDet.elevations == previewReg.elevations,
            "2x-subdivided globe mesh surfaces scale-consistent SphereLandform relief while unsubdivided preview avoids aliasing");
}

void checkShoreline(core::Workers& workers) {
    auto regional = slopedDrainage();
    const auto& grid = *regional.grid;
    const auto mixed = std::find_if(grid.triangles.begin(), grid.triangles.end(), [&](const grid::IcoTriangle& face) {
        return std::count_if(face.v.begin(), face.v.end(), [&](int i) { return regional.ocean.oceanWet[i]; }) == 1;
    });
    require(mixed != grid.triangles.end(), "the coastal fixture has one wet corner and two dry corners");
    constexpr double WetDepthM = 100.0, DryRiseM = 1000.0;
    for (int i : mixed->v) {
        const float elevation = float(regional.ocean.seaLevel + (regional.ocean.oceanWet[i] ? -WetDepthM : DryRiseM));
        if (regional.ocean.oceanWet[i]) regional.ocean.surfaceWater += grid.area[i] * (regional.topography.elevation[i] - elevation);
        regional.topography.elevation[i] = elevation;
    }

    [&]() { auto _c = planet::planetHydrologyContext(regional); return erodeSurface(_c, regional.time, regional.hydrology.landformExchange); }();
    auto detailed = regional;
    [&]() { auto _c = planet::planetAdvanceLandformContext(detailed); return advanceLandform(_c, &workers, regional.time); }();
    require(detailed.landform && std::any_of(mixed->v.begin(), mixed->v.end(), [&](int i) {
        return !regional.ocean.oceanWet[i] && detailed.landform->active[i];
    }), "accepted transfer creates fine relief in the dry part of a coastal column");

    // MR-1 volumetric coastline contract: coastal cells may reshape sub-cell shoreline relief
    // while strictly conserving per-layer rock volume, V_water(H), layer positivity, and marine connectivity.
    checkLayerVolumes(*detailed.landform);
    const auto& fine = *detailed.landform->grid;
    const auto columns = readRiverTerrain(planet::planetLandformColumnContext(detailed), &workers);
    const std::vector<LandformLayers> zeroRelief(fine.centre.size());
    for (int owner = 0; owner < grid.cells; ++owner) {
        const auto verts = ownedVertices(fine, owner);
        bool marineOrCoastal = detailed.ocean.oceanWet[size_t(owner)] != 0;
        for (int32_t v : verts) marineOrCoastal |= columns[size_t(v)].coastalMarine;
        if (!marineOrCoastal) continue;
        const double vRef = volumetricMarineWaterM3(fine, verts, columns, zeroRelief, detailed.ocean.seaLevel);
        const double vFin = volumetricMarineWaterM3(fine, verts, columns, detailed.landform->relief, detailed.ocean.seaLevel);
        const double scale = std::max({1.0, vRef, grid.area[size_t(owner)]});
        require(std::abs(vFin - vRef) <= 1.0e-5 * scale,
                "volumetric coastline refinement conserves V_water(H) at fixed sea level");
        require(marineSubmergedConnected(fine, verts, columns, detailed.landform->relief,
                                         detailed.ocean.seaLevel, detailed.ocean.oceanWet),
                "volumetric coastline refinement preserves marine connectivity without isolated pits");
    }

    const auto checkPoint = [&](geometry::Vec3 u) {
        const auto fineBed = terrain::sampleTerrain(planet::planetTerrainContext(detailed), u);
        require(fineBed.cover >= 0.0 && fineBed.felsicM >= 0.0 && fineBed.basaltM >= 0.0,
                "coastal volumetric refinement preserves non-negative material layer thicknesses");
        return terrain::waterSurface(fineBed) > fineBed.ground;
    };
    bool sawDry = false, sawWet = false;
    for (int coarse = 0; coarse < int(grid.triangles.size()); ++coarse) {
        const auto& corners = grid.triangles[coarse].v;
        const auto wet = std::count_if(corners.begin(), corners.end(), [&](int i) { return regional.ocean.oceanWet[i]; });
        if (wet == 0 || wet == 3) continue;
        const int first = 16 * coarse;
        for (int face = first; face < first + 16; ++face) {
            const bool isWet = checkPoint(directionAt(fine.centre, {grid::detailFaceAt(fine, face), {1.0, 1.0, 1.0}}));
            sawWet |= isWet;
            sawDry |= !isWet;
        }
    }
    require(sawDry && sawWet,
            "local sampling crosses the actual water contact across refined coastal triangles");
}

bool closeRel(double a, double b, double relTol = 1.0e-12) {
    return std::abs(a - b) <= relTol * std::max({1.0, std::abs(a), std::abs(b)});
}

// Acceptance #1: L7 Priority-Flood drainage continuity across deliberate local hollows
// and endorheic L5 lakes, with 100% continental runoff conserved to valid outlets.
void checkDrainageContinuity(core::Workers& single, core::Workers& parallel) {
    auto world = slopedDrainage();
    const auto& grid = *world.grid;
    world.hydrology.freshwaterLevel.assign(size_t(grid.cells), ocean::DryWaterLevel);

    // Pick a high dry interior L5 cell as a real endorheic lake (freshwaterLevel > elevation).
    int lakeCell = -1;
    for (int i = 0; i < grid.cells; ++i) {
        if (world.ocean.oceanWet[size_t(i)]) continue;
        bool interior = true;
        for (int k = 0; k < grid.degree[size_t(i)]; ++k)
            if (world.ocean.oceanWet[size_t(grid.neighbors[size_t(i)][k])]) interior = false;
        if (interior && world.topography.elevation[size_t(i)] > 1500.0f) {
            lakeCell = i;
            break;
        }
    }
    require(lakeCell >= 0, "slopedDrainage has a high dry interior cell for an endorheic lake");
    world.topography.elevation[size_t(lakeCell)] -= 600.0f;
    world.hydrology.freshwaterLevel[size_t(lakeCell)] = double(world.topography.elevation[size_t(lakeCell)]) + 250.0;

    auto detail = grid::makeDetailGrid(world.grid);
    auto landform = std::make_shared<Landform>();
    landform->grid = detail;
    landform->relief.assign(detail->centre.size(), LandformLayers{});
    landform->active.assign(size_t(grid.cells), 0);
    world.landform = landform;

    const auto columns = readRiverTerrain(planet::planetLandformColumnContext(world), &parallel);
    const size_t n = columns.size();

    // Punch deliberate deep local depressions (isolated single-vertex pits and a 2-vertex basin)
    // in the dry interior so strictly-downhill routing would drop their entire catchment.
    std::vector<LandformLayers> relief(n);
    std::vector<int32_t> pits;
    for (int32_t i = 0; i < int32_t(n); ++i) {
        if (columns[size_t(i)].submerged || !columns[size_t(i)].solid || columns[size_t(i)].runoff <= 0.0f) continue;
        bool allDryNeighbors = true;
        for (int32_t j : detail->neighbors[size_t(i)]) {
            if (j < 0) break;
            if (columns[size_t(j)].submerged || !columns[size_t(j)].solid) {
                allDryNeighbors = false;
                break;
            }
        }
        if (!allDryNeighbors) continue;
        if (pits.size() < 6) {
            bool farFromExisting = true;
            for (int32_t p : pits) {
                if (p == i) farFromExisting = false;
                for (int32_t nb : detail->neighbors[size_t(p)])
                    if (nb == i) farFromExisting = false;
            }
            if (farFromExisting) {
                relief[size_t(i)][1] = -900.0f;
                pits.push_back(i);
            }
        }
    }
    require(pits.size() >= 4, "synthetic fixture establishes multiple isolated L7 hollows");
    // Also deepen one neighbor of the first pit to create a multi-vertex closed hollow.
    const int32_t twinPit = detail->neighbors[size_t(pits[0])][0];
    if (twinPit >= 0 && !columns[size_t(twinPit)].submerged) relief[size_t(twinPit)][1] = -850.0f;

    LandformDrainage d1, d4;
    const auto f1 = routeLandformRunoff(*detail, columns, relief, &single, &d1);
    const auto f4 = routeLandformRunoff(*detail, columns, relief, &parallel, &d4);
    require(f1.size() == f4.size() && d1.reach.size() == n && d4.reach.size() == n,
            "drainage routing produces full fine-vertex arrays");
    for (size_t i = 0; i < n; ++i) {
        require(f1[i].rockCut == f4[i].rockCut && f1[i].coverCut == f4[i].coverCut &&
                f1[i].deposit == f4[i].deposit &&
                d1.reach[i].downstream == d4.reach[i].downstream &&
                d1.reach[i].outlet == d4.reach[i].outlet &&
                d1.reach[i].dischargeM3Yr == d4.reach[i].dischargeM3Yr,
                "Priority-Flood routing is bit-identical across worker counts");
    }

    // Verify 100% continental discharge reaches real ocean or endorheic-lake outlets with zero cycles.
    double totalContinentalRunoff = 0.0;
    double totalOutletDischarge = 0.0;
    bool reachedOcean = false;
    bool reachedLake = false;
    for (size_t i = 0; i < n; ++i) {
        const auto& c = columns[i];
        const auto& r = d1.reach[i];
        if (c.submerged) {
            require(r.outlet == int32_t(i) && r.downstream == -1, "submerged vertex is its own terminal outlet");
            totalOutletDischarge += r.dischargeM3Yr;
            if (r.dischargeM3Yr > 0.0) {
                if (int32_t(i) == lakeCell) reachedLake = true;
                else reachedOcean = true;
            }
            continue;
        }
        if (!c.solid) continue;
        totalContinentalRunoff += double(c.runoff);
        require(r.downstream >= 0 && r.outlet >= 0 && columns[size_t(r.outlet)].submerged,
                "every dry L7 vertex routes continuously to a real submerged ocean or lake outlet");
        // Walk downstream to prove strict acyclicity and termination at r.outlet.
        int32_t cur = int32_t(i);
        size_t steps = 0;
        while (cur >= 0 && !columns[size_t(cur)].submerged) {
            cur = d1.reach[size_t(cur)].downstream;
            ++steps;
            require(steps <= n, "Priority-Flood drainage tree is strictly acyclic");
        }
        require(cur == r.outlet, "downstream walk terminates at the recorded outlet");
    }
    for (int32_t pit : pits) {
        const auto& r = d1.reach[size_t(pit)];
        require(r.downstream >= 0 && r.outlet >= 0 && r.dischargeM3Yr >= double(columns[size_t(pit)].runoff),
                "deliberate local L7 hollow breaches/spills continuously without dropping runoff");
    }
    require(totalContinentalRunoff > 0.0 &&
            closeRel(totalOutletDischarge, totalContinentalRunoff, 1.0e-12),
            "100% of continental L7 discharge reaches valid ocean or endorheic-lake outlets (< 1e-12)");
    require(reachedOcean && reachedLake,
            "Priority-Flood routes continental runoff to both marine ocean and L5 endorheic-lake outlets");
}

// Acceptance #2: Immediate geological-step cadence (no 16 Myr lag) & exact coastal/aeolian
// landformExchange conservation (< 1e-12).
void checkCoastalAndAeolianExchange(core::Workers& workers) {
    // 2a. Verify advanceSphereLandform runs on a 2 Myr geological step (no 16 Myr lag).
    {
        auto fast = slopedDrainage();
        fast.time = 2.0e6;
        [&]() { auto _c = planet::planetHydrologyContext(fast); return erodeSurface(_c, 2.0e6, fast.hydrology.landformExchange); }();
        [&]() { auto _c = planet::planetAdvanceLandformContext(fast); return advanceLandform(_c, &workers, 2.0e6); }();
        require(fast.landform && fast.landform->years == fast.time &&
                std::any_of(fast.landform->active.begin(), fast.landform->active.end(),
                            [](uint8_t a) { return a != 0; }),
                "advanceSphereLandform tracks a 2 Myr geological step with zero 16 Myr lag");
        checkLayerVolumes(*fast.landform);
    }

    // 2b. Coastal cliff retreat & sediment rework exchange conservation (< 1e-12).
    {
        planet::Planet coast;
        coast.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(4));
        const auto& grid = *coast.grid;
        const size_t n = size_t(grid.cells);
        const int sea = grid::locateCell(grid, {1.0, 0.0, 0.0});
        coast.mantle.omega = 7.292115e-5;
        coast.ocean.seaLevel = 0.0;
        coast.climate.surfaceKelvin = 290.0;
        coast.ocean.salinity = 35.0;
        coast.topography.elevation.assign(n, 60.0f);
        coast.topography.elevation[size_t(sea)] = -120.0f;
        coast.ocean.surfaceWater = 120.0 * grid.area[size_t(sea)];
        coast.ocean.oceanWet.assign(n, 0);
        coast.ocean.oceanWet[size_t(sea)] = 1;
        coast.ocean.oceanMask.assign(n, 0.0f);
        coast.ocean.oceanMask[size_t(sea)] = 1.0f;
        coast.crust.magmaShare.assign(n, 0.0f);
        coast.climate.temperature.assign(n, 290.0f);
        coast.climate.precipitation.assign(n, 1.5f);
        coast.crust.felsic.assign(n, 0.0);
        coast.crust.basalt.assign(n, 0.0);
        coast.crust.sediment.assign(n, 0.0);
        coast.crust.basaltSediment.assign(n, 0.0);
        coast.crust.alteredCrust.resize(n);
        coast.hydrology.landformExchange.resize(n);
        for (int k = 0; k < grid.degree[size_t(sea)]; ++k) {
            const size_t j = size_t(grid.neighbors[size_t(sea)][k]);
            coast.crust.felsic[j] = 10.0 * grid.area[j];
            coast.crust.basalt[j] = 500.0 * grid.area[j];
            coast.crust.sediment[j] = 0.02 * grid.area[j];
            coast.crust.basaltSediment[j] = 0.01 * grid.area[j];
        }
        const auto beforeFelsic = coast.crust.felsic;
        const auto beforeBasalt = coast.crust.basalt;
        const auto beforeSed = coast.crust.sediment;
        const auto beforeBasSed = coast.crust.basaltSediment;

        coast::erodeCoasts({*coast.grid, coast.topography.elevation, coast.ocean,
                            {coast.hydrology.freshwaterCellM3, coast.hydrology.freshwaterLevel,
                             coast.hydrology.freshwaterVolume},
                            coast.crust, coast.tectonics.damage, coast.climate.temperature,
                            coast.climate.surfaceKelvin, coast.mantle.omega,
                            coast.ledger.boundWater, coast.ledger.eroded, coast.ledger.deposited},
                           10.0e6, &workers, coast.hydrology.landformExchange);

        double removedFelsic = 0.0, removedBasalt = 0.0;
        double depositedFelsic = 0.0, depositedBasalt = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const auto& ex = coast.hydrology.landformExchange[i];
            const double res = coast.crust.alteredCrust[i].residue;
            require(closeRel(beforeFelsic[i] - coast.crust.felsic[i], ex.removedM3[0]),
                    "coastal exchange matches per-cell felsic bedrock cut to < 1e-12");
            require(closeRel(beforeBasalt[i] - (coast.crust.basalt[i] + res), ex.removedM3[1]),
                    "coastal exchange matches per-cell basalt bedrock cut to < 1e-12");
            require(closeRel(coast.crust.sediment[i] - beforeSed[i], ex.depositedM3[0] - ex.removedM3[2]),
                    "coastal exchange matches per-cell felsic cover balance to < 1e-12");
            require(closeRel(coast.crust.basaltSediment[i] - beforeBasSed[i], ex.depositedM3[1] - ex.removedM3[3]),
                    "coastal exchange matches per-cell basaltic cover balance to < 1e-12");
            removedFelsic += ex.removedM3[0] + ex.removedM3[2];
            removedBasalt += ex.removedM3[1] + ex.removedM3[3];
            depositedFelsic += ex.depositedM3[0];
            depositedBasalt += ex.depositedM3[1];
        }
        require(removedFelsic > 0.0 && removedBasalt > 0.0 &&
                closeRel(removedFelsic, depositedFelsic) &&
                closeRel(removedBasalt, depositedBasalt),
                "coastal exchange conserves global felsic and basaltic rock+sediment to < 1e-12");
    }

    // 2c. Aeolian sand deflation & deposition exchange conservation (< 1e-12).
    {
        planet::Planet wind;
        wind.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(4));
        const auto& grid = *wind.grid;
        const size_t n = size_t(grid.cells);
        wind.topography.elevation.assign(n, 100.0f);
        wind.crust.felsic.assign(n, 0.0);
        wind.crust.basalt.assign(n, 0.0);
        wind.crust.sediment.assign(n, 0.0);
        wind.crust.basaltSediment.assign(n, 0.0);
        wind.climate.temperature.assign(n, 293.15f);
        wind.climate.precipitation.assign(n, 0.0f);
        wind.lid.solidLid.assign(n, 60'000.0f);
        wind.crust.magmaShare.assign(n, 0.0f);
        wind.ocean.oceanWet.assign(n, 0);
        wind.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        wind.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        wind.climate.surfaceKelvin = 293.15;
        wind.mantle.omega = 7.292115e-5;
        wind.state.surfacePressurePa = 101325.0;
        wind.state.co2Bar = 0.0004;
        wind.state.oxygenBar = 0.21;
        wind.state.landFlora = 0.0;
        wind.hydrology.landformExchange.resize(n);
        // Seed a band of equatorial cells so cells both donate and receive in the same step.
        for (size_t i = 0; i < n; ++i) {
            if (std::abs(grid.centre[i].z) < 0.25) {
                wind.crust.sediment[i] = 2.5 * grid.area[i];
                wind.crust.basaltSediment[i] = 1.25 * grid.area[i];
            }
        }
        const auto beforeSed = wind.crust.sediment;
        const auto beforeBasSed = wind.crust.basaltSediment;

        const auto step = planet::transportPlanetSand(wind, 1.0e4, true, &workers, wind.hydrology.landformExchange);
        require(step.moved, "aeolian fixture transports equatorial sand");

        double remF = 0.0, remB = 0.0, depF = 0.0, depB = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const auto& ex = wind.hydrology.landformExchange[i];
            require(ex.removedM3[0] == 0.0 && ex.removedM3[1] == 0.0,
                    "aeolian saltation does not debit bedrock exchange");
            require(closeRel(wind.crust.sediment[i] - beforeSed[i], ex.depositedM3[0] - ex.removedM3[2]),
                    "aeolian exchange matches per-cell felsic sediment change to < 1e-12");
            require(closeRel(wind.crust.basaltSediment[i] - beforeBasSed[i], ex.depositedM3[1] - ex.removedM3[3]),
                    "aeolian exchange matches per-cell basaltic sediment change to < 1e-12");
            remF += ex.removedM3[2];
            remB += ex.removedM3[3];
            depF += ex.depositedM3[0];
            depB += ex.depositedM3[1];
        }
        require(remF > 0.0 && remB > 0.0 && closeRel(remF, depF) && closeRel(remB, depB),
                "aeolian exchange conserves global felsic and basaltic sand volume to < 1e-12");
    }
}

// Acceptance #3: Multi-tributary incision within one L5 cell without artificial raised
// bank shoulders, plus relaxed gorge incision (> 24% margin) and local non-flattening reconciliation.
void checkMultiTributaryAndGorgeIncision(core::Workers& workers) {
    // 3a. ChannelProfile has zero positive raised shoulders outside the incised trough.
    constexpr double Frac = 0.18;
    constexpr int GridN = 64;
    double integral = 0.0;
    for (int i = 0; i < GridN; ++i) {
        for (int j = 0; j < GridN - i; ++j) {
            const auto checkPt = [&](double a, double b) {
                const double c = 1.0 - a - b;
                const auto sample = sampleChannelProfile({a, b, c}, Frac);
                require(sample.value <= 0.0, "channel profile has no positive raised bank shoulder");
                if (c >= Frac) {
                    require(sample.value == 0.0 && sample.gradient[0] == 0.0 &&
                            sample.gradient[1] == 0.0 && sample.gradient[2] == 0.0,
                            "undisturbed interfluve outside channel rim has zero shoulder and zero gradient");
                }
                integral += sample.value;
            };
            checkPt((double(i) + 1.0 / 3.0) / GridN, (double(j) + 1.0 / 3.0) / GridN);
            if (i + j + 1 < GridN)
                checkPt((double(i) + 2.0 / 3.0) / GridN, (double(j) + 2.0 / 3.0) / GridN);
        }
    }
    const double expectedCut = -channelCutShare(Frac);
    require(std::abs(integral / double(GridN * GridN) - expectedCut) < 2.0e-3,
            "incised channel profile integrates cleanly to -channelCutShare(f)");

    // 3b. Multiple distinct tributaries incise inside a single coarse cell with exact volume debit
    // and zero raised bank shoulders above the undisturbed interfluve.
    {
        auto world = slopedDrainage();
        const auto& grid = *world.grid;
        auto bed = std::make_shared<Landform>();
        bed->grid = grid::makeDetailGrid(world.grid);
        bed->relief.assign(bed->grid->centre.size(), LandformLayers{});
        bed->active.assign(size_t(grid.cells), 0);
        world.landform = bed;

        const auto columns = readRiverTerrain(planet::planetLandformColumnContext(world), &workers);
        const auto flow = routeLandformChannels(*bed->grid, columns, bed->relief, &workers);
        std::vector<tectonics::SurfaceExchange> paid(size_t(grid.cells));
        double budget = 0.0;
        for (size_t i = 0; i < paid.size(); ++i) {
            if (!world.ocean.oceanWet[i]) {
                paid[i].removedM3[1] = 5.0e12;
                budget += paid[i].removedM3[1];
            }
        }
        auto shapes = evolveChannels(planet::planetChannelEvolutionContext(world), *bed, nullptr, paid, &flow, 0.0);
        require(shapes && !shapes->cuts.empty(), "accepted basalt erosion incises channels");
        indexChannels(grid, *shapes);

        std::vector<int> cutsPerOwner(size_t(grid.cells), 0);
        double geometry = 0.0;
        for (const auto& reach : shapes->cuts) {
            const int32_t owner = grid::locateCellUnit(grid, normalized(reach.rim[0] + reach.rim[1]));
            ++cutsPerOwner[size_t(owner)];
            for (int side = 0; side < 2; ++side) {
                geometry += reach.depthM[1] * channelCutShare(reach.fraction[size_t(side)]) *
                            geometry::PlanetRadius * geometry::PlanetRadius *
                            geometry::sphericalExcess(reach.rim[0], reach.rim[1], reach.rim[size_t(2 + side)]);
            }
        }
        const int maxPerOwner = *std::max_element(cutsPerOwner.begin(), cutsPerOwner.end());
        require(maxPerOwner >= 2, "at least two distinct tributaries incise inside a single coarse cell");

        double remaining = 0.0;
        for (const auto& cell : paid) remaining += cell.removedM3[1];
        const double used = budget - remaining;
        require(used > 0.0 && closeRel(geometry, used, 1.0e-12),
                "multi-tributary incision debits exact cut volume from L5 exchange (< 1e-12)");

        // Sample the outer interfluve on every bank triangle of every channel: never raised above bare bed!
        auto withChannels = world;
        auto withBed = std::make_shared<Landform>(*bed);
        withBed->channels = shapes;
        withChannels.landform = withBed;
        for (const auto& reach : shapes->cuts) {
            for (int side = 0; side < 2; ++side) {
                const double cWeight = std::midpoint(reach.fraction[size_t(side)], 1.0);
                const double endWeight = 0.5 * (1.0 - cWeight);
                const geometry::Vec3 interfluve = normalized(reach.rim[0] * endWeight + reach.rim[1] * endWeight +
                                                   reach.rim[size_t(2 + side)] * cWeight);
                const auto bareCol = terrain::sampleTerrain(planet::planetTerrainContext(world), interfluve);
                const auto cutCol = terrain::sampleTerrain(planet::planetTerrainContext(withChannels), interfluve);
                require(cutCol.ground <= bareCol.ground + 1.0e-9,
                        "multi-tributary incision creates zero raised shoulders above undisturbed interfluve");
            }
        }
    }

    // 3c. Deep gorge incision exceeds the old 0.24 base-level cap and local reconciliation
    // trims an over-cut vertex without flattening adjacent interfluves, while conserving volume.
    {
        auto gorge = slopedDrainage();
        const auto& grid = *gorge.grid;
        // Shape a V-valley draining toward -x so runoff concentrates strongly along u.z ~ 0,
        // and enable finite sea-level base-level margin (oceanMask = 1) on dry cells.
        gorge.ocean.seaLevel = -1000.0;
        gorge.ocean.surfaceWater = 0.0;
        gorge.ocean.oceanWet.assign(size_t(grid.cells), 0);
        gorge.ocean.oceanMask.assign(size_t(grid.cells), 1.0f);
        for (int i = 0; i < grid.cells; ++i) {
            const geometry::Vec3 u = grid.centre[size_t(i)];
            gorge.topography.elevation[size_t(i)] = float(2500.0 * u.x + 2200.0 * std::abs(u.z));
            gorge.crust.felsic[size_t(i)] = 8000.0 * grid.area[size_t(i)];
            gorge.crust.sediment[size_t(i)] = 0.0;
            gorge.crust.basaltSediment[size_t(i)] = 0.0;
            if (gorge.topography.elevation[size_t(i)] < gorge.ocean.seaLevel) {
                gorge.ocean.oceanWet[size_t(i)] = 1;
                gorge.ocean.surfaceWater += (gorge.ocean.seaLevel - gorge.topography.elevation[size_t(i)]) * grid.area[size_t(i)];
            }
        }
        int target = -1;
        float lowestDryElev = std::numeric_limits<float>::infinity();
        for (int i = 0; i < grid.cells; ++i) {
            if (gorge.ocean.oceanWet[size_t(i)] || std::abs(grid.centre[size_t(i)].z) > 0.25) continue;
            bool allDry = true;
            for (int k = 0; k < grid.degree[size_t(i)]; ++k)
                if (gorge.ocean.oceanWet[size_t(grid.neighbors[size_t(i)][k])]) allDry = false;
            if (allDry && gorge.topography.elevation[size_t(i)] < lowestDryElev) {
                lowestDryElev = gorge.topography.elevation[size_t(i)];
                target = i;
            }
        }
        require(target >= 0, "gorge fixture finds a dry V-valley axis coarse cell");
        const double approxMargin = double(gorge.topography.elevation[size_t(target)]) - gorge.ocean.seaLevel;
        gorge.hydrology.landformExchange[size_t(target)].removedM3[0] = 3.0 * approxMargin * grid.area[size_t(target)];
        [&]() { auto _c = planet::planetAdvanceLandformContext(gorge); return advanceLandform(_c, &workers, 1.0e6); }();
        require(gorge.landform && gorge.landform->active[size_t(target)], "gorge erosion produces active fine relief");
        const auto& detail = *gorge.landform->grid;
        double deepestCut = 0.0;
        double deepestMargin = 0.0;
        int deepestVertex = -1;
        for (int k = detail.ownerOffsets[size_t(target)]; k < detail.ownerOffsets[size_t(target + 1)]; ++k) {
            const int v = detail.ownedVertices[size_t(k)];
            const double cut = -double(gorge.landform->relief[size_t(v)][0]);
            if (cut > deepestCut) {
                deepestCut = cut;
                deepestVertex = v;
                const auto anchor = grid::detailAnchorAt(detail, v);
                deepestMargin = grid::sampleField(gorge.topography.elevation, anchor) - gorge.ocean.seaLevel;
            }
        }
        require(deepestVertex >= 0 && deepestCut > 0.50 * deepestMargin && deepestCut <= deepestMargin,
                "single-layer gorge incises well beyond the old 0.24 * margin cap while staying above sea level");
        checkLayerVolumes(*gorge.landform);

        // Raise seaLevel while keeping all coarse 1-ring neighbors above seaLevel so ONLY
        // the deepest gorge vertices violate their new dryOrWetMargin; verify reconcileLandform
        // trims them locally without flattening adjacent interfluves.
        auto rec = gorge;
        auto pre = std::make_shared<Landform>(*gorge.landform);
        const double priorDeepest = -double(pre->relief[size_t(deepestVertex)][0]);
        const double deepestGround = grid::sampleField(rec.topography.elevation, grid::detailAnchorAt(detail, deepestVertex));
        double minRingElev = double(rec.topography.elevation[size_t(target)]);
        for (int k = 0; k < grid.degree[size_t(target)]; ++k)
            minRingElev = std::min(minRingElev, double(rec.topography.elevation[size_t(grid.neighbors[size_t(target)][k])]));
        const double newSeaLevel = std::midpoint(rec.ocean.seaLevel, minRingElev);
        require(newSeaLevel > deepestGround - priorDeepest && newSeaLevel < minRingElev,
                "raised sea level clips the deepest gorge vertex while keeping the 1-ring dry");
        rec.ocean.seaLevel = newSeaLevel;
        for (int i = 0; i < grid.cells; ++i) {
            if (rec.ocean.oceanWet[size_t(i)] && double(rec.topography.elevation[size_t(i)]) >= rec.ocean.seaLevel)
                rec.topography.elevation[size_t(i)] = float(rec.ocean.seaLevel - 100.0);
        }
        double maxBeforePos = 0.0;
        for (int k = detail.ownerOffsets[size_t(target)]; k < detail.ownerOffsets[size_t(target + 1)]; ++k) {
            const int v = detail.ownedVertices[size_t(k)];
            maxBeforePos = std::max(maxBeforePos, double(pre->relief[size_t(v)][0]));
        }
        rec.landform = pre;
        [&]() { auto _c = planet::planetAdvanceLandformContext(rec); return advanceLandform(_c, &workers, 0.0, false); }();
        const double afterDeepest = -double(rec.landform->relief[size_t(deepestVertex)][0]);
        const double newMargin = deepestGround - newSeaLevel;
        double maxAfterPos = 0.0;
        for (int k = detail.ownerOffsets[size_t(target)]; k < detail.ownerOffsets[size_t(target + 1)]; ++k) {
            const int v = detail.ownedVertices[size_t(k)];
            maxAfterPos = std::max(maxAfterPos, double(rec.landform->relief[size_t(v)][0]));
        }
        require(afterDeepest < priorDeepest && afterDeepest <= newMargin + 1.0e-3 &&
                maxAfterPos > 0.5 * maxBeforePos,
                "reconcileLandform clamps only offending vertices without flattening adjacent interfluves");
        checkLayerVolumes(*rec.landform);
    }
}

// Acceptance #4 (#59 Item 2): Flooding an unchanged 100 m sediment column never alters
// subsurface voxel material/density (0 t/m² mass loss), and sampled compressed mafic crust
// base matches SphereColumnLoad mechanical crust base to 0 m.
void checkSubsurfaceLithologyAndMohoAlignment() {
    planet::Planet world;
    world.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(2));
    const auto& grid = *world.grid;
    const size_t n = size_t(grid.cells);
    world.time = 4.6e9;
    world.climate.surfaceKelvin = 288.0;
    world.state.mantlePotentialKelvin = 1600.0;
    world.state.surfaceThermalResponse = 0.0;
    world.state.surfacePressurePa = 101325.0;
    world.state.lithosphereM = 120'000.0;
    world.ocean.seaLevel = -500.0;
    world.ocean.surfaceWater = 1.0e18;
    world.topography.elevation.assign(n, 200.0f);
    world.crust.felsic.resize(n);
    world.crust.basalt.resize(n);
    world.crust.sediment.resize(n);
    world.crust.basaltSediment.assign(n, 0.0);
    world.lid.solidLid.assign(n, 120'000.0f);
    world.mantleTemp.assign(n, 0.0f);
    world.crust.magmaShare.assign(n, 0.0f);
    world.climate.temperature.assign(n, 288.0f);
    world.climate.precipitation.assign(n, 1.0f);
    world.crust.geotherm.assign(n, 0.02f);
    world.crust.digFloor.assign(n, 5000.0f);
    world.ocean.oceanWet.assign(n, 0);
    world.ocean.oceanMask.assign(n, 1.0f);
    world.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
    world.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
    world.crust.basement.assign(n, petrology::Basement::Craton);
    world.crust.alteredCrust.resize(n);

    // 100 m sediment column over thick continental crust (35 km felsic + 25 km compressed mafic lower crust).
    for (size_t i = 0; i < n; ++i) {
        const double area = grid.area[i];
        world.crust.sediment[i] = 100.0 * (petrology::SedimentDensity / petrology::FelsicDensity) * area;
        world.crust.felsic[i] = 35'000.0 * area;
        world.crust.basalt[i] = 25'000.0 * area;
        // Hydrate basalt above catalytic eclogitization threshold so P-T densification strongly compresses it.
        world.crust.alteredCrust[i].buriedWater = 0.01 * world.crust.basalt[i] * petrology::BasaltDensity / 1000.0;
    }

    const geometry::Vec3 u0 = grid.centre[0];
    const auto dryCol = terrain::sampleTerrain(planet::planetTerrainContext(world), u0);
    const material::Material drySurf = terrain::solidAt(dryCol, u0, dryCol.ground - 1.0);
    const material::Material dryDeep = terrain::solidAt(dryCol, u0, dryCol.ground - 50.0);
    const float dryDeepDensity = material::definitionOf(dryDeep).density;

    // Now flood the exact same unchanged rock/sediment column by raising sea level above ground.
    planet::Planet flooded = world;
    flooded.ocean.seaLevel = 500.0;
    std::fill(flooded.ocean.oceanWet.begin(), flooded.ocean.oceanWet.end(), uint8_t{1});
    const auto wetCol = terrain::sampleTerrain(planet::planetTerrainContext(flooded), u0);
    const material::Material wetSurf = terrain::solidAt(wetCol, u0, wetCol.ground - 1.0);
    const material::Material wetDeep = terrain::solidAt(wetCol, u0, wetCol.ground - 50.0);
    const float wetDeepDensity = material::definitionOf(wetDeep).density;
    require(terrain::marineSurface(dryCol) == ocean::DryWaterLevel && terrain::marineSurface(wetCol) != ocean::DryWaterLevel
                && drySurf == wetSurf && dryDeep == wetDeep && dryDeepDensity == wetDeepDensity,
            "flooding an unchanged 100 m sediment column leaves surface and 50 m subsurface material/density identical");

    // Verify compressed mafic crust base, compacted sediment cover, and Moho match ColumnLoad to 0 m (< 1e-6 m).
    const tectonics::ColumnLoad load = tectonics::columnLoadAt(planet::planetColumnLoadView(world), 0);
    require(load.basaltDensityKgM3 > petrology::BasaltDensity + 100.0,
            "deeply buried mafic lower crust compresses under P-T metamorphic densification");
    const double sampledBasaltBase = dryCol.geologicalLavaM + dryCol.cover + dryCol.felsicM + dryCol.basaltM;
    const double sampledCrustBase = sampledBasaltBase + dryCol.felsicIntrusionM
                                  + dryCol.maficIntrusionM + dryCol.residueM;
    require(std::abs(sampledBasaltBase - load.basaltBaseM) < 1.0e-6
                && std::abs(sampledCrustBase - load.crustM) < 1.0e-6,
            "Terrain sampled compacted cover, compressed mafic crust base, and Moho match ColumnLoad to 0 m");
    const material::Material aboveMoho = terrain::solidAt(dryCol, u0, dryCol.ground - (sampledCrustBase - 5.0));
    const material::Material belowMoho = terrain::solidAt(dryCol, u0, dryCol.ground - (sampledCrustBase + 5.0));
    require(aboveMoho == material::Material::Basalt && belowMoho == material::Material::Peridotite,
            "terrain::solidAt transitions from mafic lower crust to mantle Peridotite exactly at Moho");
}

} // namespace

void testSphereLandform() {
    auto regional = slopedDrainage();
    [&]() { auto _c = planet::planetHydrologyContext(regional); return erodeSurface(_c, regional.time, regional.hydrology.landformExchange); }();
    require(regional.ledger.eroded > 0.0 && regional.ledger.deposited > 0.0, "coarse river produces accepted cuts and deposits");

    auto one = regional;
    auto many = regional;
    core::Workers single(1), parallel(4);
    [&]() { auto _c = planet::planetAdvanceLandformContext(one); return advanceLandform(_c, &single, regional.time); }();
    [&]() { auto _c = planet::planetAdvanceLandformContext(many); return advanceLandform(_c, &parallel, regional.time); }();
    require(one.landform && many.landform, "accepted exchange commits a fine state");
    require(one.landform->relief == many.landform->relief && one.landform->active == many.landform->active,
            "fine routing and placement are identical with one and four workers");
    require(one.crust.felsic == regional.crust.felsic && one.crust.basalt == regional.crust.basalt && one.crust.sediment == regional.crust.sediment &&
            one.crust.basaltSediment == regional.crust.basaltSediment && one.topography.elevation == regional.topography.elevation,
            "detail represents the accepted exchange and leaves coarse material authority intact");
    const auto moved = checkLayerVolumes(*one.landform);
    require(std::all_of(moved.begin(), moved.end(), [](double amount) { return amount > 0.0; }),
            "a sloping solid world redistributes each constituent layer");
    checkTerrainSampling(regional, one);
    checkShoreline(parallel);

    const auto prior = one.landform;
    require(std::any_of(prior->relief.begin(), prior->relief.end(), [](const auto& h) { return h[0] != 0.0f; }),
            "the exhausted host has material history in the prior snapshot");
    one.ledger.interiorFelsic += std::accumulate(one.crust.felsic.begin(), one.crust.felsic.end(), 0.0);
    std::fill(one.crust.felsic.begin(), one.crust.felsic.end(), 0.0);
    constexpr double PendingYears = 1e6;
    one.time += PendingYears;
    [&]() { auto _c = planet::planetAdvanceLandformContext(one); return advanceLandform(_c, &parallel, PendingYears); }();
    require(one.landform->years == prior->years, "host exhaustion is settled inside a pending terrain interval");
    const auto postCols = readRiverTerrain(planet::planetLandformColumnContext(one), &parallel);
    std::vector<uint8_t> ownerCoastal(size_t(one.grid->cells), 0);
    for (size_t i = 0; i < postCols.size(); ++i)
        if (postCols[i].coastalMarine) ownerCoastal[size_t(one.landform->grid->anchors[i].owner)] = 1;
    const auto preCuts = prior->channels ? channelCutBulkByOwner(*one.grid, *prior->channels) : std::vector<std::array<double, 4>>{};
    const auto postCuts = one.landform->channels ? channelCutBulkByOwner(*one.grid, *one.landform->channels) : std::vector<std::array<double, 4>>{};
    for (size_t i = 0; i < prior->relief.size(); ++i) {
        const auto& before = prior->relief[i];
        const auto& after = one.landform->relief[i];
        require(after[0] == 0.0f, "a spent host clears its fine material offsets");
        // Interior owners keep untouched layers bit-exact (unless an active channel cut on that
        // layer changed depth after host exhaustion); coastal owners re-equilibrate V_water(H).
        const size_t owner = size_t(one.landform->grid->anchors[i].owner);
        if (!ownerCoastal[owner]) {
            for (size_t layer = 1; layer < after.size(); ++layer) {
                const double preC = preCuts.empty() ? 0.0 : preCuts[owner][layer];
                const double postC = postCuts.empty() ? 0.0 : postCuts[owner][layer];
                const float tol = (preC == postC)
                    ? (8.0f * std::numeric_limits<float>::epsilon() * std::abs(before[layer]))
                    : (1.0e-3f * std::abs(before[layer]) + 1.0e-4f);
                require(std::abs(before[layer] - after[layer]) <= tol,
                        "remaining fine material offsets survive pending settlement");
            }
        }
    }
    require(std::any_of(prior->relief.begin(), prior->relief.end(), [](const auto& h) { return h[0] != 0.0f; }),
            "pending settlement cannot mutate the published snapshot");
    checkLayerVolumes(*one.landform);
    // Verify strict locality: remote sediment exchange elsewhere on the planet must
    // not synthesize cosine/Gaussian relief on a converging cell with zero local exchange.
    {
        auto local = slopedDrainage();
        const int dryCell = [&] {
            for (int i = 0; i < local.grid->cells; ++i)
                if (!local.ocean.oceanWet[i]) return i;
            return 0;
        }();
        const int remoteCell = [&] {
            for (int i = local.grid->cells - 1; i >= 0; --i)
                if (!local.ocean.oceanWet[i] && i != dryCell) return i;
            return 1;
        }();
        local.lid.divergence.assign(local.grid->cells, 0.0f);
        local.lid.shearRate.assign(local.grid->cells, 0.0f);
        local.lid.divergence[size_t(dryCell)] = -5.0e-8f;
        local.hydrology.landformExchange[size_t(remoteCell)].depositedM3[0] = 1.0;
        [&]() { auto _c = planet::planetAdvanceLandformContext(local); return advanceLandform(_c, &parallel, local.time); }();
        require(local.landform && !local.landform->active[size_t(dryCell)],
                "remote sediment exchange does not synthesize tectonic relief on an untouched cell");
    }

    checkDrainageContinuity(single, parallel);
    checkCoastalAndAeolianExchange(parallel);
    checkMultiTributaryAndGorgeIncision(parallel);
    checkSubsurfaceLithologyAndMohoAlignment();

    std::puts("PASS [SphereLandform] material conservation, Priority-Flood continuity, coastal/aeolian exchange, multi-tributary incision, sampling, shoreline, worker determinism, spent host, subsurface lithology and Moho alignment");
}
