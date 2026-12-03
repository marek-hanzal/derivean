// Cohesive SphereLandform conservation, sampling, LOD fade and worker-determinism suite (283 lines).
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SphereDetailGrid.hpp"
#include "sphere/fn/SphereLandform.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "sphere/fn/SphereSurface.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <numeric>

using namespace derivean::sim;

namespace {

void require(bool pass, const char* message) {
    if (pass) return;
    std::fprintf(stderr, "SphereLandform FAILED: %s\n", message);
    std::exit(1);
}

SpherePlanet slopedDrainage() {
    SpherePlanet world;
    world.grid = std::make_shared<const IcoGrid>(makeIcoGrid(3));
    const auto& grid = *world.grid;
    world.time = 16e6;
    world.seaLevel = -1800.0;
    world.elevation.resize(grid.cells);
    world.felsic.resize(grid.cells);
    world.basalt.resize(grid.cells);
    world.sediment.resize(grid.cells);
    world.basaltSediment.resize(grid.cells);
    world.macroGrad.resize(grid.cells);
    world.oceanWet.resize(grid.cells);
    world.oceanMask.resize(grid.cells);
    world.basement.resize(grid.cells);
    world.magmaShare.resize(grid.cells);
    world.temperature.assign(grid.cells, 293.15f);
    world.precipitation.assign(grid.cells, 2.3f);
    world.geotherm.assign(grid.cells, 0.04f);
    world.digFloor.assign(grid.cells, 4000.0f);
    world.landformExchange.resize(grid.cells);
    const Vec3 height{4200.0, 0.0, 900.0};
    for (int i = 0; i < grid.cells; ++i) {
        const Vec3 u = grid.centre[i];
        const double area = grid.area[i];
        world.elevation[i] = float(dot(u, height));
        world.macroGrad[i] = (height - u * dot(u, height)) * (1.0 / PlanetRadius);
        world.felsic[i] = u.z > 0.0 ? area * 8000.0 : 0.0;
        world.basalt[i] = area * 9000.0;
        world.sediment[i] = area * 4.0;
        world.basaltSediment[i] = area * 3.0;
        world.basement[i] = u.z > 0.0 ? Basement::Craton : Basement::Oceanic;
        if (world.elevation[i] < world.seaLevel) {
            world.oceanWet[i] = 1;
            world.oceanMask[i] = 1.0f;
            world.surfaceWater += (world.seaLevel - world.elevation[i]) * area;
        }
    }
    return world;
}

std::array<double, 4> checkLayerVolumes(const SphereLandform& landform) {
    const auto& grid = *landform.grid;
    const double tolerance = 8.0 * std::numeric_limits<float>::epsilon();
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
            require(std::abs(net[layer]) <= tolerance * moved[layer], "each owner's layer retains its regional volume");
            totalMoved[layer] += moved[layer];
        }
    }
    return totalMoved;
}

Vec3 directionAt(const std::vector<Vec3>& positions, const TriangleSample& sample) {
    return normalized(positions[sample.v[0]] * sample.w[0] + positions[sample.v[1]] * sample.w[1] +
                      positions[sample.v[2]] * sample.w[2]);
}

void checkTerrainSampling(const SpherePlanet& regional, const SpherePlanet& detailed) {
    const auto& fine = *detailed.landform->grid;
    int best = -1;
    double largest = 0.0;
    for (int i = 0; i < int(fine.centre.size()); ++i) {
        const auto& layers = detailed.landform->relief[i];
        const double height = std::abs(std::accumulate(layers.begin(), layers.end(), 0.0));
        if (height <= largest) continue;
        const auto col = sampleSphereTerrain(regional, fine.centre[i]);
        if (sphereWaterSurface(col) > col.ground) continue;
        best = i;
        largest = height;
    }
    require(best >= 0 && largest > 0.01, "actual river exchange creates measurable dry relief");

    const Vec3 u = fine.centre[best];
    const auto anchor = sphereDetailAnchorAt(fine, best);
    const auto coarse = locateTriangle(*regional.grid, u);
    const auto local = locateSphereDetailTriangle(fine, coarse);
    require(length(u - directionAt(regional.grid->centre, anchor)) < 1e-12 &&
            length(u - directionAt(fine.centre, local)) < 1e-12,
            "the owning coarse face and nested fine triangles locate the same ECEF point");
    const auto original = sampleSphereTerrain(regional, u);
    const auto refined = sampleSphereTerrain(detailed, u);
    const auto layers = detailed.landform->relief[best];
    constexpr double ToleranceM = 1e-5;
    require(std::abs((refined.felsicM - original.felsicM) - layers[0]) < ToleranceM &&
            std::abs((refined.basaltM - original.basaltM) - layers[1]) < ToleranceM &&
            std::abs((refined.cover - original.cover) - (layers[2] + layers[3])) < ToleranceM &&
            std::abs((refined.ground - original.ground) - std::accumulate(layers.begin(), layers.end(), 0.0)) < ToleranceM,
            "the queried bed and constituent layers use the stored refinement");
    const double contact = std::midpoint(original.ground, refined.ground);
    require((sphereSolidAt(regional, original, u, contact) == Material::Air) !=
            (sphereSolidAt(detailed, refined, u, contact) == Material::Air), "solid material follows the refined surface");

    const auto horizon = sampleSphereTerrain(detailed, u, nullptr, 0.5 * fine.meanSpacing);
    const auto midLod = sampleSphereTerrain(detailed, u, nullptr, 0.75 * fine.meanSpacing);
    const auto globeLod = sampleSphereTerrain(detailed, u, nullptr, 2.0 * fine.meanSpacing);
    const auto coarseLod = sampleSphereTerrain(detailed, u, nullptr, regional.grid->meanSpacing);
    const double fullDelta = refined.ground - original.ground;
    const double midDelta = midLod.ground - original.ground;
    require(horizon.ground == refined.ground && horizon.cover == refined.cover &&
            std::abs(midDelta - 0.5 * fullDelta) < 1e-4 * std::max(1.0, std::abs(fullDelta)) &&
            globeLod.ground == original.ground && globeLod.cover == original.cover &&
            coarseLod.ground == original.ground && coarseLod.cover == original.cover &&
            coarseLod.felsicM == original.felsicM && coarseLod.basaltM == original.basaltM,
            "fine footprints share the same material surface, Nyquist window fades cleanly over [0.5, 1.0] spacing, and coarse globe footprints avoid sub-Nyquist aliasing");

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
        const Vec3 p{detailedMesh.positions[i * 3 + 0], detailedMesh.positions[i * 3 + 1], detailedMesh.positions[i * 3 + 2]};
        const double d = dot(p, u);
        if (d > bestDot) { bestDot = d; matchIdx = i; }
    }
    const double globeDelta = double(detailedMesh.elevations[matchIdx]) - double(regionalMesh.elevations[matchIdx]);
    require(bestDot > 1.0 - 1.0e-6 &&
            std::abs(globeDelta - fullDelta) <= 1.0e-3 * std::max(1.0, std::abs(fullDelta)) &&
            previewDet.elevations == previewReg.elevations,
            "2x-subdivided globe mesh surfaces SphereLandform relief while unsubdivided preview avoids aliasing");
}

void checkShoreline(Workers& workers) {
    auto regional = slopedDrainage();
    const auto& grid = *regional.grid;
    const auto mixed = std::find_if(grid.triangles.begin(), grid.triangles.end(), [&](const IcoTriangle& face) {
        return std::count_if(face.v.begin(), face.v.end(), [&](int i) { return regional.oceanWet[i]; }) == 1;
    });
    require(mixed != grid.triangles.end(), "the coastal fixture has one wet corner and two dry corners");
    constexpr double WetDepthM = 100.0, DryRiseM = 1000.0;
    for (int i : mixed->v) {
        const float elevation = float(regional.seaLevel + (regional.oceanWet[i] ? -WetDepthM : DryRiseM));
        if (regional.oceanWet[i]) regional.surfaceWater += grid.area[i] * (regional.elevation[i] - elevation);
        regional.elevation[i] = elevation;
    }

    erodeSphereSurface(regional, regional.time, regional.landformExchange);
    auto detailed = regional;
    advanceSphereLandform(detailed, &workers, regional.time);
    require(detailed.landform && std::any_of(mixed->v.begin(), mixed->v.end(), [&](int i) {
        return !regional.oceanWet[i] && detailed.landform->active[i];
    }), "accepted transfer creates fine relief in the dry part of a coastal column");

    const auto checkPoint = [&](Vec3 u) {
        const auto bed = sampleSphereTerrain(regional, u);
        const auto fineBed = sampleSphereTerrain(detailed, u);
        require(fineBed.ground == bed.ground && fineBed.cover == bed.cover &&
                fineBed.felsicM == bed.felsicM && fineBed.basaltM == bed.basaltM,
                "both sides of a mixed coarse shoreline retain the regional material surface");
        return sphereWaterSurface(fineBed) > fineBed.ground;
    };
    for (const double wetWeight : {0.80, 0.98}) {
        TriangleSample across{mixed->v, {}};
        for (size_t k = 0; k < across.v.size(); ++k)
            across.w[k] = regional.oceanWet[across.v[k]] ? wetWeight : 0.5 * (1.0 - wetWeight);
        const bool submerged = std::lerp(DryRiseM, -WetDepthM, wetWeight) < 0.0;
        require(checkPoint(directionAt(grid.centre, across)) == submerged,
                "local sampling crosses the actual water contact within one coarse triangle");
    }
    // The centers also see fine vertices on shared edges whose first coarse face can be dry.
    const auto& fine = *detailed.landform->grid;
    for (int coarse = 0; coarse < int(grid.triangles.size()); ++coarse) {
        const auto& corners = grid.triangles[coarse].v;
        const auto wet = std::count_if(corners.begin(), corners.end(), [&](int i) { return regional.oceanWet[i]; });
        if (wet == 0 || wet == 3) continue;
        const int first = 16 * coarse;
        for (int face = first; face < first + 16; ++face)
            checkPoint(directionAt(fine.centre, {sphereDetailFaceAt(fine, face), {1.0, 1.0, 1.0}}));
    }
}

} // namespace

void testSphereLandform() {
    auto regional = slopedDrainage();
    erodeSphereSurface(regional, regional.time, regional.landformExchange);
    require(regional.ledger.eroded > 0.0 && regional.ledger.deposited > 0.0, "coarse river produces accepted cuts and deposits");

    auto one = regional;
    auto many = regional;
    Workers single(1), parallel(4);
    advanceSphereLandform(one, &single, regional.time);
    advanceSphereLandform(many, &parallel, regional.time);
    require(one.landform && many.landform, "accepted exchange commits a fine state");
    require(one.landform->relief == many.landform->relief && one.landform->active == many.landform->active,
            "fine routing and placement are identical with one and four workers");
    require(one.felsic == regional.felsic && one.basalt == regional.basalt && one.sediment == regional.sediment &&
            one.basaltSediment == regional.basaltSediment && one.elevation == regional.elevation,
            "detail represents the accepted exchange and leaves coarse material authority intact");
    const auto moved = checkLayerVolumes(*one.landform);
    require(std::all_of(moved.begin(), moved.end(), [](double amount) { return amount > 0.0; }),
            "a sloping solid world redistributes each constituent layer");
    checkTerrainSampling(regional, one);
    checkShoreline(parallel);

    const auto prior = one.landform;
    require(std::any_of(prior->relief.begin(), prior->relief.end(), [](const auto& h) { return h[0] != 0.0f; }),
            "the exhausted host has material history in the prior snapshot");
    one.ledger.interiorFelsic += std::accumulate(one.felsic.begin(), one.felsic.end(), 0.0);
    std::fill(one.felsic.begin(), one.felsic.end(), 0.0);
    constexpr double PendingYears = 1e6;
    one.time += PendingYears;
    advanceSphereLandform(one, &parallel, PendingYears);
    require(one.landform->years == prior->years, "host exhaustion is settled inside a pending terrain interval");
    for (size_t i = 0; i < prior->relief.size(); ++i) {
        const auto& before = prior->relief[i];
        const auto& after = one.landform->relief[i];
        require(after[0] == 0.0f, "a spent host clears its fine material offsets");
        for (size_t layer = 1; layer < after.size(); ++layer)
            require(std::abs(before[layer] - after[layer]) <= 8.0f * std::numeric_limits<float>::epsilon() * std::abs(before[layer]),
                    "remaining fine material offsets survive pending settlement");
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
                if (!local.oceanWet[i]) return i;
            return 0;
        }();
        const int remoteCell = [&] {
            for (int i = local.grid->cells - 1; i >= 0; --i)
                if (!local.oceanWet[i] && i != dryCell) return i;
            return 1;
        }();
        local.divergence.assign(local.grid->cells, 0.0f);
        local.shearRate.assign(local.grid->cells, 0.0f);
        local.divergence[size_t(dryCell)] = -5.0e-8f;
        local.landformExchange[size_t(remoteCell)].depositedM3[0] = 1.0;
        advanceSphereLandform(local, &parallel, local.time);
        require(local.landform && !local.landform->active[size_t(dryCell)],
                "remote sediment exchange does not synthesize tectonic relief on an untouched cell");
    }

    std::puts("PASS [SphereLandform] material conservation, sampling, shoreline, worker determinism and spent host");
}
