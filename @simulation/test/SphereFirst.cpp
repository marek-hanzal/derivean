// Cohesive end-to-end verification suite for the sphere-first planetary simulation (~695 lines):
// checks Hadean magma ocean, 4.6 Ga continent/ocean hypsometry, finite mass conservation (<1e-12),
// C⁰ terrain continuity, analytic noise derivatives, and T42 spectral atmosphere dynamics.
#include "core/fn/Hash.hpp"
#include "core/fn/Noise.hpp"
#include "core/service/Workers.hpp"
#include "astronomy/fn/Place.hpp"
#include "astronomy/fn/Sky.hpp"
#include "astronomy/fn/Tide.hpp"
#include "water/fn/Waves.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "sphere/fn/GeoEvents.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "sphere/fn/SpectralBasis.hpp"
#include "sphere/fn/SpherePlanet.hpp"
#include "sphere/fn/SphereOcean.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "sphere/fn/MagmaComposition.hpp"
#include "sphere/fn/MeltHeat.hpp"
#include "sphere/fn/PlanetEvolution.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "sphere/fn/SphereTectonics.hpp"
#include "sphere/fn/StormSystems.hpp"
#include "sphere/fn/TangentAnchor.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numbers>

using namespace derivean::sim;

namespace {

void expect(bool ok, const char* msg, double a = 0, double b = 0, double c = 0) {
    if (ok) return;
    std::fprintf(stderr, "SphereFirst FAILED: %s (%.6g, %.6g, %.6g)\n", msg, a, b, c);
    std::exit(1);
}

void checkIcoGrid() {
    for (int level : {0, 2, 4, 5}) {
        const IcoGrid grid = makeIcoGrid(level);
        const int32_t expectedCells = 10 * (1 << (2 * level)) + 2;
        expect(grid.cells == expectedCells, "ico cell count matches 10*4^L+2", level, grid.cells, expectedCells);
        expect(int(grid.edges.size()) == 30 * (1 << (2 * level)), "ico edge count", level);
        expect(int(grid.triangles.size()) == 20 * (1 << (2 * level)), "ico triangle count", level);

        int pentagons = 0;
        double totalArea = 0;
        for (int32_t i = 0; i < grid.cells; ++i) {
            expect(grid.degree[size_t(i)] == 5 || grid.degree[size_t(i)] == 6, "degree 5 or 6", i);
            pentagons += grid.degree[size_t(i)] == 5;
            expect(grid.area[size_t(i)] > 0, "positive Voronoi area", i);
            totalArea += grid.area[size_t(i)];
        }
        expect(pentagons == 12, "exactly 12 pentagons", pentagons);
        const double sphereArea = 4.0 * std::numbers::pi * PlanetRadius * PlanetRadius;
        expect(std::abs(totalArea - sphereArea) / sphereArea < 1e-10, "Voronoi areas sum to 4piR^2", totalArea / sphereArea);

        // Strict orthogonality: dual Voronoi edge (triB - triA) is perpendicular to primal chord (right - left).
        double maxOrtho = 0;
        for (const IcoEdge& e : grid.edges) {
            const Vec3 primal = normalized(grid.centre[size_t(e.right)] - grid.centre[size_t(e.left)]);
            const Vec3 dual = normalized(grid.triangles[size_t(e.triB)].circumcentre - grid.triangles[size_t(e.triA)].circumcentre);
            maxOrtho = std::max(maxOrtho, std::abs(dot(primal, dual)));
            expect(e.weight > 0, "positive edge conductance");
        }
        expect(maxOrtho < 1e-12, "primal and dual edges strictly orthogonal", maxOrtho);
    }

    // locateCell & locateTriangle exactness on 500 pseudo-random directions on S² at level 4 (2,562 cells).
    const IcoGrid grid = makeIcoGrid(4);
    for (int s = 0; s < 500; ++s) {
        const double z = 2.0 * unit(hash(0x1234ULL, s, 1)) - 1.0;
        const double phi = 2.0 * std::numbers::pi * unit(hash(0x1234ULL, s, 2));
        const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
        const Vec3 dir{r * std::cos(phi), r * std::sin(phi), z};
        const int32_t got = locateCell(grid, dir);
        int32_t brute = 0;
        double best = dot(dir, grid.centre[0]);
        for (int32_t i = 1; i < grid.cells; ++i) {
            const double d = dot(dir, grid.centre[size_t(i)]);
            if (d > best) best = d, brute = i;
        }
        expect(got == brute, "locateCell matches global argmax", s, got, brute);

        const TriangleSample tri = locateTriangle(grid, dir, got);
        const double wSum = tri.w[0] + tri.w[1] + tri.w[2];
        expect(std::abs(wSum - 1.0) < 1e-12, "barycentric sum = 1", wSum);
        expect(tri.w[0] >= 0 && tri.w[1] >= 0 && tri.w[2] >= 0, "barycentric non-negative");
        const Vec3 recon = normalized(grid.centre[size_t(tri.v[0])] * tri.w[0] +
                                      grid.centre[size_t(tri.v[1])] * tri.w[1] +
                                      grid.centre[size_t(tri.v[2])] * tri.w[2]);
        expect(length(recon - dir) < 1e-10, "triangle barycentric reconstruction exact", length(recon - dir));
    }
}

void checkSpectralBasis() {
    const SpectralBasis b = makeSpectralBasis(21);
    double wSum = 0;
    for (double w : b.weight) wSum += w;
    expect(std::abs(wSum - 2.0) < 1e-13, "Gauss-Legendre weights sum to 2", wSum);

    // Round-trip test for a combination of spherical harmonics up to degree 15.
    std::vector<double> specRe(size_t(b.modes), 0.0), specIm(size_t(b.modes), 0.0);
    specRe[size_t(spectralMode(21, 0, 0))] = 1.5;
    specRe[size_t(spectralMode(21, 1, 0))] = -2.0;
    specRe[size_t(spectralMode(21, 4, 2))] = 0.7;
    specIm[size_t(spectralMode(21, 4, 2))] = -0.35;
    specRe[size_t(spectralMode(21, 15, 7))] = 0.12;
    specIm[size_t(spectralMode(21, 15, 7))] = 0.28;

    std::vector<double> grid, backRe, backIm;
    toGrid(b, specRe, specIm, grid);
    toSpectral(b, grid, backRe, backIm);
    double maxErr = 0;
    for (int k = 0; k < b.modes; ++k) {
        maxErr = std::max(maxErr, std::abs(specRe[size_t(k)] - backRe[size_t(k)]));
        maxErr = std::max(maxErr, std::abs(specIm[size_t(k)] - backIm[size_t(k)]));
    }
    expect(maxErr < 1e-12, "spectral round-trip exact to 1e-12", maxErr);

    // Analytic curl check: ψ = -√3 * sin(lat) (mode l=1, m=0 with coeff -1.0) → u = +√3/R * cos(lat), v = 0.
    std::vector<double> psiRe(size_t(b.modes), 0.0), psiIm(size_t(b.modes), 0.0);
    psiRe[size_t(spectralMode(21, 1, 0))] = -1.0 * PlanetRadius;   // scale by R so u = √3 * cos(lat)
    std::vector<double> u, v;
    windFromStream(b, psiRe, psiIm, u, v);
    double maxWindErr = 0;
    for (int j = 0; j < b.nLat; ++j) {
        const double wantU = std::sqrt(3.0) * b.cosLat[size_t(j)];
        for (int i = 0; i < b.nLon; ++i) {
            const size_t idx = size_t(j) * size_t(b.nLon) + size_t(i);
            maxWindErr = std::max(maxWindErr, std::abs(u[idx] - wantU));
            maxWindErr = std::max(maxWindErr, std::abs(v[idx]));
        }
    }
    expect(maxWindErr < 1e-12, "exact spectral curl wind for Y_10", maxWindErr);
}

void checkWeatherSteps(const SphereWorld& world) {
    const auto sameWeather = [](const SpectralAir& a, const SpectralAir& b) {
        return a.timeSeconds == b.timeSeconds && a.temperature == b.temperature && a.cloudCover == b.cloudCover
            && a.moisture == b.moisture && a.precipitation == b.precipitation
            && a.eastWind == b.eastWind && a.northWind == b.northWind
            && a.lakeWaterKg == b.lakeWaterKg && a.stormRng == b.stormRng
            && a.waterLedger.oceanMassKg == b.waterLedger.oceanMassKg;
    };
    const double start = world.instant.seconds;
    const double airStart = world.air.timeSeconds;
    const double shortTarget = start + 4070.0;
    SphereWorld single = world;
    SphereWorld irregular = world;
    advanceSphereWorld(single, shortTarget);
    for (double elapsed : {43.0, 611.0, 1272.0, 1777.0, 2567.0, 3100.0, 4070.0})
        advanceSphereWorld(irregular, start + elapsed);
    expect(sameWeather(single.air, irregular.air), "irregular calendar updates give the same weather as a single jump");
    expect(single.air.timeSeconds == airStart + 3600.0 && single.instant.seconds == shortTarget,
           "weather keeps a partial interval on the calendar", shortTarget - single.air.timeSeconds);
    advanceSphereWorld(single, shortTarget);
    expect(sameWeather(single.air, irregular.air), "repeating the target cannot advance a partial weather interval");

    // A long jump leaves real work pending, and catching up consumes the same intervals as hourly updates.
    SphereWorld hourly = world;
    SphereWorld jumped = world;
    for (int h = 1; h <= 96; ++h) advanceSphereWorld(hourly, start + double(h) * 3600.0);
    const double target = start + 96.0 * 3600.0;
    advanceSphereWorld(jumped, target, 3);
    expect(jumped.air.timeSeconds == airStart + 3 * 900.0,
           "catch-up respects the per-call budget", jumped.air.timeSeconds - airStart);
    for (int i = 0; i < 64 && target - jumped.air.timeSeconds >= 900.0; ++i)
        advanceSphereWorld(jumped, target);
    expect(sameWeather(hourly.air, jumped.air) && target - jumped.air.timeSeconds < 900.0,
           "caught-up calendar jump matches hourly updates and retains only a partial interval", target - jumped.air.timeSeconds);
}

void checkSphereWorld() {
    const MeltHeat freshlyErupted{1450.0, 1450.0, 1450.0, 0.0};
    constexpr double solidus = 1250.0;
    const auto still = coolMelt(freshlyErupted, 2.0, solidus, {}, 120.0);
    const auto wetWind = coolMelt(freshlyErupted, 2.0, solidus, {.windMps = 12.0, .rainMps = 0.000008}, 120.0);
    const auto flooded = coolMelt(freshlyErupted, 2.0, solidus, {.waterDepthM = 3.0}, 120.0);
    const auto icy = coolMelt(freshlyErupted, 2.0, solidus, {.groundKelvin = 259.0, .iceDepthM = 0.35}, 120.0);
    expect(still.heat.surfaceKelvin < solidus && still.heat.coreKelvin > solidus &&
           still.heat.baseKelvin > still.heat.surfaceKelvin && still.groundHeatJm2 > 0.0,
           "a radiating crust freezes above the still-mobile core while the base conducts into solid ground", still.heat.surfaceKelvin);
    expect(wetWind.heat.surfaceKelvin < still.heat.surfaceKelvin && flooded.heat.baseKelvin < still.heat.baseKelvin,
           "weather cools the upper skin and immersion accelerates quenching beneath it", flooded.heat.baseKelvin);
    expect(icy.heat.baseKelvin < icy.heat.coreKelvin && icy.iceMeltM > 0.0 && icy.iceMeltM < 0.35 && icy.groundHeatJm2 == 0.0,
           "ice melts at the basal interface and still screens the rock while its finite thickness lasts", icy.iceMeltM);
    expect(std::abs(temperatureOfMelt(meltEnthalpy(1375.0, solidus), solidus) - 1375.0) < 1e-9 &&
           std::abs(meltCrustDepth(3600.0) - 2.0 * meltCrustDepth(900.0)) < 1e-12,
           "enthalpy inverts through the crystallization range and a conduction-limited crust grows with square root of age");

    // 1. Verify Year 0 smooth molten magma sphere (zero rigid mountains/canyons) & 5 Myr Hadean origin!
    const SpherePlanet yearZero = evolveSpherePlanet(42, 0.0, 4);
    double maxZeroSlope = 0.0;
    for (int i = 0; i < 64; ++i) {
        const Vec3 dir = yearZero.grid->centre[size_t(i * (yearZero.grid->cells / 64))];
        const SphereTerrainColumn col = sampleSphereTerrain(yearZero, dir);
        maxZeroSlope = std::max(maxZeroSlope, col.slope);
    }
    expect(maxZeroSlope < 0.02 && !yearZero.tectonics.nucleated && budgetError(yearZero) < 1e-12,
           "Year 0 liquid magma ocean is a smooth equipotential sphere without rigid mountains or canyons",
           maxZeroSlope, budgetError(yearZero));

    // Verify 100 Myr Hadean hot ocean world: no premature supercontinents, no polar sea ice, no land plants!
    const SpherePlanet earlyOcean = evolveSpherePlanet(42, 100.0e6, 4);
    double maxEarlyIce = 0.0, meanEarlySst = 0.0;
    int wetEarly = 0;
    for (size_t i = 0; i < earlyOcean.oceanWet.size(); ++i) {
        if (!earlyOcean.oceanWet[i]) continue;
        maxEarlyIce = std::max(maxEarlyIce, double(earlyOcean.seaIce[i]));
        meanEarlySst += double(earlyOcean.seaSurfaceTemp[i]);
        ++wetEarly;
    }
    if (wetEarly > 0) meanEarlySst /= double(wetEarly);
    expect(!earlyOcean.tectonics.nucleated && earlyOcean.surfaceWater > 0.0
               && maxEarlyIce == 0.0 && meanEarlySst > 300.0
               && earlyOcean.state.landFlora == 0.0 && earlyOcean.state.oxygenBar < 0.01
               && budgetError(earlyOcean) < 1e-12,
           "100 Myr Hadean ocean world is hot, ice-free, pre-tectonic, anoxic, and barren of land plants",
           meanEarlySst, earlyOcean.state.lithosphereM);

    // Verify stepPlanetaryState batching invariance across Hadean condensation (1 Myr vs 100 kyr steps).
    {
        SpherePlanet coarse = yearZero;
        SpherePlanet fine = yearZero;
        stepPlanetaryState(coarse, 100.0e6);
        for (int k = 0; k < 1000; ++k) {
            stepPlanetaryState(fine, 1.0e5);
            fine.time += 1.0e5;
        }
        const double tempDiff = std::abs(coarse.surfaceKelvin - fine.surfaceKelvin);
        const double co2Rel = std::abs(coarse.state.co2Bar - fine.state.co2Bar) / std::max(coarse.state.co2Bar, 1e-6);
        const double lidRel = std::abs(coarse.state.lithosphereM - fine.state.lithosphereM) / std::max(coarse.state.lithosphereM, 1.0);
        expect(tempDiff < 2.5 && co2Rel < 0.05 && lidRel < 0.03,
               "stepPlanetaryState is step-size invariant across Hadean condensation and lithosphere growth",
               tempDiff, co2Rel, lidRel);
    }

    // Verify 1.5 Gyr Proterozoic world: thick lithosphere ignited tectonics, still anoxic & barren of land plants!
    const SpherePlanet protero = evolveSpherePlanet(42, 1.5e9, 4);
    expect(protero.tectonics.nucleated && protero.state.felsicMaturity > 0.5
               && protero.state.landFlora < 0.05 && budgetError(protero) < 1e-12,
           "1.5 Gyr world has active plate tectonics and continents while remaining barren of terrestrial flora",
           protero.state.oxygenBar, protero.state.landFlora);

    const SpherePlanet hadean = evolveSpherePlanet(42, 5.0e6, 5);
    expect(hadean.mantle.dayHours < 18.0, "early Hadean Earth spins faster than present (<18 h/day)", hadean.mantle.dayHours);
    expect(hadean.surfaceWater == 0.0, "early Hadean has no condensed liquid ocean yet", hadean.surfaceWater);
    double hadeanMaxCur = 0.0;
    for (const Vec3& v : hadean.oceanCurrent) hadeanMaxCur = std::max(hadeanMaxCur, length(v));
    expect(hadeanMaxCur == 0.0, "Hadean ocean-free planet has zero ocean currents", hadeanMaxCur);
    double meanMagma = 0;
    for (float m : hadean.magmaShare) meanMagma += m;
    meanMagma /= double(hadean.magmaShare.size());
    expect(meanMagma > 0.5, "early Hadean is a molten magma sphere", meanMagma);
    expect(hadean.primitiveSilicaMassFraction == seedPrimitiveSilica(42) &&
           hadean.primitiveSilicaMassFraction != seedPrimitiveSilica(43),
           "primordial composition is fixed by the world's seed", hadean.primitiveSilicaMassFraction);
    expect(primordialMeltSilica(hadean.primitiveSilicaMassFraction, 1.0) == hadean.primitiveSilicaMassFraction &&
           primordialMeltSilica(hadean.primitiveSilicaMassFraction, 0.5) > hadean.primitiveSilicaMassFraction,
           "full melting preserves the bulk composition while residual melt gains silica");
    const Vec3 primordialDirection = hadean.grid->centre.front();
    const auto primordial = sampleSphereTerrain(hadean, primordialDirection);
    const Material primordialSurface = sphereSolidAt(hadean, primordial, primordialDirection, primordial.ground - 0.1);
    const Material primordialDepth = sphereSolidAt(hadean, primordial, primordialDirection, primordial.ground - 6.0);
    expect(voxelLithology(primordialSurface) == voxelLithology(primordialDepth) && voxelIsMolten(primordialDepth),
           "quenched crust and connected molten rock below retain the same primordial lithology");
    expect(volcanicRock(chamberMeltSilica(0.45, 10'000.0, 0.0, 0.0, true)) == Material::Basalt &&
           volcanicRock(chamberMeltSilica(0.45, 10'000.0, 24'000.0, 0.0, true)) == Material::Andesite,
           "crustal melt mixed into mafic recharge shifts the extrusive product to andesite");
    expect(budgetError(hadean) < 1e-12, "Hadean mass budget closed", budgetError(hadean));

    // 2. Evolve continuously from molten Hadean (0 Ga) to present Earth (4.6 Ga) with ZERO Voronoi!
    const auto t0 = std::chrono::steady_clock::now();
    SphereWorld world = makeSphereWorld(42, 4.6e9, 5, 42);
    const double buildMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

    const double err = budgetError(world.planet);
    expect(err < 1e-12, "closed felsic/basalt/sediment finite mass budget holds", err);
    expect(world.planet.ledger.differentiated > 1e18, "continents emerged via hydrated subduction from 0 initial felsic", world.planet.ledger.differentiated);
    expect(world.planet.state.oxygenBar > 0.17 && world.planet.state.landFlora > 0.85
               && world.planet.surfaceKelvin > 282.0 && world.planet.surfaceKelvin < 296.0,
           "4.6 Gyr planet emerged into oxygenated temperate living Earth via coupled physical/chemical ODE",
           world.planet.state.oxygenBar, world.planet.surfaceKelvin);
    expect(world.planet.mantle.dayHours > 20.0 && world.planet.mantle.dayHours < 28.0, "tidal braking slowed Earth to ~24h/day", world.planet.mantle.dayHours);
    double meanSpeed = 0;
    for (const Vec3& v : world.planet.velocity) meanSpeed += length(v);
    meanSpeed /= double(world.planet.velocity.size());
    expect(meanSpeed > 0.005 && meanSpeed < 0.25, "emergent viscoplastic plate speeds are Earth-like (0.5..25 cm/yr)", meanSpeed * 100.0);

    // 3. Verify continuous physical laws keep running across multiple live geological steps without
    //    mutating immutable snapshots (value semantics) or draining continental felsic mass into sediment!
    const double origRot00 = world.planet.tectonics.blocks.empty() ? 1.0 : world.planet.tectonics.blocks[0].rot.r0.x;
    SpherePlanet liveCopy = world.planet;
    bool allStepped = true;
    for (int step = 0; step < 5; ++step) allStepped = allStepped && stepSpherePlanet(liveCopy, 40.0e6);
    const double postRot00 = world.planet.tectonics.blocks.empty() ? 1.0 : world.planet.tectonics.blocks[0].rot.r0.x;
    double liveLandArea = 0;
    for (int32_t c = 0; c < liveCopy.grid->cells; ++c) {
        if (double(liveCopy.elevation[size_t(c)]) >= liveCopy.seaLevel) liveLandArea += liveCopy.grid->area[size_t(c)];
    }
    const double liveLandShare = liveLandArea / (4.0 * std::numbers::pi * PlanetRadius * PlanetRadius);
    expect(allStepped && liveCopy.time > world.planet.time + 150.0e6 && budgetError(liveCopy) < 1e-12
               && liveLandShare > 0.15 && origRot00 == postRot00,
           "multi-step stepSpherePlanet preserves immutable copy isolation, closed budget and stable land share",
           liveLandShare, budgetError(liveCopy));

    // Check ocean volume closure.
    const IcoGrid& grid = *world.planet.grid;
    double oceanVol = 0, landArea = 0;
    int drySubSea = 0;
    for (int32_t c = 0; c < grid.cells; ++c) {
        const double d = world.planet.seaLevel - double(world.planet.elevation[size_t(c)]);
        const bool isSea = world.planet.oceanWet[size_t(c)] != 0;
        if (isSea) oceanVol += d * grid.area[size_t(c)];
        else {
            landArea += grid.area[size_t(c)];
            if (d > 5.0) ++drySubSea;
        }
    }
    for (size_t c = 0; c < size_t(grid.cells); ++c)
        oceanVol += std::max(0.0, world.planet.marinePoolLevel[c] - world.planet.elevation[c]) * grid.area[c];
    const double volErr = std::abs(oceanVol + world.planet.freshwaterVolume - world.planet.surfaceWater) / world.planet.surfaceWater;
    expect(volErr < 1e-11, "connected sea and inland storage close the condensed water inventory", volErr);
    expect(drySubSea > 0, "mature continents hold dry sub-sea-level basins", double(drySubSea));
    const double landShare = landArea / (4.0 * std::numbers::pi * PlanetRadius * PlanetRadius);
    expect(landShare > 0.15 && landShare < 0.55, "Earth-like bimodal land share", landShare);

    // Check analytic 3D gradient noise derivative matches central finite differences.
    for (int s = 0; s < 32; ++s) {
        const double px = (unit(hash(0x9a11ULL, s, 1)) - 0.5) * 18.0;
        const double py = (unit(hash(0x9a11ULL, s, 2)) - 0.5) * 18.0;
        const double pz = (unit(hash(0x9a11ULL, s, 3)) - 0.5) * 18.0;
        const Noise3Grad ng = gradientNoise3Grad(0x42ULL, px, py, pz);
        constexpr double Eps = 1e-6;
        const double fx = (gradientNoise3(0x42ULL, px + Eps, py, pz) - gradientNoise3(0x42ULL, px - Eps, py, pz)) / (2.0 * Eps);
        const double fy = (gradientNoise3(0x42ULL, px, py + Eps, pz) - gradientNoise3(0x42ULL, px, py - Eps, pz)) / (2.0 * Eps);
        const double fz = (gradientNoise3(0x42ULL, px, py, pz + Eps) - gradientNoise3(0x42ULL, px, py, pz - Eps)) / (2.0 * Eps);
        expect(std::abs(ng.value - gradientNoise3(0x42ULL, px, py, pz)) < 1e-12, "gradientNoise3Grad value exact");
        expect(std::abs(ng.dx - fx) < 1e-6 && std::abs(ng.dy - fy) < 1e-6 && std::abs(ng.dz - fz) < 1e-6,
               "gradientNoise3Grad derivatives match central differences", ng.dx - fx, ng.dy - fy, ng.dz - fz);
    }

    // Check Earth-like hypsometry: substantial low coastal/river plains (<500 m) and tall alpine orogens.
    std::vector<double> landHeights;
    for (int32_t c = 0; c < grid.cells; ++c) {
        const double h = double(world.planet.elevation[size_t(c)]) - world.planet.seaLevel;
        if (h > 0.0) landHeights.push_back(h);
    }
    std::sort(landHeights.begin(), landHeights.end());
    const double medianLand = landHeights.empty() ? 0.0 : landHeights[landHeights.size() / 2];
    const double maxLand = landHeights.empty() ? 0.0 : landHeights.back();
    size_t below500 = 0;
    for (double h : landHeights) below500 += (h < 500.0);
    const double lowShare = landHeights.empty() ? 0.0 : double(below500) / double(landHeights.size());
    expect(medianLand > 140.0 && medianLand < 750.0, "Earth-like median land elevation (~350-500 m)", medianLand);
    expect(lowShare > 0.38, "at least 38% of land lies below 500 m (coastal & river plains)", lowShare);
    expect(maxLand > 2500.0, "active orogens produce high alpine peaks (>2500 m)", maxLand);

    // Verify westerly mid-latitude jets (eastWind > 0) in both hemispheres!
    const SpectralBasis& ab = world.air.basis;
    double nhJet = 0, shJet = 0;
    int nhN = 0, shN = 0;
    for (int j = 0; j < ab.nLat; ++j) {
        const double mu = ab.mu[size_t(j)];
        if (mu > 0.55 && mu < 0.75) {
            for (int i = 0; i < ab.nLon; ++i) nhJet += world.air.eastWind[size_t(j) * size_t(ab.nLon) + size_t(i)], ++nhN;
        } else if (mu < -0.55 && mu > -0.75) {
            for (int i = 0; i < ab.nLon; ++i) shJet += world.air.eastWind[size_t(j) * size_t(ab.nLon) + size_t(i)], ++shN;
        }
    }
    expect(nhN > 0 && nhJet / nhN > 1.0, "NH mid-latitude jet must be westerly (u > 0)", nhN ? nhJet / nhN : 0);
    expect(shN > 0 && shJet / shN > 1.0, "SH mid-latitude jet must be westerly (u > 0)", shN ? shJet / shN : 0);

    // Minute advances accumulate on the same quarter-hour weather clock.
    const double airT0 = world.air.timeSeconds;
    for (int s = 0; s < 20; ++s) advanceSphereWorld(world, world.instant.seconds + 60.0);
    expect(world.air.timeSeconds == airT0 + 900.0, "incremental 60s steps complete one weather interval", world.air.timeSeconds - airT0);
    checkWeatherSteps(world);

    // Step spectral atmosphere 4 days and measure speed + stability.
    const auto a0 = std::chrono::steady_clock::now();
    advanceSphereWorld(world, world.instant.seconds + 4.0 * 86400.0);
    const double airMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a0).count();

    // Verify default TangentAnchor is right-handed (det = +1).
    const TangentAnchor defAnchor{};
    expect(dot(cross(defAnchor.east, defAnchor.up), defAnchor.south) > 0.999999, "default TangentAnchor is right-handed");

    // Verify pure 3D ECEF query + TangentAnchor + batched sampleSphereBlock exact consistency!
    const Vec3 spawnDir = findSphereSpawn(world);
    const TangentAnchor anchor = anchorAt(spawnDir);
    const SphereSample surf = sampleSphereSurface(world, spawnDir);
    expect(std::isfinite(surf.groundHeight) && std::isfinite(surf.temperature), "finite sphere sample");
    expect(std::abs(length(surf.gravity) - 9.81) < 1e-9, "radial gravity 9.81 m/s^2");
    expect(dot(surf.gravity, surf.unitDir) < -9.8, "gravity points toward centre");
    expect(surf.digFloor >= 2500.0 && surf.digFloor <= 38000.0, "physical dig floor in range", surf.digFloor);
    expect(surf.pressure > 50000.0 && surf.pressure < 110000.0, "realistic surface pressure", surf.pressure);
    expect(surf.groundHeight > surf.seaLevel && length(surf.oceanCurrent) == 0.0 && surf.oceanUpwelling == 0.0,
           "dry coastal land reports zero oceanCurrent and oceanUpwelling in sampleSphere",
           length(surf.oceanCurrent), surf.oceanUpwelling);

    // DREV-028/029/030: canonical Instant{J2000, sec, age}, physical W/m² irradiance & topocentric Moon direction.
    expect(std::abs(world.instant.epoch - J2000) < 1e-6 && std::abs(world.instant.age - 4.6e9) < 1.0,
           "world.instant keeps J2000 epoch and planet age separate", world.instant.epoch, world.instant.age);
    const Vec3 subsolar = sunDirection(world.sky);
    const SphereSample noonSample = sampleSphere(world, subsolar * PlanetRadius);
    const SphereSample nightSample = sampleSphere(world, subsolar * (-PlanetRadius));
    const double authIrr = irradiance(world.sky);
    expect(std::abs(noonSample.solarIrradiance - authIrr) < 1e-6 && authIrr > 1200.0 && authIrr < 1500.0,
           "subsolar irradiance matches authority W/m²", noonSample.solarIrradiance, authIrr);
    expect(nightSample.solarIrradiance == 0.0, "antisolar irradiance is zero", nightSample.solarIrradiance);
    const Vec3 ecefSurf = surf.unitDir * (PlanetRadius + surf.groundHeight);
    const Vec3 wantMoon = moonDirection(world.sky, ecefSurf);
    expect(length(surf.moonDir - wantMoon) < 1e-12, "sampleSphere returns topocentric Moon direction", length(surf.moonDir - wantMoon));

    // DREV-015: coupled Priority-Flood sea level conserves volume exactly across sill overflow & excludes dry basins.
    {
        SpherePlanet p;
        p.grid = std::make_shared<const IcoGrid>(makeIcoGrid(0));
        const IcoGrid& g = *p.grid;
        const int ocean = 0, saddle = g.neighbors[ocean][0];
        int trapped = 0;
        for (int i = 1; i < g.cells; ++i) {
            const auto* nbO = g.neighbors[ocean].data();
            const auto* nbS = g.neighbors[saddle].data();
            if (std::find(nbO, nbO + g.degree[ocean], i) == nbO + g.degree[ocean]
                && std::find(nbS, nbS + g.degree[saddle], i) == nbS + g.degree[saddle]) {
                trapped = i;
                break;
            }
        }
        p.elevation.assign(size_t(g.cells), 100.0f);
        p.felsic.resize(size_t(g.cells));
        for (int i = 0; i < g.cells; ++i) p.felsic[size_t(i)] = 10000.0 * g.area[size_t(i)];
        p.felsic[size_t(ocean)] = 8000.0 * g.area[size_t(ocean)];
        p.elevation[size_t(ocean)] = -10.0f;
        p.elevation[size_t(saddle)] = 0.0f;
        p.elevation[size_t(trapped)] = -5.0f;
        p.surfaceWater = 11.0 * g.area[size_t(ocean)];
        solveSphereSeaLevel(p);
        double wetVol = 0.0;
        for (int i = 0; i < g.cells; ++i) {
            if (p.oceanWet[size_t(i)]) wetVol += (p.seaLevel - double(p.elevation[size_t(i)])) * g.area[size_t(i)];
        }
        expect(std::abs(wetVol - p.surfaceWater) / p.surfaceWater < 1e-12, "sill-overflow sea volume exact", wetVol / p.surfaceWater);
        expect(p.oceanWet[size_t(trapped)] == 0 && p.oceanMask[size_t(trapped)] == 0.0f, "isolated sub-sea basin stays dry");
    }

    // DREV-041: wet-mask zero-mean tide conserves global ocean volume across multiple lunar phases.
    for (int phase = 0; phase < 4; ++phase) {
        const Sky phSky = skyAt({J2000, 86400.0 * (175.0 + phase * 7.25), PresentAge});
        const double meanEq = wetTideMean(phSky, world.planet.tideMoments);
        double tideVol = 0.0;
        for (int32_t c = 0; c < grid.cells; ++c) {
            if (!world.planet.oceanWet[size_t(c)]) continue;
            const Vec3 pos = grid.centre[size_t(c)] * (PlanetRadius + world.planet.seaLevel);
            const WaveField wf = computeWaveField(phSky, pos, world.planet.seaLevel, 0, 0, 0, 1.0, 101325.0, 0.0, {}, meanEq);
            tideVol += wf.tideHeight * grid.area[size_t(c)];
        }
        expect(std::abs(tideVol) / std::max(1.0, world.planet.tideMoments.wetArea) < 1e-11,
               "wet-mask astronomical tide conserves global ocean volume", tideVol / world.planet.tideMoments.wetArea);
    }

    // DREV-020: seaLevelPressure is invariant with altitude while local station pressure drops exponentially.
    const SphereSample lowP = sampleSphere(world, surf.unitDir * (PlanetRadius + world.planet.seaLevel));
    const SphereSample highP = sampleSphere(world, surf.unitDir * (PlanetRadius + world.planet.seaLevel + 1500.0));
    expect(std::abs(lowP.seaLevelPressure - highP.seaLevelPressure) < 1e-6,
           "seaLevelPressure is invariant with altitude", lowP.seaLevelPressure, highP.seaLevelPressure);
    expect(highP.pressure < lowP.pressure * 0.86, "station pressure drops physically with altitude", lowP.pressure, highP.pressure);

    // DREV-016 & DREV-035: live geological steps are batch-invariant and tectonic remapping preserves sediment.
    {
        SpherePlanet grouped = world.planet, split = world.planet;
        expect(stepSpherePlanet(grouped, 500000.0), "grouped 500 kyr step executes");
        for (int s = 0; s < 5; ++s) expect(stepSpherePlanet(split, 100000.0), "split 100 kyr step executes");
        expect(std::abs(grouped.ledger.eroded - split.ledger.eroded) < 1e-3,
               "500 kyr grouped vs 5x100 kyr split erode identical volume", grouped.ledger.eroded, split.ledger.eroded);
        double maxElevDiff = 0.0;
        for (size_t i = 0; i < grouped.elevation.size(); ++i)
            maxElevDiff = std::max(maxElevDiff, std::abs(double(grouped.elevation[i]) - double(split.elevation[i])));
        expect(maxElevDiff < 1e-6, "500 kyr grouped vs split have identical elevation", maxElevDiff);

        SpherePlanet remap = world.planet;
        double sedBefore = 0.0, sedAfter = 0.0;
        for (double v : remap.sediment) sedBefore += v;
        rasterizeTectonicsToPlanet(remap, nullptr);
        updateSphereElevation(remap);
        for (double v : remap.sediment) sedAfter += v;
        expect(sedBefore > 1e15 && std::abs(sedAfter - sedBefore) < 1e-3,
               "unchanged tectonic remapping preserves sediment", sedBefore, sedAfter);
        double maxRemapDiff = 0.0;
        for (size_t i = 0; i < remap.elevation.size(); ++i)
            maxRemapDiff = std::max(maxRemapDiff, std::abs(double(remap.elevation[i]) - double(world.planet.elevation[i])));
        expect(maxRemapDiff < 1e-6, "unchanged tectonic remapping preserves elevation", maxRemapDiff);
    }

    // DREV-024: dry cool air spawns zero hurricanes.
    {
        SpectralAir dryAir = world.air;
        std::fill(dryAir.temperature.begin(), dryAir.temperature.end(), 292.15);
        std::fill(dryAir.moisture.begin(), dryAir.moisture.end(), 0.0);
        std::fill(dryAir.cloudCover.begin(), dryAir.cloudCover.end(), 0.0);
        std::fill(dryAir.eastWind.begin(), dryAir.eastWind.end(), 0.0);
        std::fill(dryAir.northWind.begin(), dryAir.northWind.end(), 0.0);
        initStormSystems(dryAir, world.planet);
        int dryHurr = 0;
        for (const auto& sc : dryAir.storms) if (sc.kind == StormKind::Hurricane) ++dryHurr;
        expect(dryHurr == 0, "zero hurricanes spawn in dry 19 C air", dryHurr);
    }

    // DREV-015: coupled Priority-Flood sea level conserves volume exactly even across a sill into a sub-sill depression.
    {
        SpherePlanet sillPlanet;
        sillPlanet.grid = std::make_shared<const IcoGrid>(makeIcoGrid(1));
        const IcoGrid& g1 = *sillPlanet.grid;
        const auto isAdj = [&](int32_t a, int32_t b) {
            return std::find(g1.neighbors[size_t(a)].begin(),
                             g1.neighbors[size_t(a)].begin() + g1.degree[size_t(a)], b)
                != g1.neighbors[size_t(a)].begin() + g1.degree[size_t(a)];
        };
        const int32_t ocean = 0;
        const int32_t saddle = g1.neighbors[size_t(ocean)][0];
        int32_t subBasin = -1;
        for (int32_t c = 1; c < g1.cells; ++c) {
            if (c != saddle && !isAdj(ocean, c) && isAdj(saddle, c)) {
                subBasin = c;
                break;
            }
        }
        int32_t isolated = -1;
        for (int32_t c = 1; c < g1.cells; ++c) {
            if (c != saddle && c != subBasin && !isAdj(ocean, c) && !isAdj(saddle, c) && !isAdj(subBasin, c)) {
                isolated = c;
                break;
            }
        }
        expect(subBasin >= 0 && isolated >= 0, "found sub-sill and isolated cells on L1 grid");
        sillPlanet.elevation.assign(size_t(g1.cells), 100.0f);
        sillPlanet.felsic.resize(size_t(g1.cells));
        for (int32_t c = 0; c < g1.cells; ++c) sillPlanet.felsic[size_t(c)] = 10000.0 * g1.area[size_t(c)];
        sillPlanet.felsic[size_t(ocean)] = 8000.0 * g1.area[size_t(ocean)];
        sillPlanet.elevation[size_t(ocean)] = -10.0f;
        sillPlanet.elevation[size_t(saddle)] = 0.0f;
        sillPlanet.elevation[size_t(subBasin)] = -5.0f;
        sillPlanet.elevation[size_t(isolated)] = -5.0f;
        // Water falls strictly inside the [10a, 15a] sill-jump interval: must conserve volume to 1e-12 & keep isolated dry!
        sillPlanet.surfaceWater = 11.0 * g1.area[size_t(ocean)];
        solveSphereSeaLevel(sillPlanet);
        double wetVol = 0.0;
        for (int32_t c = 0; c < g1.cells; ++c) {
            if (sillPlanet.oceanWet[size_t(c)]) {
                wetVol += std::max(0.0, sillPlanet.seaLevel - double(sillPlanet.elevation[size_t(c)])) * g1.area[size_t(c)];
            }
        }
        const double pool = sillPlanet.marinePoolLevel[size_t(subBasin)];
        const double poolVol = (pool - sillPlanet.elevation[size_t(subBasin)]) * g1.area[size_t(subBasin)];
        const double jumpErr = std::abs(wetVol + poolVol - sillPlanet.surfaceWater) / sillPlanet.surfaceWater;
        expect(jumpErr < 1e-12 && sillPlanet.oceanWet[size_t(isolated)] == 0 && sillPlanet.oceanMask[size_t(isolated)] == 0.0f
                   && !sillPlanet.oceanWet[size_t(subBasin)] && !sillPlanet.oceanWet[size_t(saddle)]
                   && sillPlanet.tideMoments.wetArea == g1.area[size_t(ocean)] && sillPlanet.seaLevel == 0
                   && pool > -5.0 && pool < 0.0,
               "partial overflow conserves volume while the dry saddle excludes the pool from tides", jumpErr, sillPlanet.seaLevel, pool);
        const double crestVolume = 10.0 * g1.area[size_t(ocean)] + 5.0 * g1.area[size_t(subBasin)];
        sillPlanet.surfaceWater = crestVolume + g1.area[size_t(ocean)];
        solveSphereSeaLevel(sillPlanet);
        expect(sillPlanet.seaLevel > 0 && sillPlanet.oceanWet[size_t(saddle)] && sillPlanet.oceanWet[size_t(subBasin)]
                   && sillPlanet.marinePoolLevel[size_t(subBasin)] == DryWaterLevel,
               "marine pool joins the ocean after the sill becomes submerged", sillPlanet.seaLevel);

        // DREV-015 extended checks on marinePoolLevel + preexisting lakes + lowered-sill merge + symmetric Y-fork.
        auto sumModeled = [&](const SpherePlanet& sp) {
            double v = 0.0;
            const auto& gr = *sp.grid;
            for (int32_t c = 0; c < gr.cells; ++c) {
                const size_t i = size_t(c);
                if (sp.oceanWet[i]) {
                    v += std::max(0.0, sp.seaLevel - double(sp.elevation[i])) * gr.area[i];
                } else {
                    const double mp = i < sp.marinePoolLevel.size() ? sp.marinePoolLevel[i] : DryWaterLevel;
                    const double fw = i < sp.freshwaterLevel.size() ? double(sp.freshwaterLevel[i]) : DryWaterLevel;
                    const double head = std::max(mp, fw);
                    if (head > double(sp.elevation[i])) v += (head - double(sp.elevation[i])) * gr.area[i];
                }
            }
            return v;
        };

        // Preexisting -4.5 m & -2.5 m lakes receive full +1a overflow into marinePoolLevel and restore on re-solve.
        sillPlanet.elevation.assign(size_t(g1.cells), 100.0f);
        sillPlanet.elevation[size_t(ocean)] = -10.0f;
        sillPlanet.elevation[size_t(saddle)] = 0.0f;
        sillPlanet.elevation[size_t(subBasin)] = -5.0f;
        sillPlanet.freshwaterLevel.assign(size_t(g1.cells), float(DryWaterLevel));
        sillPlanet.freshwaterLevel[size_t(subBasin)] = -4.5f;
        const double retainedLakeVol = 0.5 * g1.area[size_t(subBasin)];
        sillPlanet.surfaceWater = 11.0 * g1.area[size_t(ocean)] + retainedLakeVol;
        solveSphereSeaLevel(sillPlanet);
        const double expectedRise45 = -4.5 + g1.area[size_t(ocean)] / g1.area[size_t(subBasin)];
        expect(std::abs(sillPlanet.marinePoolLevel[size_t(subBasin)] - expectedRise45) < 1e-3,
               "overflow adds full +1a volume on top of preexisting -4.5 m lake",
               sillPlanet.marinePoolLevel[size_t(subBasin)], expectedRise45);
        sillPlanet.surfaceWater = 8.0 * g1.area[size_t(ocean)] + retainedLakeVol;
        solveSphereSeaLevel(sillPlanet);
        expect(sillPlanet.marinePoolLevel[size_t(subBasin)] == DryWaterLevel
                   && std::abs(sillPlanet.freshwaterLevel[size_t(subBasin)] - (-4.5f)) < 1e-4f,
               "re-solve restores preexisting lower fluvial lake (-4.5 m)",
               sillPlanet.freshwaterLevel[size_t(subBasin)]);

        // Lowered sill at 0 m next to preexisting +1.0 m rain lake: must merge into ocean at common equilibrium stage!
        sillPlanet.elevation[size_t(ocean)] = -10.0f;
        sillPlanet.elevation[size_t(saddle)] = 0.0f;
        sillPlanet.elevation[size_t(subBasin)] = -5.0f;
        sillPlanet.freshwaterLevel.assign(size_t(g1.cells), float(DryWaterLevel));
        sillPlanet.freshwaterLevel[size_t(subBasin)] = 1.0f;
        const double preRainVol = 6.0 * g1.area[size_t(subBasin)];
        sillPlanet.surfaceWater = 11.0 * g1.area[size_t(ocean)] + preRainVol;
        solveSphereSeaLevel(sillPlanet);
        const double commonTotal = sumModeled(sillPlanet);
        const double commonLevel = sillPlanet.seaLevel;
        expect(sillPlanet.oceanWet[size_t(saddle)] == 1 && sillPlanet.oceanWet[size_t(subBasin)] == 1
                   && sillPlanet.seaLevel > 0.0 && sillPlanet.freshwaterLevel[size_t(subBasin)] == float(DryWaterLevel)
                   && sillPlanet.freshwaterVolume == 0.0
                   && std::abs(commonTotal - sillPlanet.surfaceWater) / commonTotal < 1e-12,
               "lowered sill below +1.0 m rain lake merges basin with ocean at exact conserved common stage",
               commonLevel, commonTotal / sillPlanet.surfaceWater);
        solveSphereSeaLevel(sillPlanet);
        expect(std::abs(sillPlanet.seaLevel - commonLevel) < 1e-12
                   && std::abs(sumModeled(sillPlanet) - commonTotal) / commonTotal < 1e-12,
               "re-solving the merged lake preserves the total volume and common stage");

        sillPlanet.freshwaterLevel[size_t(subBasin)] = 1.0f;
        sillPlanet.surfaceWater = 8.0 * g1.area[size_t(ocean)] + preRainVol;
        solveSphereSeaLevel(sillPlanet);
        const double expectedBelowSill = -2.0 + g1.area[size_t(subBasin)] / g1.area[size_t(ocean)];
        expect(std::abs(sillPlanet.seaLevel - expectedBelowSill) < 1e-12
                   && !sillPlanet.oceanWet[size_t(saddle)] && sillPlanet.freshwaterLevel[size_t(subBasin)] == 0.0f
                   && std::abs(sumModeled(sillPlanet) - sillPlanet.surfaceWater) / sillPlanet.surfaceWater < 1e-12,
               "a lake above the lowered outlet also drains into an ocean below the sill",
               sillPlanet.seaLevel, expectedBelowSill);

        // Nested 7-node secondary-sill chain & symmetric Y-fork + neighbor cyclic-permutation invariance on L2 grid.
        {
            SpherePlanet l2;
            l2.grid = std::make_shared<const IcoGrid>(makeIcoGrid(2));
            const IcoGrid& g2 = *l2.grid;
            auto adj2 = [&](int32_t a, int32_t b) {
                const auto* nb = g2.neighbors[size_t(a)].data();
                return std::find(nb, nb + g2.degree[size_t(a)], b) != nb + g2.degree[size_t(a)];
            };
            auto pickNext = [&](int32_t from, const std::vector<int32_t>& used) -> int32_t {
                for (uint8_t k = 0; k < g2.degree[size_t(from)]; ++k) {
                    const int32_t nb = g2.neighbors[size_t(from)][k];
                    bool ok = true;
                    for (int32_t u : used) {
                        if (nb == u || (u != from && adj2(u, nb))) { ok = false; break; }
                    }
                    if (ok) return nb;
                }
                return -1;
            };
            const int32_t O = 0;
            const int32_t S1 = g2.neighbors[size_t(O)][0];
            const int32_t A = pickNext(S1, {O, S1});
            const int32_t S2 = pickNext(A, {O, S1, A});
            const int32_t B = pickNext(S2, {O, S1, A, S2});
            const int32_t S2b = pickNext(A, {O, S1, A, S2, B});
            const int32_t D = pickNext(S2b, {O, S1, A, S2, B, S2b});
            expect(A >= 0 && S2 >= 0 && B >= 0 && S2b >= 0 && D >= 0, "found Y-fork branches on L2 grid");
            l2.elevation.assign(size_t(g2.cells), 100.0f);
            l2.felsic.resize(size_t(g2.cells));
            for (int32_t c = 0; c < g2.cells; ++c) l2.felsic[size_t(c)] = 10000.0 * g2.area[size_t(c)];
            l2.felsic[size_t(O)] = 8000.0 * g2.area[size_t(O)];
            l2.elevation[size_t(O)] = -10.0f;
            l2.elevation[size_t(S1)] = 0.0f;
            l2.elevation[size_t(A)] = -3.0f;
            l2.elevation[size_t(S2)] = -1.0f;
            l2.elevation[size_t(B)] = -4.0f;
            l2.elevation[size_t(S2b)] = -1.0f;
            l2.elevation[size_t(D)] = -4.0f;
            l2.surfaceWater = 10.0 * g2.area[size_t(O)] + 2.0 * g2.area[size_t(A)] + 1.0 * g2.area[size_t(B)];
            solveSphereSeaLevel(l2);
            const double levelB = l2.marinePoolLevel[size_t(B)];
            const double levelD = l2.marinePoolLevel[size_t(D)];
            expect(std::abs(levelB - levelD) < 1e-3 && levelB > -3.8
                       && l2.marinePoolLevel[size_t(S2)] == DryWaterLevel && l2.marinePoolLevel[size_t(S2b)] == DryWaterLevel,
                   "symmetric Y-fork behind equal sills fills both branches equally with dry sills", levelB, levelD);
            IcoGrid rotatedGrid = g2;
            const uint8_t degA = rotatedGrid.degree[size_t(A)];
            std::rotate(rotatedGrid.neighbors[size_t(A)].begin(),
                        rotatedGrid.neighbors[size_t(A)].begin() + 1,
                        rotatedGrid.neighbors[size_t(A)].begin() + degA);
            SpherePlanet l2Rot = l2;
            l2Rot.grid = std::make_shared<const IcoGrid>(std::move(rotatedGrid));
            solveSphereSeaLevel(l2Rot);
            expect(std::abs(l2Rot.marinePoolLevel[size_t(B)] - levelB) < 1e-5
                       && std::abs(l2Rot.marinePoolLevel[size_t(D)] - levelD) < 1e-5,
                   "symmetric Y-fork is invariant to cyclic permutation of neighbor order",
                   l2Rot.marinePoolLevel[size_t(B)], l2Rot.marinePoolLevel[size_t(D)]);

            // A lake above its sill releases the excess while keeping the freshwater retained behind it.
            l2.elevation.assign(size_t(g2.cells), 100.0f);
            l2.elevation[size_t(O)] = -10.0f;
            l2.elevation[size_t(S1)] = 0.0f;
            l2.elevation[size_t(A)] = -5.0f;
            l2.elevation[size_t(S2)] = 0.0f;
            l2.elevation[size_t(B)] = -10.0f;
            l2.freshwaterLevel.assign(size_t(g2.cells), float(DryWaterLevel));
            l2.freshwaterLevel[size_t(A)] = 1.0f;
            const double preLakeA = 6.0 * g2.area[size_t(A)];
            l2.surfaceWater = 10.5 * g2.area[size_t(O)] + preLakeA;
            solveSphereSeaLevel(l2);
            const double drainTotal = sumModeled(l2);
            const double expectedB = -10.0 + (0.5 * g2.area[size_t(O)] + 1.0 * g2.area[size_t(A)]) / g2.area[size_t(B)];
            expect(l2.marinePoolLevel[size_t(A)] == DryWaterLevel && l2.freshwaterLevel[size_t(A)] == 0.0f
                       && l2.freshwaterVolume == 5.0 * g2.area[size_t(A)]
                       && std::abs(l2.marinePoolLevel[size_t(B)] - expectedB) < 1e-4
                       && std::abs(drainTotal - l2.surfaceWater) / l2.surfaceWater < 1e-12,
                   "drained preexisting lake above breached sill keeps only the freshwater below it",
                   drainTotal / l2.surfaceWater, l2.marinePoolLevel[size_t(B)]);
            solveSphereSeaLevel(l2);
            expect(std::abs(l2.marinePoolLevel[size_t(B)] - expectedB) < 1e-12
                       && std::abs(sumModeled(l2) - drainTotal) / drainTotal < 1e-12,
                   "partial overflow retains its reservoirs on a second solve");
        }
    }

    // DREV-014: closed hydrologic mass ledger (ocean + vapour + snowpack + surface + soil) & persisted inland freshwater.
    {
        const auto& wl = world.air.waterLedger;
        const double relMassErr = std::abs(wl.totalMassKg() - wl.initialMassKg) / std::max(1.0, wl.initialMassKg);
        expect(wl.initialMassKg > 1e18 && relMassErr < 1e-12,
               "global water-cycle mass ledger conserved across spin-up and 4-day stepping", relMassErr, wl.vapourMassKg);
        expect(wl.vapourMassKg > 1e12 && wl.soilMassKg > 1e12 && wl.snowpackMassKg > 1e10,
               "vapour, soil moisture and snowpack reservoirs hold physical mass", wl.vapourMassKg, wl.soilMassKg, wl.snowpackMassKg);
        int freshCells = 0;
        double maxQ = 0.0;
        for (size_t i = 0; i < world.planet.freshwaterLevel.size(); ++i) {
            if (world.planet.freshwaterLevel[i] > -5e4f) ++freshCells;
            maxQ = std::max(maxQ, double(world.planet.riverDischarge[i]));
        }
        expect(freshCells > 0 && maxQ > 1e10, "persisted Priority-Flood lakes and river discharge exist on mature planet",
               double(freshCells), maxQ);
    }

    // DREV-017: deterministic supercell tornado trajectory & cyclonic tangential wind sign across cardinal directions.
    {
        StormCell sc{};
        sc.kind = StormKind::Supercell;
        sc.center = normalized(Vec3{0.6, 0.4, 0.7});
        sc.radiusMax = 35000.0;
        sc.radiusOuter = 120000.0;
        sc.intensity = 0.9;
        sc.seed = 0x123456789ABCDEFULL;
        const SupercellTornado a = sampleSupercellTornado(sc, 100.0);
        const SupercellTornado b = sampleSupercellTornado(sc, 100.0);
        expect(a.active && length(a.unitPos - b.unitPos) == 0.0 && a.radius == b.radius,
               "sampleSupercellTornado is pure and observer-independent");
        // NH (spin=+1): player East of center (inward rx=-1, rz=0) must be pushed North (tz=-1, CCW).
        const auto [eTx, eTz] = cyclonicTangentLocal(-1.0, 0.0, 1.0);
        const auto [nTx, nTz] = cyclonicTangentLocal(0.0, 1.0, 1.0);
        const auto [wTx, wTz] = cyclonicTangentLocal(1.0, 0.0, 1.0);
        const auto [sTx, sTz] = cyclonicTangentLocal(0.0, -1.0, 1.0);
        expect(eTx == 0.0 && eTz == -1.0 && nTx == -1.0 && nTz == 0.0 && wTx == 0.0 && wTz == 1.0 && sTx == 1.0 && sTz == 0.0,
               "NH cyclonic tangent matches CCW swirl across all 4 cardinal directions");
        const auto [seTx, seTz] = cyclonicTangentLocal(-1.0, 0.0, -1.0);
        expect(seTx == 0.0 && seTz == 1.0, "SH cyclonic tangent mirrors CW swirl");
    }

    // Check sampleSphereBlock agrees voxel-for-voxel with sampleSphere!
    constexpr int side = 8;
    const double step = 0.5;
    const double originY = surf.groundHeight - 2.0;
    std::vector<Material> block(side * side * side);
    sampleSphereBlock(world, anchor, -2.0, originY, -2.0, step, side, side, side, block.data());
    for (int y = 0; y < side; ++y)
        for (int z = 0; z < side; ++z)
            for (int x = 0; x < side; ++x) {
                const Vec3 ecef = localToEcef(anchor, -2.0 + (x + 0.5) * step, originY + (y + 0.5) * step, -2.0 + (z + 0.5) * step);
                const Material one = sampleSphere(world, ecef).material;
                const Material got = block[(size_t(y) * side + size_t(z)) * side + size_t(x)];
                expect(got == one, "sampleSphereBlock matches sampleSphere voxel-for-voxel");
            }

    // Check ocean circulation on the mature L5 planet: finite currents, realistic SST gradient & subtropical salinity peak.
    {
        double maxCur = 0.0, eqSstSum = 0.0, hiSstSum = 0.0, subSalSum = 0.0, polSalSum = 0.0;
        double polIceSum = 0.0, maxTropIce = 0.0;
        int eqSstN = 0, hiSstN = 0, subSalN = 0, polSalN = 0, polIceN = 0;
        for (int32_t c = 0; c < grid.cells; ++c) {
            const size_t i = size_t(c);
            const double spd = length(world.planet.oceanCurrent[i]);
            if (!world.planet.oceanWet[i]) {
                expect(spd == 0.0 && world.planet.oceanUpwelling[i] == 0.0f && world.planet.seaIce[i] == 0.0f,
                       "mature planet dry land has zero ocean current, upwelling, and sea ice");
                continue;
            }
            maxCur = std::max(maxCur, spd);
            const double absZ = std::abs(grid.centre[i].z);
            if (absZ < 0.25) eqSstSum += double(world.planet.seaSurfaceTemp[i]), ++eqSstN;
            if (absZ < 0.35) maxTropIce = std::max(maxTropIce, double(world.planet.seaIce[i]));
            if (absZ > 0.80) hiSstSum += double(world.planet.seaSurfaceTemp[i]), ++hiSstN;
            if (absZ > 0.92) polIceSum += double(world.planet.seaIce[i]), ++polIceN;
            if (absZ > 0.30 && absZ < 0.55) subSalSum += double(world.planet.oceanSalinity[i]), ++subSalN;
            if (absZ > 0.78) polSalSum += double(world.planet.oceanSalinity[i]), ++polSalN;
        }
        expect(maxCur > 0.10 && maxCur <= 2.0, "mature planet has physical ocean current speeds", maxCur);
        expect(eqSstN > 0 && hiSstN > 0 && (eqSstSum / eqSstN) > (hiSstSum / hiSstN) + 15.0,
               "mature planet tropical SST exceeds polar SST by >15 K",
               eqSstN ? eqSstSum / eqSstN - 273.15 : 0.0, hiSstN ? hiSstSum / hiSstN - 273.15 : 0.0);
        expect(subSalN > 0 && polSalN > 0 && (subSalSum / subSalN) > (polSalSum / polSalN) + 0.3,
               "subtropical ocean salinity exceeds subpolar salinity",
               subSalN ? subSalSum / subSalN : 0.0, polSalN ? polSalSum / polSalN : 0.0);
        expect(polIceN > 0 && (polIceSum / polIceN) > 0.15 && maxTropIce == 0.0,
               "polar ocean forms sea ice while tropics stay ice-free",
               polIceN ? polIceSum / polIceN : 0.0, maxTropIce);
    }

    const GlobeMeshData mesh = buildGlobeMesh(world);
    const size_t expectedTris = grid.level <= 6 ? grid.triangles.size() * 4 : grid.triangles.size();
    expect(mesh.indices.size() == expectedTris * 3, "globe mesh index count");
    expect(mesh.oceanFlow.size() == (mesh.positions.size() / 3) * 4, "globe mesh oceanFlow vertex stream sized");
    double maxMeshCur = 0.0, maxMeshIce = 0.0;
    for (size_t i = 0; i < mesh.elevations.size(); ++i) {
        maxMeshCur = std::max(maxMeshCur, std::hypot(double(mesh.oceanFlow[i * 4 + 0]), double(mesh.oceanFlow[i * 4 + 1])));
        maxMeshIce = std::max(maxMeshIce, double(mesh.oceanFlow[i * 4 + 2]));
    }
    expect(maxMeshCur > 0.10 && maxMeshIce > 0.15, "globe mesh oceanFlow carries live currents and polar sea ice",
           maxMeshCur, maxMeshIce);
    std::printf("  [SphereFirst] L5 4.6 Gyr + T42 spin-up: %.1f ms (land %.1f%%, sea %.1f m, budgetErr %.1e) | +4d T42 air: %.1f ms\n",
                buildMs, landShare * 100.0, world.planet.seaLevel, err, airMs);
}

void checkSphereBitDeterminism() {
    // CORE-MATH exact:: + thread-order-independent loops must make 1-thread and 4-thread worlds bit-identical.
    Workers pool(4);
    const SphereWorld single = makeSphereWorld(77, 4.6e9, 4, 21, nullptr);
    const SphereWorld multi = makeSphereWorld(77, 4.6e9, 4, 21, &pool);

    auto sameVec = [](const auto& a, const auto& b) {
        return a.size() == b.size()
            && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(a[0])) == 0);
    };
    expect(std::memcmp(&single.planet.seaLevel, &multi.planet.seaLevel, sizeof(double)) == 0,
           "1-thread vs 4-thread seaLevel bit-identical");
    expect(sameVec(single.planet.elevation, multi.planet.elevation), "1-thread vs 4-thread elevation bit-identical");
    expect(sameVec(single.planet.oceanWet, multi.planet.oceanWet), "1-thread vs 4-thread oceanWet bit-identical");
    expect(sameVec(single.planet.freshwaterLevel, multi.planet.freshwaterLevel),
           "1-thread vs 4-thread freshwaterLevel bit-identical");
    expect(sameVec(single.planet.riverDischarge, multi.planet.riverDischarge),
           "1-thread vs 4-thread riverDischarge bit-identical");
    expect(sameVec(single.planet.temperature, multi.planet.temperature),
           "1-thread vs 4-thread climate temperature bit-identical");
    expect(sameVec(single.planet.precipitation, multi.planet.precipitation),
           "1-thread vs 4-thread climate precipitation bit-identical");
    expect(sameVec(single.planet.seaSurfaceTemp, multi.planet.seaSurfaceTemp),
           "1-thread vs 4-thread ocean SST bit-identical");
    expect(sameVec(single.planet.oceanSalinity, multi.planet.oceanSalinity),
           "1-thread vs 4-thread ocean salinity bit-identical");
    expect(sameVec(single.planet.oceanUpwelling, multi.planet.oceanUpwelling),
           "1-thread vs 4-thread ocean upwelling bit-identical");
    expect(sameVec(single.planet.oceanCurrent, multi.planet.oceanCurrent),
           "1-thread vs 4-thread ocean current bit-identical");
    expect(sameVec(single.planet.seaIce, multi.planet.seaIce),
           "1-thread vs 4-thread ocean seaIce bit-identical");
    expect(sameVec(single.air.seaIce, multi.air.seaIce),
           "1-thread vs 4-thread air seaIce bit-identical");
    expect(sameVec(single.air.temperature, multi.air.temperature), "1-thread vs 4-thread T21 air temp bit-identical");
    expect(sameVec(single.air.moisture, multi.air.moisture), "1-thread vs 4-thread T21 air moisture bit-identical");
    expect(sameVec(single.air.cloudCover, multi.air.cloudCover), "1-thread vs 4-thread T21 air clouds bit-identical");
    expect(sameVec(single.air.dust, multi.air.dust), "1-thread vs 4-thread T21 air dust/ash bit-identical");
    auto sameBits = [](const auto& a, const auto& b) { return std::memcmp(&a, &b, sizeof(a)) == 0; };
    bool sitesExact = single.geoSites.size() == multi.geoSites.size();
    for (size_t i = 0; sitesExact && i < single.geoSites.size(); ++i) {
        const auto& a = single.geoSites[i];
        const auto& b = multi.geoSites[i];
        sitesExact = sameBits(a.unitDir, b.unitDir) && a.cell == b.cell && a.kind == b.kind
                  && a.submarine == b.submarine && sameBits(a.activity, b.activity);
    }
    expect(sitesExact, "1-thread vs 4-thread geoSites bit-identical");
    bool eventsExact = single.activeEvents.size() == multi.activeEvents.size();
    for (size_t i = 0; eventsExact && i < single.activeEvents.size(); ++i) {
        const auto& a = single.activeEvents[i];
        const auto& b = multi.activeEvents[i];
        eventsExact = a.id == b.id && a.kind == b.kind && sameBits(a.unitDir, b.unitDir)
                   && sameBits(a.startSeconds, b.startSeconds) && sameBits(a.durationSec, b.durationSec)
                   && sameBits(a.magnitude, b.magnitude) && sameBits(a.energyJoules, b.energyJoules)
                   && sameBits(a.ashRateKgS, b.ashRateKgS) && a.submarine == b.submarine;
    }
    expect(eventsExact, "1-thread vs 4-thread activeEvents bit-identical");
}

void checkOceanGyresAndUpwelling() {
    // Controlled Stommel (1948) + Ekman (1905) + Stommel (1961) ocean basin benchmark on L4 IcoGrid:
    // A meridional continent spans lon in [-30 deg, +30 deg]; open ocean spans [+30 deg, +330 deg].
    // Western boundary of the ocean lies just East of the continent (lon in [+32 deg, +58 deg]);
    // Eastern boundary of the ocean lies just West of the continent (lon in [-58 deg, -32 deg]).
    SpherePlanet basin;
    basin.grid = std::make_shared<const IcoGrid>(makeIcoGrid(4));
    const IcoGrid& g = *basin.grid;
    const size_t n = size_t(g.cells);
    basin.surfaceWater = 1.0e18;
    basin.surfaceKelvin = 288.0;
    basin.salinity = 35.0;
    basin.mantle.omega = 7.292115e-5;
    basin.magmaShare.assign(n, 0.0f);
    basin.precipitation.assign(n, 1.0f);
    basin.oceanWet.assign(n, 1);
    basin.elevation.assign(n, -3000.0f);
    for (size_t i = 0; i < n; ++i) {
        const double lon = std::atan2(g.centre[i].y, g.centre[i].x);
        if (std::abs(lon) < 0.5235987756) { // ±30 deg meridional continental barrier
            basin.oceanWet[i] = 0;
            basin.elevation[i] = 500.0f;
        }
    }

    solveSphereOcean(basin, nullptr);

    double westVNorth = 0.0, eastVNorth = 0.0;
    double westSst = 0.0, eastSst = 0.0;
    double eqUpwell = 0.0;
    int westN = 0, eastN = 0, eqN = 0;
    double maxSpeed = 0.0;

    for (size_t i = 0; i < n; ++i) {
        const Vec3 u = g.centre[i];
        const double spd = length(basin.oceanCurrent[i]);
        if (!basin.oceanWet[i]) {
            expect(spd == 0.0 && basin.oceanUpwelling[i] == 0.0f, "dry land has zero ocean current and upwelling");
            continue;
        }
        maxSpeed = std::max(maxSpeed, spd);
        const double lat = std::asin(std::clamp(u.z, -1.0, 1.0));
        const double lon = std::atan2(u.y, u.x);
        const SurfaceFrame f = geographicFrame(u);
        const double vNorth = dot(basin.oceanCurrent[i], f.second);

        if (lat > 0.35 && lat < 0.80) { // 20..46 deg N subtropical/mid-latitude gyre
            if (lon > 0.55 && lon < 1.05) {
                westVNorth += vNorth;
                westSst += double(basin.seaSurfaceTemp[i]);
                ++westN;
            } else if (lon < -0.55 && lon > -1.05) {
                eastVNorth += vNorth;
                eastSst += double(basin.seaSurfaceTemp[i]);
                ++eastN;
            }
        }
        if (std::abs(lat) < 0.14) { // ±8 deg equatorial belt
            eqUpwell += double(basin.oceanUpwelling[i]);
            ++eqN;
        }
    }

    expect(westN > 0 && eastN > 0 && eqN > 0, "benchmark ocean basin bands populated");
    westVNorth /= double(westN);
    eastVNorth /= double(eastN);
    westSst /= double(westN);
    eastSst /= double(eastN);
    eqUpwell /= double(eqN);

    expect(maxSpeed > 0.15 && maxSpeed <= 2.0, "physical ocean gyre speed (0.15..2.0 m/s)", maxSpeed);
    expect(westVNorth > 0.0 && westVNorth > std::abs(eastVNorth),
           "Stommel westward intensification: poleward western boundary current exceeds eastern return flow",
           westVNorth, eastVNorth);
    expect(westSst > eastSst + 0.5,
           "warm western boundary current (Gulf Stream) is warmer than eastern boundary at same latitude",
           westSst - 273.15, eastSst - 273.15);
    expect(eqUpwell > 0.0, "Ekman divergence drives positive equatorial upwelling", eqUpwell);
    std::printf("  [SphereOcean] W-bdy vN=+%.3f m/s (%.1f C) vs E-bdy vN=%+.3f m/s (%.1f C) | eqUpwell=%.2e m/s | peak=%.2f m/s\n",
                westVNorth, westSst - 273.15, eastVNorth, eastSst - 273.15, eqUpwell, maxSpeed);

    // Young hot low-salinity primordial ocean (e.g. ~60 Myr): must preserve hot SST (>345 K) and low salinity (<5 kg/m³).
    SpherePlanet young = basin;
    young.surfaceKelvin = 420.0;
    young.salinity = 1.5;
    solveSphereOcean(young, nullptr);
    double youngMeanSst = 0.0, youngMaxSal = 0.0, youngMaxIce = 0.0;
    int youngWetN = 0;
    for (size_t i = 0; i < n; ++i) {
        if (!young.oceanWet[i]) continue;
        youngMeanSst += double(young.seaSurfaceTemp[i]);
        youngMaxSal = std::max(youngMaxSal, double(young.oceanSalinity[i]));
        youngMaxIce = std::max(youngMaxIce, double(young.seaIce[i]));
        ++youngWetN;
    }
    youngMeanSst /= double(std::max(1, youngWetN));
    expect(youngMeanSst > 400.0 && youngMaxSal > 0.0 && youngMaxSal < 3.0 && youngMaxIce == 0.0,
           "young hot low-salinity ocean preserves hot SST, low salinity, and zero sea ice",
           youngMeanSst, youngMaxSal, youngMaxIce);
}

void checkLithologyAndKarst() {
    // 1. Palmer (1991) precipitation-coupled carbonate karst dissolution: humid limestone dissolves far more
    //    subsurface cave void volume than hyper-arid limestone at identical seed and coordinates.
    SpherePlanet p;
    p.seed = 99;
    p.grid = std::make_shared<const IcoGrid>(makeIcoGrid(2));
    const size_t n = size_t(p.grid->cells);
    p.surfaceWater = 1.0e18;
    p.seaLevel = 0.0;
    p.elevation.assign(n, 200.0f);
    p.basement.assign(n, Basement::Craton);
    p.temperature.assign(n, 288.0f);
    p.geotherm.assign(n, 0.025f);
    p.digFloor.assign(n, 10000.0f);
    p.magmaShare.assign(n, 0.0f);
    p.divergence.assign(n, 0.0f);
    p.strainRate.assign(n, 0.0f);
    p.oceanWet.assign(n, 0);
    p.oceanMask.assign(n, 0.0f);
    p.felsic.resize(n);
    p.basalt.assign(n, 0.0);
    p.sediment.assign(n, 0.0);
    for (size_t i = 0; i < n; ++i) p.felsic[i] = 25000.0 * p.grid->area[i];

    SphereTerrainColumn dryCol{};
    dryCol.ground = 200.0;
    dryCol.cover = 1.0;
    dryCol.seaLevel = 0.0;
    dryCol.digFloor = 10000.0;
    dryCol.surface = Material::Soil;
    dryCol.basement = Basement::Craton;
    dryCol.cratonWeight = 1.0;
    dryCol.strataWarp = 0.0;
    dryCol.oceanConnected = false;
    dryCol.precipitation = 0.05; // hyper-arid desert

    SphereTerrainColumn wetCol = dryCol;
    wetCol.precipitation = 1.60; // humid tropical karst

    int dryCaves = 0, wetCaves = 0;
    const Vec3 baseDir = normalized(Vec3{0.4, 0.5, 0.7});
    const SurfaceFrame f = geographicFrame(baseDir);
    for (int ix = 0; ix < 24; ++ix) {
        for (int iz = 0; iz < 24; ++iz) {
            const Vec3 u = normalized(baseDir + f.first * (double(ix) * 12.0 / PlanetRadius)
                                      + f.second * (double(iz) * 12.0 / PlanetRadius));
            // Sample strictly inside the Limestone band (strataY = posMod(alt, 54) in [18, 38), depth > 5 m).
            for (int ia = 0; ia < 16; ++ia) {
                const double alt = 180.0 + double(ia); // 180 mod 54 = 18 .. 195 mod 54 = 33, depth = 5..20 m
                if (sphereSolidAt(p, dryCol, u, alt) == Material::Air) ++dryCaves;
                if (sphereSolidAt(p, wetCol, u, alt) == Material::Air) ++wetCaves;
            }
        }
    }
    expect(wetCaves > 0 && wetCaves > dryCaves * 4,
           "humid limestone dissolves substantially more karst cave voids than hyper-arid limestone",
           double(wetCaves), double(dryCaves));
    expect(sphereBedrockAt(p, wetCol, baseDir) != Material::Air,
           "sphereBedrockAt never returns Air even in humid karst limestone");

    // 1b. Volcanic arc lava tubes carve cylindrical Air voids in Basalt/Andesite while sphereBedrockAt stays solid.
    SphereTerrainColumn arcCol = dryCol;
    arcCol.basement = Basement::Arc;
    arcCol.cratonWeight = 0.0;
    arcCol.arcWeight = 1.0;
    int lavaTubes = 0;
    for (int ix = 0; ix < 24; ++ix) {
        for (int iz = 0; iz < 24; ++iz) {
            const Vec3 u = normalized(baseDir + f.first * (double(ix) * 8.0 / PlanetRadius)
                                      + f.second * (double(iz) * 8.0 / PlanetRadius));
            expect(sphereBedrockAt(p, arcCol, u) != Material::Air, "sphereBedrockAt never returns Air in volcanic arc");
            for (int ia = 0; ia < 18; ++ia) {
                const double alt = 170.0 + double(ia); // depth = 13..30 m, band = posMod(alt, 48) in [26, 43] >= 15
                if (sphereSolidAt(p, arcCol, u, alt) == Material::Air) ++lavaTubes;
            }
        }
    }
    expect(lavaTubes > 0, "volcanic arc basalt/andesite hosts lava tube voids", double(lavaTubes));

    // 2. Heimsath et al. (1997) lithologic cover at matched elevation & slope: soft Shale weathers thicker cover
    //    than carbonate Limestone on identical-elevation craton cells, and inland Orogens below seaLevel+900 m
    //    stay consistent between sampleSphereTerrain sourceRock and sphereBedrockAt (no seaLevel/caveFloor leak).
    SpherePlanet cratonP = p;
    cratonP.precipitation.assign(n, 0.85f);
    double shaleCover = 0.0, limeCover = 0.0;
    int shaleN = 0, limeN = 0, clayOrSiltHits = 0;
    for (int32_t c = 0; c < p.grid->cells; ++c) {
        const Vec3 u = p.grid->centre[size_t(c)];
        const SphereTerrainColumn cc = sampleSphereTerrain(cratonP, u);
        if (cc.slope >= 0.20 || cc.cover <= 0.0) continue;
        const Material bed = sphereBedrockAt(cratonP, cc, u);
        if (bed == Material::Shale) {
            shaleCover += cc.cover;
            ++shaleN;
            if (cc.surface == Material::Clay || cc.surface == Material::Silt) ++clayOrSiltHits;
        } else if (bed == Material::Limestone) {
            limeCover += cc.cover;
            ++limeN;
        }
    }
    expect(shaleN > 0 && limeN > 0 && (shaleCover / double(shaleN)) > (limeCover / double(limeN)) + 0.35 && clayOrSiltHits > 0,
           "at matched elevation and low slope, soft shale weathers thicker clay/silt cover than limestone",
           shaleN ? shaleCover / double(shaleN) : 0.0, limeN ? limeCover / double(limeN) : 0.0);

    // Regression: landlocked Orogen below seaLevel+900 m must NOT trigger crystalline gneiss/granite via caveFloor=-1e5.
    SpherePlanet lowOrogen = cratonP;
    lowOrogen.basement.assign(n, Basement::Orogen);
    lowOrogen.elevation.assign(n, 200.0f); // strictly below seaLevel(0) + 900 m
    const SphereTerrainColumn loCol = sampleSphereTerrain(lowOrogen, baseDir);
    const Material loBed = sphereBedrockAt(lowOrogen, loCol, baseDir);
    expect(loBed != Material::Gneiss && loBed != Material::Granite && loBed != Material::Quartzite,
           "inland Orogen below seaLevel+900 m keeps sedimentary stratigraphy in sphereBedrockAt");

    // 3. Whipple & Tucker (1999) lithology-coupled incision: unconsolidated sediment/arc erodes faster than crystalline craton.
    auto makeSlopePlanet = [&](Basement bm, bool withSedCover) {
        SpherePlanet sp;
        sp.seed = 77;
        sp.grid = std::make_shared<const IcoGrid>(makeIcoGrid(2));
        const size_t m = size_t(sp.grid->cells);
        sp.surfaceWater = 1.0e18;
        sp.seaLevel = 0.0;
        sp.basement.assign(m, bm);
        sp.precipitation.assign(m, 1.2f);
        sp.oceanWet.assign(m, 0);
        sp.oceanMask.assign(m, 0.0f);
        sp.felsic.assign(m, 0.0);
        sp.basalt.assign(m, 0.0);
        sp.sediment.assign(m, 0.0);
        sp.basaltSediment.assign(m, 0.0);
        sp.elevation.assign(m, 0.0f);
        sp.freshwaterLevel.assign(m, float(DryWaterLevel));
        sp.riverLevel.assign(m, float(DryWaterLevel));
        sp.marinePoolLevel.assign(m, DryWaterLevel);
        for (size_t i = 0; i < m; ++i) {
            const double z = sp.grid->centre[i].z;
            if (z < 0.0) {
                sp.oceanWet[i] = 1;
                sp.oceanMask[i] = 1.0f;
                sp.elevation[i] = -500.0f;
                sp.basalt[i] = 6000.0 * sp.grid->area[i];
            } else {
                sp.elevation[i] = float(2000.0 * z);
                sp.felsic[i] = 20000.0 * sp.grid->area[i];
                if (withSedCover) sp.sediment[i] = 100.0 * sp.grid->area[i];
            }
        }
        return sp;
    };
    SpherePlanet hardCraton = makeSlopePlanet(Basement::Craton, false);
    SpherePlanet softSed = makeSlopePlanet(Basement::Arc, true);
    erodeSphereSurface(hardCraton, 2.0e6);
    erodeSphereSurface(softSed, 2.0e6);
    expect(softSed.ledger.eroded > hardCraton.ledger.eroded * 1.25,
           "unconsolidated sediment/arc erodes faster than hard crystalline craton bedrock",
           softSed.ledger.eroded, hardCraton.ledger.eroded);
}

void checkGeoEvents() {
    // 1. Dead/empty planet yields zero sites and zero events safely.
    {
        SpherePlanet dead;
        dead.grid = std::make_shared<const IcoGrid>(makeIcoGrid(2));
        const size_t n = size_t(dead.grid->cells);
        dead.divergence.assign(n, 0.0f);
        dead.strainRate.assign(n, 0.0f);
        dead.basement.assign(n, Basement::Craton);
        dead.magmaShare.assign(n, 0.0f);
        dead.oceanWet.assign(n, 0);
        const auto sites = extractGeoSites(dead);
        expect(sites.empty(), "tectonically dead planet yields zero seismic/volcanic sites");
        expect(activeGeoEvents(dead, sites, 100000.0).empty(), "dead planet yields zero active geo events");

        // Molten Hadean magma ocean yields zero brittle tectonic earthquakes while keeping volcanic vents.
        SpherePlanet hadean = dead;
        hadean.tectonics.nucleated = false;
        hadean.divergence.assign(n, -1.0e-7f);
        hadean.strainRate.assign(n, 1.0e-7f);
        hadean.magmaShare.assign(n, 1.0f);
        const auto hSites = extractGeoSites(hadean);
        int hQuakes = 0, hVolcs = 0;
        for (const GeoSite& s : hSites) {
            if (s.kind == GeoEventKind::Earthquake) ++hQuakes;
            else ++hVolcs;
        }
        expect(hQuakes == 0 && hVolcs > 0, "molten Hadean magma ocean emits zero brittle quakes and active volcanic vents",
               double(hQuakes), double(hVolcs));
        expect(activeGeoEvents(hadean, hSites, 1e8).empty(), "molten crust does not hold a pressurized chamber");
    }

    // 2. Mature L4 planet extracts spaced subduction/fault seismic zones & volcanic vents,
    //    and generates Gutenberg-Richter quakes with Kanamori energy.
    SphereWorld w = makeSphereWorld(42, 4.6e9, 4, 21, nullptr);
    int quakeSites = 0, volcSites = 0, subQuakeSites = 0;
    for (const GeoSite& s : w.geoSites) {
        if (s.kind == GeoEventKind::Earthquake) {
            ++quakeSites;
            if (s.submarine) ++subQuakeSites;
        } else {
            ++volcSites;
        }
    }
    expect(quakeSites >= 4 && volcSites >= 2 && subQuakeSites >= 1,
           "mature planet extracts seismic, submarine-tsunami, and volcanic arc sites",
           double(quakeSites), double(volcSites), double(subQuakeSites));

    int seenQuakes = 0;
    double minMw = 99.0, maxMw = 0.0;
    for (int h = 0; h < 240; ++h) {
        const auto events = activeGeoEvents(w.planet, w.geoSites, w.instant.seconds + double(h) * 3600.0);
        for (const GeoEvent& ev : events) {
            if (ev.kind != GeoEventKind::Earthquake) continue;
            ++seenQuakes;
            minMw = std::min(minMw, ev.magnitude);
            maxMw = std::max(maxMw, ev.magnitude);
            expect(ev.magnitude >= 5.5 && ev.magnitude <= 9.0, "Gutenberg-Richter Mw bounded in [5.5, 9.0]", ev.magnitude);
            expect(std::abs(std::log10(ev.energyJoules) - (1.5 * ev.magnitude + 4.8)) < 1e-6,
                   "Kanamori (1977) seismic energy matches 10^(1.5 Mw + 4.8)");
        }
    }
    expect(seenQuakes > 0, "10-day scan triggers live earthquakes");

    // 4. Joyner & Boore (1981) seismic ground-motion attenuation: strong near epicenter, weaker farther away, zero before S-wave arrival.
    {
        GeoEvent eq{};
        eq.id = 0x777ULL;
        eq.kind = GeoEventKind::Earthquake;
        eq.unitDir = Vec3{1.0, 0.0, 0.0};
        eq.startSeconds = 1000.0;
        eq.durationSec = 3600.0;
        eq.magnitude = 7.2;
        const std::vector<GeoEvent> evs{eq};
        const Vec3 dirNear = normalized(Vec3{1.0, 10.0 / (PlanetRadius * 0.001), 0.0});   // ~10 km away
        const Vec3 dirMid = normalized(Vec3{1.0, 80.0 / (PlanetRadius * 0.001), 0.0});    // ~80 km away
        const Vec3 dirFar = normalized(Vec3{0.0, 1.0, 0.0});                              // ~10,000 km away
        const SeismicShaking preArrive = seismicShakingAt(evs, dirMid, 1005.0);           // S-wave needs ~22.9 s
        const SeismicShaking nearShake = seismicShakingAt(evs, dirNear, 1006.0);
        const SeismicShaking midShake = seismicShakingAt(evs, dirMid, 1026.0);
        const SeismicShaking farShake = seismicShakingAt(evs, dirFar, 1026.0);
        expect(preArrive.pgaG == 0.0 && farShake.pgaG == 0.0,
               "no seismic shaking before S-wave arrival or beyond felt range", preArrive.pgaG, farShake.pgaG);
        expect(nearShake.pgaG > 0.15 && nearShake.intensity01 > 0.5 && nearShake.pgaG > midShake.pgaG * 3.0 && midShake.pgaG > 0.01,
               "Joyner-Boore GMPE attenuates PGA strongly with epicentral distance", nearShake.pgaG, midShake.pgaG);
    }

    std::printf("  [GeoEvents] %d seismic (%d sub) + %d vents | 10d: %d quakes (M%.1f..%.1f)\n",
                quakeSites, subQuakeSites, volcSites, seenQuakes, minMw, maxMw);
}

} // namespace

void testSphereFirst() {
    checkIcoGrid();
    checkSpectralBasis();
    checkOceanGyresAndUpwelling();
    checkLithologyAndKarst();
    checkGeoEvents();
    checkSphereWorld();
    checkSphereBitDeterminism();
}
