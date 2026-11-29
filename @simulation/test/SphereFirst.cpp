// Cohesive end-to-end verification suite for the sphere-first planetary simulation (~522 lines):
// checks Hadean magma ocean, 4.6 Ga continent/ocean hypsometry, finite mass conservation (<1e-12),
// C⁰ terrain continuity, analytic noise derivatives, and T42 spectral atmosphere dynamics.
#include "core/fn/Hash.hpp"
#include "core/fn/Noise.hpp"
#include "astronomy/fn/Place.hpp"
#include "astronomy/fn/Sky.hpp"
#include "astronomy/fn/Tide.hpp"
#include "water/fn/Waves.hpp"
#include "geometry/constant/Sphere.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SpectralAir.hpp"
#include "sphere/fn/SpectralBasis.hpp"
#include "sphere/fn/SpherePlanet.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "sphere/fn/SphereTectonics.hpp"
#include "sphere/fn/StormSystems.hpp"
#include "sphere/fn/TangentAnchor.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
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

void checkSphereWorld() {
    // 1. Verify molten fast-spinning Hadean origin (t = 5 Myr): zero Voronoi, rapid rotation, magma ocean!
    const SpherePlanet hadean = evolveSpherePlanet(42, 5.0e6, 5);
    expect(hadean.mantle.dayHours < 18.0, "early Hadean Earth spins faster than present (<18 h/day)", hadean.mantle.dayHours);
    expect(hadean.surfaceWater == 0.0, "early Hadean has no condensed liquid ocean yet", hadean.surfaceWater);
    double meanMagma = 0;
    for (float m : hadean.magmaShare) meanMagma += m;
    meanMagma /= double(hadean.magmaShare.size());
    expect(meanMagma > 0.5, "early Hadean is a molten magma sphere", meanMagma);
    expect(budgetError(hadean) < 1e-12, "Hadean mass budget closed", budgetError(hadean));

    // 2. Evolve continuously from molten Hadean (0 Ga) to present Earth (4.6 Ga) with ZERO Voronoi!
    const auto t0 = std::chrono::steady_clock::now();
    SphereWorld world = makeSphereWorld(42, 4.6e9, 5, 42);
    const double buildMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

    const double err = budgetError(world.planet);
    expect(err < 1e-12, "closed felsic/basalt/sediment finite mass budget holds", err);
    expect(world.planet.ledger.differentiated > 1e18, "continents emerged via hydrated subduction from 0 initial felsic", world.planet.ledger.differentiated);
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
        const bool isSea = d > 0 && world.planet.oceanMask[size_t(c)] > 0.5f;
        if (isSea) oceanVol += d * grid.area[size_t(c)];
        else {
            landArea += grid.area[size_t(c)];
            if (d > 5.0) ++drySubSea;
        }
    }
    const double volErr = std::abs(oceanVol - world.planet.surfaceWater) / world.planet.surfaceWater;
    expect(volErr < 1e-6, "closed connected ocean volume holds", volErr);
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

    // Verify incremental small steps advance SpectralAir once cumulative elapsed >= 900 s!
    const double airT0 = world.air.timeSeconds;
    for (int s = 0; s < 20; ++s) advanceSphereWorld(world, world.instant.seconds + 60.0);
    expect(world.air.timeSeconds > airT0 + 899.0, "incremental 60s steps must advance spectral air", world.air.timeSeconds - airT0);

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

    // DREV-024: warm moist tropical ocean with zero vorticity spawns 0 hurricanes even with 6 m/s uniform wind & 0.3 cloud.
    {
        SpectralAir calm = makeSpectralAir(world.planet, 16);
        std::fill(calm.landMask.begin(), calm.landMask.end(), 0.0);
        std::fill(calm.temperature.begin(), calm.temperature.end(), 273.15 + 27.0);
        std::fill(calm.moisture.begin(), calm.moisture.end(), 20.0);
        std::fill(calm.eastWind.begin(), calm.eastWind.end(), 6.0);
        std::fill(calm.northWind.begin(), calm.northWind.end(), 0.0);
        std::fill(calm.vorticity.begin(), calm.vorticity.end(), 0.0);
        std::fill(calm.cloudCover.begin(), calm.cloudCover.end(), 0.3);
        initStormSystems(calm, world.planet);
        int zeroVortHurr = 0;
        for (const auto& sc : calm.storms) if (sc.kind == StormKind::Hurricane) ++zeroVortHurr;
        expect(zeroVortHurr == 0, "uniform warm moist ocean with zero vorticity must spawn 0 hurricanes", double(zeroVortHurr));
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
        // Water falls strictly inside the [10a, 15a] sill-jump interval: connected ocean stops at sill crest 0.0 m
        // (`oceanWet` strictly graph-connected across dry saddle), spilled 1a fills subBasin via `freshwaterLevel`,
        // total liquid volume is conserved exactly, and isolated basin stays dry (DREV-015).
        sillPlanet.freshwaterLevel.assign(size_t(g1.cells), -1e5f);
        sillPlanet.surfaceWater = 11.0 * g1.area[size_t(ocean)];
        solveSphereSeaLevel(sillPlanet);
        expect(std::abs(sillPlanet.seaLevel - 0.0) < 1e-9,
               "sub-sill overflow jump pins connected ocean seaLevel to sill crest 0.0 m", sillPlanet.seaLevel);
        expect(sillPlanet.oceanWet[size_t(ocean)] == 1 && sillPlanet.oceanWet[size_t(saddle)] == 0
                   && sillPlanet.oceanWet[size_t(subBasin)] == 0 && sillPlanet.oceanWet[size_t(isolated)] == 0,
               "sub-sill overflow jump keeps oceanWet strictly graph-connected across dry saddle");
        expect(sillPlanet.oceanMask[size_t(isolated)] == 0.0f && sillPlanet.freshwaterLevel[size_t(isolated)] < -1e4f,
               "isolated sub-sea basin stays dry in both oceanMask and freshwaterLevel");
        double totalVol = 0.0;
        for (int32_t c = 0; c < g1.cells; ++c) {
            if (sillPlanet.oceanWet[size_t(c)]) {
                totalVol += std::max(0.0, sillPlanet.seaLevel - double(sillPlanet.elevation[size_t(c)])) * g1.area[size_t(c)];
            } else if (sillPlanet.freshwaterLevel[size_t(c)] > sillPlanet.elevation[size_t(c)]) {
                totalVol += (double(sillPlanet.freshwaterLevel[size_t(c)]) - double(sillPlanet.elevation[size_t(c)])) * g1.area[size_t(c)];
            }
        }
        const double jumpErr = std::abs(totalVol - sillPlanet.surfaceWater) / sillPlanet.surfaceWater;
        expect(jumpErr < 1e-6, "sub-sill overflow jump conserves total water across connected ocean + spilled basin", jumpErr);

        // DREV-015 re-solve invariance: raising sill +1 m or reducing inventory must clear stale overflow (no 12 or 9 leak).
        auto sumModeled = [&](const SpherePlanet& sp) {
            double v = 0.0;
            for (int32_t c = 0; c < g1.cells; ++c) {
                if (sp.oceanWet[size_t(c)]) v += std::max(0.0, sp.seaLevel - double(sp.elevation[size_t(c)])) * g1.area[size_t(c)];
                else if (sp.freshwaterLevel[size_t(c)] > sp.elevation[size_t(c)])
                    v += (double(sp.freshwaterLevel[size_t(c)]) - double(sp.elevation[size_t(c)])) * g1.area[size_t(c)];
            }
            return v;
        };
        sillPlanet.elevation[size_t(saddle)] = 1.0f;
        solveSphereSeaLevel(sillPlanet);
        expect(std::abs(sumModeled(sillPlanet) - sillPlanet.surfaceWater) / sillPlanet.surfaceWater < 1e-6
                   && sillPlanet.freshwaterLevel[size_t(subBasin)] < -1e4f,
               "raising sill clears stale sea overflow from freshwaterLevel");
        sillPlanet.elevation[size_t(saddle)] = 0.0f;
        sillPlanet.surfaceWater = 11.0 * g1.area[size_t(ocean)];
        solveSphereSeaLevel(sillPlanet);
        sillPlanet.surfaceWater = 8.0 * g1.area[size_t(ocean)];
        solveSphereSeaLevel(sillPlanet);
        expect(std::abs(sumModeled(sillPlanet) - sillPlanet.surfaceWater) / sillPlanet.surfaceWater < 1e-6
                   && sillPlanet.freshwaterLevel[size_t(subBasin)] < -1e4f,
               "reducing water inventory clears stale sea overflow from freshwaterLevel");

        // DREV-015 two basins behind equal-height sills: ocean(-10)->sill1(0)->first(-3)->sill2(0)->inner(-10).
        int32_t sill2 = -1, inner = -1;
        for (uint8_t k = 0; k < g1.degree[size_t(subBasin)]; ++k) {
            const int32_t cand = g1.neighbors[size_t(subBasin)][k];
            if (cand == saddle || cand == ocean || isAdj(ocean, cand) || isAdj(saddle, cand)) continue;
            for (uint8_t j = 0; j < g1.degree[size_t(cand)]; ++j) {
                const int32_t candIn = g1.neighbors[size_t(cand)][j];
                if (candIn == subBasin || candIn == saddle || candIn == ocean
                    || isAdj(ocean, candIn) || isAdj(saddle, candIn) || isAdj(subBasin, candIn)) continue;
                sill2 = cand;
                inner = candIn;
                break;
            }
            if (inner >= 0) break;
        }
        expect(sill2 >= 0 && inner >= 0, "found 5-node chain ocean->sill1->first->sill2->inner on L1 grid");
        sillPlanet.elevation.assign(size_t(g1.cells), 100.0f);
        sillPlanet.elevation[size_t(ocean)] = -10.0f;
        sillPlanet.elevation[size_t(saddle)] = 0.0f;
        sillPlanet.elevation[size_t(subBasin)] = -3.0f;
        sillPlanet.elevation[size_t(sill2)] = 0.0f;
        sillPlanet.elevation[size_t(inner)] = -10.0f;
        sillPlanet.surfaceWater = 11.0 * g1.area[size_t(ocean)];
        solveSphereSeaLevel(sillPlanet);
        expect(sillPlanet.freshwaterLevel[size_t(subBasin)] > -2.5f && sillPlanet.freshwaterLevel[size_t(inner)] < -1e4f,
               "sill overflow fills nearer basin first before crossing a second equal-height sill",
               sillPlanet.freshwaterLevel[size_t(subBasin)], sillPlanet.freshwaterLevel[size_t(inner)]);

        // DREV-015 secondary lower sill (-1 m): ocean(-10)->sill1(0)->first(-3)->sill2(-1)->inner(-10), V=11a.
        sillPlanet.elevation[size_t(sill2)] = -1.0f;
        solveSphereSeaLevel(sillPlanet);
        expect(sillPlanet.freshwaterLevel[size_t(subBasin)] > -2.5f && sillPlanet.freshwaterLevel[size_t(inner)] < -1e4f,
               "sill overflow fills nearer basin up to -2 m before crossing lower secondary sill at -1 m",
               sillPlanet.freshwaterLevel[size_t(subBasin)], sillPlanet.freshwaterLevel[size_t(inner)]);

        // DREV-015 preexisting lower fluvial lake (-4.5 m & -2.5 m) must receive FULL +1a overflow AND restore on re-solve.
        sillPlanet.elevation.assign(size_t(g1.cells), 100.0f);
        sillPlanet.elevation[size_t(ocean)] = -10.0f;
        sillPlanet.elevation[size_t(saddle)] = 0.0f;
        sillPlanet.elevation[size_t(subBasin)] = -5.0f;
        sillPlanet.freshwaterLevel.assign(size_t(g1.cells), -1e5f);
        sillPlanet.seaOverflowMask.assign(size_t(g1.cells), 0);
        sillPlanet.freshwaterLevel[size_t(subBasin)] = -4.5f;
        sillPlanet.surfaceWater = 11.0 * g1.area[size_t(ocean)];
        solveSphereSeaLevel(sillPlanet);
        const double expectedRise45 = -4.5 + g1.area[size_t(ocean)] / g1.area[size_t(subBasin)];
        expect(std::abs(double(sillPlanet.freshwaterLevel[size_t(subBasin)]) - expectedRise45) < 1e-3,
               "overflow adds full +1a volume on top of preexisting -4.5 m lake",
               sillPlanet.freshwaterLevel[size_t(subBasin)], expectedRise45);
        sillPlanet.surfaceWater = 8.0 * g1.area[size_t(ocean)];
        solveSphereSeaLevel(sillPlanet);
        expect(std::abs(sillPlanet.freshwaterLevel[size_t(subBasin)] - (-4.5f)) < 1e-4f,
               "re-solve restores preexisting lower fluvial lake (-4.5 m) instead of wiping it",
               sillPlanet.freshwaterLevel[size_t(subBasin)]);
        sillPlanet.freshwaterLevel[size_t(subBasin)] = -2.5f;
        sillPlanet.surfaceWater = 11.0 * g1.area[size_t(ocean)];
        solveSphereSeaLevel(sillPlanet);
        const double expectedRise25 = -2.5 + g1.area[size_t(ocean)] / g1.area[size_t(subBasin)];
        expect(std::abs(double(sillPlanet.freshwaterLevel[size_t(subBasin)]) - expectedRise25) < 1e-3,
               "overflow adds full +1a volume on top of preexisting -2.5 m lake",
               sillPlanet.freshwaterLevel[size_t(subBasin)], expectedRise25);

        // DREV-015 already-full first basin (0.0 m lake) must pass +1a overflow through sill2 into second basin!
        sillPlanet.elevation.assign(size_t(g1.cells), 100.0f);
        sillPlanet.elevation[size_t(ocean)] = -10.0f;
        sillPlanet.elevation[size_t(saddle)] = 0.0f;
        sillPlanet.elevation[size_t(subBasin)] = -5.0f;
        sillPlanet.elevation[size_t(sill2)] = 0.0f;
        sillPlanet.elevation[size_t(inner)] = -5.0f;
        sillPlanet.freshwaterLevel.assign(size_t(g1.cells), -1e5f);
        sillPlanet.seaOverflowMask.assign(size_t(g1.cells), 0);
        sillPlanet.freshwaterLevel[size_t(subBasin)] = 0.0f;
        sillPlanet.surfaceWater = 11.0 * g1.area[size_t(ocean)];
        solveSphereSeaLevel(sillPlanet);
        const double expectedInner = -5.0 + g1.area[size_t(ocean)] / g1.area[size_t(inner)];
        expect(std::abs(double(sillPlanet.freshwaterLevel[size_t(inner)]) - expectedInner) < 1e-3,
               "already-full preexisting first basin passes +1a overflow into second basin",
               sillPlanet.freshwaterLevel[size_t(inner)], expectedInner);

        // DREV-015: when preexisting lake leaves LESS room below sill than overflowExcess (and no downstream basin),
        // breached basin must merge into ocean and raise seaLevel > 0 with 100% total liquid conservation (zero dropped water)!
        for (float initFw : {-0.5f, 0.0f}) {
            sillPlanet.elevation.assign(size_t(g1.cells), 100.0f);
            sillPlanet.elevation[size_t(ocean)] = -10.0f;
            sillPlanet.elevation[size_t(saddle)] = 0.0f;
            sillPlanet.elevation[size_t(subBasin)] = -5.0f;
            sillPlanet.freshwaterLevel.assign(size_t(g1.cells), -1e5f);
            sillPlanet.seaOverflowMask.assign(size_t(g1.cells), 0);
            sillPlanet.freshwaterLevel[size_t(subBasin)] = initFw;
            const double preLake = (double(initFw) - (-5.0)) * g1.area[size_t(subBasin)];
            sillPlanet.surfaceWater = 11.0 * g1.area[size_t(ocean)];
            solveSphereSeaLevel(sillPlanet);
            const double totalWater = sumModeled(sillPlanet);
            const double expectedTotal = sillPlanet.surfaceWater + preLake;
            expect(sillPlanet.seaLevel > 0.0 && sillPlanet.oceanWet[size_t(subBasin)] == 1
                       && std::abs(totalWater - expectedTotal) / expectedTotal < 1e-9,
                   "overflow exceeding remaining room above preexisting lake merges basin and raises seaLevel with 100% volume conservation",
                   sillPlanet.seaLevel, totalWater / expectedTotal);
        }

        // DREV-074: deep authoritative enclosed lake (-420 m over -534 m bed, > 85 m deep) stays visible in sampleSphereTerrain!
        {
            SpherePlanet deepP = world.planet;
            const IcoGrid& dg = *deepP.grid;
            const int32_t ctr = 0;
            deepP.elevation.assign(size_t(dg.cells), 100.0f);
            deepP.elevation[size_t(ctr)] = -534.0f;
            deepP.oceanWet.assign(size_t(dg.cells), 0);
            deepP.oceanMask.assign(size_t(dg.cells), 0.0f);
            deepP.freshwaterLevel.assign(size_t(dg.cells), -1e5f);
            deepP.freshwaterLevel[size_t(ctr)] = -420.0f;
            for (uint8_t k = 0; k < dg.degree[size_t(ctr)]; ++k) {
                const int32_t nb = dg.neighbors[size_t(ctr)][k];
                deepP.elevation[size_t(nb)] = -534.0f;
                deepP.freshwaterLevel[size_t(nb)] = -420.0f;
            }
            const SphereTerrainColumn dcol = sampleSphereTerrain(deepP, dg.centre[size_t(ctr)]);
            expect(std::abs(dcol.freshwaterLevel - (-420.0)) < 1.0,
                   "deep enclosed lake (> 85 m deep) must remain visible in sampleSphereTerrain",
                   dcol.freshwaterLevel);
        }

        // DREV-015 nested chain & Y-fork at secondary sills (-1 m) on L2 grid: zero floating sills, 100% mass closure.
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
            // Build chain: O(-10) -> S1(0) -> A(-3) -> S2(-1) -> B(-4) -> S3(-1) -> C(-10).
            const int32_t O = 0;
            const int32_t S1 = g2.neighbors[size_t(O)][0];
            const int32_t A = pickNext(S1, {O, S1});
            const int32_t S2 = pickNext(A, {O, S1, A});
            const int32_t B = pickNext(S2, {O, S1, A, S2});
            const int32_t S3 = pickNext(B, {O, S1, A, S2, B});
            const int32_t C = pickNext(S3, {O, S1, A, S2, B, S3});
            expect(A >= 0 && S2 >= 0 && B >= 0 && S3 >= 0 && C >= 0, "found 7-node chain on L2 grid");
            l2.elevation.assign(size_t(g2.cells), 100.0f);
            l2.felsic.resize(size_t(g2.cells));
            for (int32_t c = 0; c < g2.cells; ++c) l2.felsic[size_t(c)] = 10000.0 * g2.area[size_t(c)];
            l2.felsic[size_t(O)] = 8000.0 * g2.area[size_t(O)];
            l2.elevation[size_t(O)] = -10.0f;
            l2.elevation[size_t(S1)] = 0.0f;
            l2.elevation[size_t(A)] = -3.0f;
            l2.elevation[size_t(S2)] = -1.0f;
            l2.elevation[size_t(B)] = -4.0f;
            l2.elevation[size_t(S3)] = -1.0f;
            l2.elevation[size_t(C)] = -10.0f;
            l2.surfaceWater = 10.0 * g2.area[size_t(O)] + 2.0 * g2.area[size_t(A)]
                            + 3.0 * g2.area[size_t(B)] + 8.5 * g2.area[size_t(C)];
            solveSphereSeaLevel(l2);
            double vol = 0.0;
            for (int32_t c = 0; c < g2.cells; ++c) {
                if (l2.oceanWet[size_t(c)]) vol += std::max(0.0, l2.seaLevel - double(l2.elevation[size_t(c)])) * g2.area[size_t(c)];
                else if (l2.freshwaterLevel[size_t(c)] > l2.elevation[size_t(c)])
                    vol += (double(l2.freshwaterLevel[size_t(c)]) - double(l2.elevation[size_t(c)])) * g2.area[size_t(c)];
            }
            expect(std::abs(vol - l2.surfaceWater) / l2.surfaceWater < 1e-6
                       && l2.freshwaterLevel[size_t(S2)] < -1e4f && l2.freshwaterLevel[size_t(S3)] < -1e4f
                       && std::abs(l2.freshwaterLevel[size_t(C)] - (-1.5f)) < 1e-3f,
                   "nested secondary-sill chain keeps sills dry and fills C to -1.5 m",
                   l2.freshwaterLevel[size_t(S2)], l2.freshwaterLevel[size_t(C)]);

            // Y-fork: A(-3) -> S2(-1) -> B(-4) AND A(-3) -> S2b(-1) -> D(-6).
            const int32_t S2b = pickNext(A, {O, S1, A, S2, B});
            const int32_t D = pickNext(S2b, {O, S1, A, S2, B, S2b});
            expect(S2b >= 0 && D >= 0, "found Y-fork branches on L2 grid");
            l2.elevation.assign(size_t(g2.cells), 100.0f);
            l2.elevation[size_t(O)] = -10.0f;
            l2.elevation[size_t(S1)] = 0.0f;
            l2.elevation[size_t(A)] = -3.0f;
            l2.elevation[size_t(S2)] = -1.0f;
            l2.elevation[size_t(B)] = -4.0f;
            l2.elevation[size_t(S2b)] = -1.0f;
            l2.elevation[size_t(D)] = -6.0f;
            l2.surfaceWater = 10.0 * g2.area[size_t(O)] + 2.0 * g2.area[size_t(A)]
                            + 3.0 * g2.area[size_t(B)] + 3.0 * g2.area[size_t(D)];
            solveSphereSeaLevel(l2);
            vol = 0.0;
            for (int32_t c = 0; c < g2.cells; ++c) {
                if (l2.oceanWet[size_t(c)]) vol += std::max(0.0, l2.seaLevel - double(l2.elevation[size_t(c)])) * g2.area[size_t(c)];
                else if (l2.freshwaterLevel[size_t(c)] > l2.elevation[size_t(c)])
                    vol += (double(l2.freshwaterLevel[size_t(c)]) - double(l2.elevation[size_t(c)])) * g2.area[size_t(c)];
            }
            expect(std::abs(vol - l2.surfaceWater) / l2.surfaceWater < 1e-6
                       && l2.freshwaterLevel[size_t(S2)] < -1e4f && l2.freshwaterLevel[size_t(S2b)] < -1e4f
                       && l2.freshwaterLevel[size_t(B)] > -2.5f && l2.freshwaterLevel[size_t(D)] > -2.5f
                       && std::abs(l2.freshwaterLevel[size_t(B)] - l2.freshwaterLevel[size_t(D)]) < 1e-3f,
                   "secondary-sill Y-fork conserves 100% of water symmetrically across both sibling branches",
                   vol / l2.surfaceWater, l2.freshwaterLevel[size_t(D)]);

            // Symmetric Y-fork: B(-4) & D(-4) behind equal sills S2(-1) & S2b(-1) split partial overflow evenly
            // AND produce identical levels after cyclically rotating A's neighbor list (DREV-015).
            l2.elevation[size_t(D)] = -4.0f;
            l2.surfaceWater = 10.0 * g2.area[size_t(O)] + 2.0 * g2.area[size_t(A)] + 1.0 * g2.area[size_t(B)];
            solveSphereSeaLevel(l2);
            const float levelB = l2.freshwaterLevel[size_t(B)];
            const float levelD = l2.freshwaterLevel[size_t(D)];
            expect(std::abs(levelB - levelD) < 1e-3f && levelB > -3.8f,
                   "symmetric Y-fork behind equal sills fills both branches equally (order-invariant)",
                   levelB, levelD);
            IcoGrid rotatedGrid = g2;
            const uint8_t degA = rotatedGrid.degree[size_t(A)];
            std::rotate(rotatedGrid.neighbors[size_t(A)].begin(),
                        rotatedGrid.neighbors[size_t(A)].begin() + 1,
                        rotatedGrid.neighbors[size_t(A)].begin() + degA);
            SpherePlanet l2Rot = l2;
            l2Rot.grid = std::make_shared<const IcoGrid>(std::move(rotatedGrid));
            solveSphereSeaLevel(l2Rot);
            expect(std::abs(l2Rot.freshwaterLevel[size_t(B)] - levelB) < 1e-5f
                       && std::abs(l2Rot.freshwaterLevel[size_t(D)] - levelD) < 1e-5f,
                   "symmetric Y-fork is invariant to cyclic permutation of neighbor order",
                   l2Rot.freshwaterLevel[size_t(B)], l2Rot.freshwaterLevel[size_t(D)]);
        }
    }

    // DREV-013: a +96 h calendar jump caught up incrementally produces identical hourly steps & final state as 96 x +1 h.
    {
        SphereWorld hourly = world;
        SphereWorld jumped = world;
        const double tStart = world.instant.seconds;
        for (int h = 1; h <= 96; ++h) advanceSphereWorld(hourly, tStart + double(h) * 3600.0);
        const double target = tStart + 96.0 * 3600.0;
        advanceSphereWorld(jumped, target);
        const double firstLag = target - jumped.air.timeSeconds;
        expect(firstLag > 3600.0, "large +96h jump reports genuine intermediate remaining lag", firstLag);
        int iters = 1;
        while (target - jumped.air.timeSeconds >= 900.0 && iters < 64) {
            advanceSphereWorld(jumped, target);
            ++iters;
        }
        expect(std::abs(jumped.air.timeSeconds - hourly.air.timeSeconds) < 1e-6,
               "caught-up +96h jump finishes at exact target time", jumped.air.timeSeconds - hourly.air.timeSeconds);
        double maxTDiff = 0.0, maxCDiff = 0.0;
        for (size_t i = 0; i < hourly.air.temperature.size(); ++i) {
            maxTDiff = std::max(maxTDiff, std::abs(hourly.air.temperature[i] - jumped.air.temperature[i]));
            maxCDiff = std::max(maxCDiff, std::abs(hourly.air.cloudCover[i] - jumped.air.cloudCover[i]));
        }
        expect(maxTDiff < 1e-12 && maxCDiff < 1e-12,
               "caught-up +96h jump matches 96 x +1h temperature and cloud cover bit-for-bit", maxTDiff, maxCDiff);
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

        // DREV-017 continuity: crossing a 3600 s parent stepStormSystems boundary in 1 ms moves funnel < 1 m (not 42 km!).
        SpectralAir airCopy = world.air;
        airCopy.storms.clear();
        StormCell liveSc = sc;
        liveSc.centerTime = airCopy.timeSeconds;
        liveSc.steerVel = anchorAt(liveSc.center).east * 11.7;
        airCopy.storms.push_back(liveSc);
        // Pick a timestamp inside an active tornado cycle right at a 3600 s step boundary.
        double tCross = airCopy.timeSeconds + 3600.0;
        for (int k = 0; k < 10; ++k) {
            if (sampleSupercellTornado(airCopy.storms[0], tCross - 0.001).active) break;
            stepStormSystems(airCopy, world.planet, 3600.0, tCross);
            airCopy.timeSeconds = tCross;
            tCross += 3600.0;
        }
        const SupercellTornado beforeStep = sampleSupercellTornado(airCopy.storms[0], tCross - 0.001);
        expect(beforeStep.active, "found active tornado right before 3600 s step boundary");
        stepStormSystems(airCopy, world.planet, 3600.0, tCross);
        airCopy.timeSeconds = tCross;
        const SupercellTornado afterStep = sampleSupercellTornado(airCopy.storms[0], tCross);
        expect(afterStep.active, "tornado remains active right after 3600 s step boundary");
        const double jumpM = std::acos(std::clamp(dot(beforeStep.unitPos, afterStep.unitPos), -1.0, 1.0)) * PlanetRadius;
        expect(jumpM < 1.0, "tornado must not teleport across 3600 s parent step boundary", jumpM);

        // DREV-017 decaying intensity continuity: crossing 0.25 intensity across a 3600 s step must not snap to 0 in 1 ms.
        StormCell decaySc = sc;
        decaySc.centerTime = airCopy.timeSeconds;
        decaySc.intensity = 0.27;
        decaySc.intensityTarget = 0.0;
        decaySc.intensityRate = 1.0 / (0.25 * 86400.0);
        decaySc.steerVel = anchorAt(decaySc.center).east * 8.0;
        airCopy.storms.assign(1, decaySc);
        const double tDecayEnd = airCopy.timeSeconds + 3600.0;
        const SupercellTornado preDecay = sampleSupercellTornado(airCopy.storms[0], tDecayEnd - 0.001);
        stepStormSystems(airCopy, world.planet, 3600.0, tDecayEnd);
        airCopy.timeSeconds = tDecayEnd;
        const SupercellTornado postDecay = sampleSupercellTornado(airCopy.storms[0], tDecayEnd);
        expect(std::abs(postDecay.strength - preDecay.strength) < 1e-3,
               "decaying tornado strength must be C0 continuous across 3600 s boundary",
               preDecay.strength, postDecay.strength);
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

    const GlobeMeshData mesh = buildGlobeMesh(world);
    const size_t expectedTris = grid.level <= 6 ? grid.triangles.size() * 4 : grid.triangles.size();
    expect(mesh.indices.size() == expectedTris * 3, "globe mesh index count");
    std::printf("  [SphereFirst] L5 4.6 Gyr + T42 spin-up: %.1f ms (land %.1f%%, sea %.1f m, budgetErr %.1e) | +4d T42 air: %.1f ms\n",
                buildMs, landShare * 100.0, world.planet.seaLevel, err, airMs);
}

} // namespace

void testSphereFirst() {
    checkIcoGrid();
    checkSpectralBasis();
    checkSphereWorld();
}
