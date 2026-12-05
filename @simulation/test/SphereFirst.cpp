// End-to-end spherical world suite (1393 lines). The shared fixture exercises geology through gameplay queries.
// checks Hadean magma ocean, 4.6 Ga continent/ocean hypsometry, finite mass conservation (<1e-12),
// C⁰ terrain continuity, analytic noise derivatives, and T42 spectral atmosphere dynamics.
#include "planet/fn/SurfaceContext.hpp"
#include "core/fn/Hash.hpp"
#include "petrology/constant/Silicate.hpp"
#include "terrain/fn/Terrain.hpp"
#include "core/fn/Noise.hpp"
#include "core/service/Workers.hpp"
#include "astronomy/fn/Place.hpp"
#include "astronomy/fn/Sky.hpp"
#include "astronomy/fn/Tide.hpp"
#include "water/fn/Waves.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Water.hpp"
#include "seismology/fn/GeoEvents.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/fn/GlobeMesh.hpp"
#include "weather/fn/SpectralAir.hpp"
#include "spectral/fn/SpectralBasis.hpp"
#include "tectonics/fn/Crust.hpp"
#include "tectonics/fn/CrustTransport.hpp"
#include "magmatism/fn/HeatPipes.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/Ocean.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "petrology/fn/MagmaComposition.hpp"
#include "petrology/fn/MeltHeat.hpp"
#include "planet/fn/PlanetEvolution.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "tectonics/fn/Tectonics.hpp"
#include "weather/fn/Climate.hpp"
#include "weather/fn/StormSystems.hpp"
#include "geometry/fn/TangentAnchor.hpp"
#include "hydrology/fn/Rivers.hpp"
#include "channels/type/RiverWater.hpp"
#include "volcanism/fn/VolcanicTerrain.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include "tectonics/fn/ElasticThickness.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "ocean/fn/SeaLevel.hpp"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numbers>

using namespace derivean;
using namespace derivean::planet;

namespace {

void expect(bool ok, const char* msg, double a = 0, double b = 0, double c = 0) {
    if (ok) return;
    std::fprintf(stderr, "SphereFirst FAILED: %s (%.6g, %.6g, %.6g)\n", msg, a, b, c);
    std::exit(1);
}

void runSeaLevel(Planet& planet, bool calculateTides = true) {
    ocean::solveSeaLevel({
        *planet.grid, planet.topography.elevation, planet.ocean,
        {planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel, planet.hydrology.freshwaterVolume},
        planet.riverWater ? planet.riverWater->volumeM3 : 0.0, planet.ledger.waterInventory,
        planet.crust.primordialMafic.empty() ? std::span<const double>(planet.crust.felsic) : std::span<const double>{}}, calculateTides);
}

void runOcean(Planet& planet) {
    std::vector<double> lavaVol;
    if (!planet.crust.magmaticCrust.empty()) {
        lavaVol.resize(planet.crust.magmaticCrust.size());
        for (size_t i = 0; i < lavaVol.size(); ++i) lavaVol[i] = planet.crust.magmaticCrust[i].lava.volume;
    }
    ocean::solveOcean({
        .grid = *planet.grid, .elevation = planet.topography.elevation, .ocean = planet.ocean,
        .freshwaterLevel = planet.hydrology.freshwaterLevel, .precipitation = planet.climate.precipitation,
        .magmaShare = planet.crust.magmaShare, .lavaVolumeM3 = lavaVol,
        .timeYears = planet.time, .omega = planet.mantle.omega,
        .surfaceKelvin = planet.climate.surfaceKelvin, .boilingKelvin = planet.state.boilingKelvin,
        .surfacePressurePa = planet.state.surfacePressurePa,
        .dryGases = {planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5},
    });
}

void checkIcoGrid() {
    for (int level : {0, 2, 4, 5}) {
        const grid::IcoGrid grid = grid::makeIcoGrid(level);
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
        const double sphereArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
        expect(std::abs(totalArea - sphereArea) / sphereArea < 1e-10, "Voronoi areas sum to 4piR^2", totalArea / sphereArea);

        // Strict orthogonality: dual Voronoi edge (triB - triA) is perpendicular to primal chord (right - left).
        double maxOrtho = 0;
        for (const grid::IcoEdge& e : grid.edges) {
            const geometry::Vec3 primal = normalized(grid.centre[size_t(e.right)] - grid.centre[size_t(e.left)]);
            const geometry::Vec3 dual = normalized(grid.triangles[size_t(e.triB)].circumcentre - grid.triangles[size_t(e.triA)].circumcentre);
            maxOrtho = std::max(maxOrtho, std::abs(dot(primal, dual)));
            expect(e.weight > 0, "positive edge conductance");
        }
        expect(maxOrtho < 1e-12, "primal and dual edges strictly orthogonal", maxOrtho);
    }

    // locateCell & locateTriangle exactness on 500 pseudo-random directions on S² at level 4 (2,562 cells).
    const grid::IcoGrid grid = grid::makeIcoGrid(4);
    for (int s = 0; s < 500; ++s) {
        const double z = 2.0 * core::unit(core::hash(0x1234ULL, s, 1)) - 1.0;
        const double phi = 2.0 * std::numbers::pi * core::unit(core::hash(0x1234ULL, s, 2));
        const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
        const geometry::Vec3 dir{r * std::cos(phi), r * std::sin(phi), z};
        const int32_t got = grid::locateCell(grid, dir);
        int32_t brute = 0;
        double best = dot(dir, grid.centre[0]);
        for (int32_t i = 1; i < grid.cells; ++i) {
            const double d = dot(dir, grid.centre[size_t(i)]);
            if (d > best) best = d, brute = i;
        }
        expect(got == brute, "locateCell matches global argmax", s, got, brute);

        const grid::TriangleSample tri = grid::locateTriangle(grid, dir, got);
        const double wSum = tri.w[0] + tri.w[1] + tri.w[2];
        expect(std::abs(wSum - 1.0) < 1e-12, "barycentric sum = 1", wSum);
        expect(tri.w[0] >= 0 && tri.w[1] >= 0 && tri.w[2] >= 0, "barycentric non-negative");
        const geometry::Vec3 recon = normalized(grid.centre[size_t(tri.v[0])] * tri.w[0] +
                                      grid.centre[size_t(tri.v[1])] * tri.w[1] +
                                      grid.centre[size_t(tri.v[2])] * tri.w[2]);
        expect(length(recon - dir) < 1e-10, "triangle barycentric reconstruction exact", length(recon - dir));
    }
}

void checkSpectralBasis() {
    const spectral::SpectralBasis b = spectral::makeSpectralBasis(21);
    double wSum = 0;
    for (double w : b.weight) wSum += w;
    expect(std::abs(wSum - 2.0) < 1e-13, "Gauss-Legendre weights sum to 2", wSum);

    // Round-trip test for a combination of spherical harmonics up to degree 15.
    std::vector<double> specRe(size_t(b.modes), 0.0), specIm(size_t(b.modes), 0.0);
    specRe[size_t(spectral::spectralMode(21, 0, 0))] = 1.5;
    specRe[size_t(spectral::spectralMode(21, 1, 0))] = -2.0;
    specRe[size_t(spectral::spectralMode(21, 4, 2))] = 0.7;
    specIm[size_t(spectral::spectralMode(21, 4, 2))] = -0.35;
    specRe[size_t(spectral::spectralMode(21, 15, 7))] = 0.12;
    specIm[size_t(spectral::spectralMode(21, 15, 7))] = 0.28;

    std::vector<double> grid, backRe, backIm;
    spectral::toGrid(b, specRe, specIm, grid);
    spectral::toSpectral(b, grid, backRe, backIm);
    double maxErr = 0;
    for (int k = 0; k < b.modes; ++k) {
        maxErr = std::max(maxErr, std::abs(specRe[size_t(k)] - backRe[size_t(k)]));
        maxErr = std::max(maxErr, std::abs(specIm[size_t(k)] - backIm[size_t(k)]));
    }
    expect(maxErr < 1e-12, "spectral round-trip exact to 1e-12", maxErr);

    // Analytic curl check: ψ = -√3 * sin(lat) (mode l=1, m=0 with coeff -1.0) → u = +√3/R * cos(lat), v = 0.
    std::vector<double> psiRe(size_t(b.modes), 0.0), psiIm(size_t(b.modes), 0.0);
    psiRe[size_t(spectral::spectralMode(21, 1, 0))] = -1.0 * geometry::PlanetRadius;   // scale by R so u = √3 * cos(lat)
    std::vector<double> u, v;
    spectral::windFromStream(b, psiRe, psiIm, u, v);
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

void checkWeatherSteps(const World& world) {
    const auto sameWeather = [](const weather::SpectralAir& a, const weather::SpectralAir& b) {
        return a.timeSeconds == b.timeSeconds && a.temperature == b.temperature && a.cloudCover == b.cloudCover
            && a.moisture == b.moisture && a.precipitation == b.precipitation
            && a.eastWind == b.eastWind && a.northWind == b.northWind
            && a.lakeWaterKg == b.lakeWaterKg && a.stormRng == b.stormRng
            && a.waterLedger.oceanMassKg == b.waterLedger.oceanMassKg;
    };
    const double start = world.instant.seconds;
    const double airStart = world.air.timeSeconds;
    const double shortTarget = start + 4070.0;
    World single = world;
    World irregular = world;
    advanceWorld(single, shortTarget);
    for (double elapsed : {43.0, 611.0, 1272.0, 1777.0, 2567.0, 3100.0, 4070.0})
        advanceWorld(irregular, start + elapsed);
    expect(sameWeather(single.air, irregular.air), "irregular calendar updates give the same weather as a single jump");
    expect(single.air.timeSeconds == airStart + 3600.0 && single.instant.seconds == shortTarget,
           "weather keeps a partial interval on the calendar", shortTarget - single.air.timeSeconds);
    advanceWorld(single, shortTarget);
    expect(sameWeather(single.air, irregular.air), "repeating the target cannot advance a partial weather interval");

    // A long jump leaves real work pending, and catching up consumes the same intervals as hourly updates.
    World hourly = world;
    World jumped = world;
    for (int h = 1; h <= 96; ++h) advanceWorld(hourly, start + double(h) * 3600.0);
    const double target = start + 96.0 * 3600.0;
    advanceWorld(jumped, target, 3);
    expect(jumped.air.timeSeconds == airStart + 3 * 900.0,
           "catch-up respects the per-call budget", jumped.air.timeSeconds - airStart);
    for (int i = 0; i < 64 && target - jumped.air.timeSeconds >= 900.0; ++i)
        advanceWorld(jumped, target);
    expect(sameWeather(hourly.air, jumped.air) && target - jumped.air.timeSeconds < 900.0,
           "caught-up calendar jump matches hourly updates and retains only a partial interval", target - jumped.air.timeSeconds);
}

void checkSphereWorld() {
    const petrology::MeltHeat freshlyErupted{1450.0, 1450.0, 1450.0, 0.0};
    constexpr double solidus = 1250.0;
    const auto still = petrology::coolMelt(freshlyErupted, 2.0, solidus, {}, 120.0);
    const auto wetWind = petrology::coolMelt(freshlyErupted, 2.0, solidus, {.windMps = 12.0, .rainMps = 0.000008}, 120.0);
    const auto flooded = petrology::coolMelt(freshlyErupted, 2.0, solidus, {.waterDepthM = 3.0}, 120.0);
    const auto icy = petrology::coolMelt(freshlyErupted, 2.0, solidus, {.groundKelvin = 259.0, .iceDepthM = 0.35}, 120.0);
    expect(still.heat.surfaceKelvin < solidus && still.heat.coreKelvin > solidus &&
           still.heat.baseKelvin > still.heat.surfaceKelvin && still.groundHeatJm2 > 0.0,
           "a radiating crust freezes above the still-mobile core while the base conducts into solid ground", still.heat.surfaceKelvin);
    expect(wetWind.heat.surfaceKelvin < still.heat.surfaceKelvin && flooded.heat.baseKelvin < still.heat.baseKelvin,
           "weather cools the upper skin and immersion accelerates quenching beneath it", flooded.heat.baseKelvin);
    expect(icy.heat.baseKelvin < icy.heat.coreKelvin && icy.iceMeltM > 0.0 && icy.iceMeltM < 0.35 && icy.groundHeatJm2 == 0.0,
           "ice melts at the basal interface and still screens the rock while its finite thickness lasts", icy.iceMeltM);
    expect(std::abs(petrology::temperatureOfMelt(petrology::meltEnthalpy(1375.0, solidus), solidus) - 1375.0) < 1e-9 &&
           std::abs(petrology::meltCrustDepth(3600.0) - 2.0 * petrology::meltCrustDepth(900.0)) < 1e-12,
           "enthalpy inverts through the crystallization range and a conduction-limited crust grows with square root of age");

    // Verify the molten initial world has no rigid relief.
    const planet::Planet yearZero = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(4, 4, 6));
    double maxZeroSlope = 0.0;
    for (int i = 0; i < 64; ++i) {
        const geometry::Vec3 dir = yearZero.grid->centre[size_t(i * (yearZero.grid->cells / 64))];
        const terrain::TerrainColumn col = terrain::sampleTerrain(planet::planetTerrainContext(yearZero), dir);
        maxZeroSlope = std::max(maxZeroSlope, col.slope);
    }
    expect(maxZeroSlope < 0.02 && !yearZero.tectonics.nucleated && tectonics::rockBudgetError(planet::planetRockBudgetInput(yearZero)) < 1e-12,
           "Year 0 liquid magma ocean is a smooth equipotential sphere without rigid mountains or canyons",
           maxZeroSlope, tectonics::rockBudgetError(planet::planetRockBudgetInput(yearZero)));

    // The early planet has a solid lid and a settled ocean. Its climate can
    // vary with gas transfer, ocean basins and the radiative energy balance.
    const planet::Planet earlyOcean = evolvePlanet(42, 100.0e6, grid::PlanetaryGridSpec::fromLevels(4, 4, 6));
    bool wetEarly = false;
    for (size_t i = 0; i < earlyOcean.ocean.oceanWet.size(); ++i) {
        if (!earlyOcean.ocean.oceanWet[i]) continue;
        const double seaTemperature = earlyOcean.ocean.seaSurfaceTemp[i];
        expect(seaTemperature > 0.0 && seaTemperature <= earlyOcean.state.boilingKelvin + 1.0e-4 &&
               earlyOcean.ocean.seaIce[i] >= 0.0f && earlyOcean.ocean.seaIce[i] <= 1.0f,
               "early marine temperatures and ice respect the liquid phase bounds", seaTemperature);
        wetEarly = true;
    }
    expect(earlyOcean.tectonics.nucleated && earlyOcean.ocean.surfaceWater > 0.0 && wetEarly
               && earlyOcean.state.landFlora == 0.0 && earlyOcean.state.oxygenBar < 0.01
               && tectonics::rockBudgetError(planet::planetRockBudgetInput(earlyOcean)) < 1e-12,
           "100 Myr Hadean world has a solid lid, connected liquid ocean and abiotic atmosphere",
           earlyOcean.ocean.surfaceWater, earlyOcean.state.lithosphereM);

    // Compare the thermal solver across two resolutions of the initial cooling transient.
    {
        planet::Planet coarse = yearZero;
        planet::Planet fine = yearZero;
        stepPlanetaryState(coarse, 100.0e6);
        for (int k = 0; k < 1000; ++k) {
            stepPlanetaryState(fine, 1.0e5);
            fine.time += 1.0e5;
        }
        const double tempDiff = std::abs(coarse.climate.surfaceKelvin - fine.climate.surfaceKelvin);
        const double co2Rel = std::abs(coarse.state.co2Bar - fine.state.co2Bar) / std::max(coarse.state.co2Bar, 1e-6);
        const double mantleDiff = std::abs(coarse.state.mantlePotentialKelvin - fine.state.mantlePotentialKelvin);
        expect(tempDiff < 2.5 && co2Rel < 0.05 && mantleDiff < 20.0,
               "both thermal resolutions reach the same cooled regime", tempDiff, co2Rel, mantleDiff);
    }

    // Verify 1.5 Gyr Proterozoic world: thick lithosphere ignited tectonics, still anoxic & barren of land plants!
    const planet::Planet protero = evolvePlanet(42, 1.5e9, grid::PlanetaryGridSpec::fromLevels(4, 4, 6));
    expect(protero.tectonics.nucleated && protero.ledger.differentiated > 0.0
               && protero.state.landFlora < 0.05 && tectonics::rockBudgetError(planet::planetRockBudgetInput(protero)) < 1e-12,
           "1.5 Gyr world has active plate tectonics and continents while remaining barren of terrestrial flora",
           protero.state.oxygenBar, protero.state.landFlora);

    const planet::Planet& hadean = yearZero;
    expect(hadean.mantle.dayHours < 18.0, "early Hadean Earth spins faster than present (<18 h/day)", hadean.mantle.dayHours);
    expect(hadean.ocean.surfaceWater == 0.0, "early Hadean has no condensed liquid ocean yet", hadean.ocean.surfaceWater);
    double hadeanMaxCur = 0.0;
    for (const geometry::Vec3& v : hadean.ocean.oceanCurrent) hadeanMaxCur = std::max(hadeanMaxCur, length(v));
    expect(hadeanMaxCur == 0.0, "Hadean ocean-free planet has zero ocean currents", hadeanMaxCur);
    double meanMagma = 0;
    for (float m : hadean.crust.magmaShare) meanMagma += m;
    meanMagma /= double(hadean.crust.magmaShare.size());
    expect(meanMagma > 0.5, "early Hadean is a molten magma sphere", meanMagma);
    expect(hadean.primitiveSilicaMassFraction == petrology::seedPrimitiveSilica(42) &&
           hadean.primitiveSilicaMassFraction != petrology::seedPrimitiveSilica(43),
           "primordial composition is fixed by the world's seed", hadean.primitiveSilicaMassFraction);
    expect(petrology::primordialMeltSilica(hadean.primitiveSilicaMassFraction, 1.0) == hadean.primitiveSilicaMassFraction &&
           petrology::primordialMeltSilica(hadean.primitiveSilicaMassFraction, 0.5) > hadean.primitiveSilicaMassFraction,
           "full melting preserves the bulk composition while residual melt gains silica");
    const geometry::Vec3 primordialDirection = hadean.grid->centre.front();
    const auto primordial = terrain::sampleTerrain(planet::planetTerrainContext(hadean), primordialDirection);
    const material::Material primordialSurface = terrain::solidAt(primordial, primordialDirection, primordial.ground - 0.1);
    const material::Material primordialDepth = terrain::solidAt(primordial, primordialDirection, primordial.ground - 6.0);
    expect(material::voxelLithology(primordialSurface) == material::voxelLithology(primordialDepth) && material::voxelIsMolten(primordialDepth),
           "surface and connected molten rock below retain the same primordial lithology");
    expect(petrology::volcanicRock(petrology::chamberMeltSilica(0.45, 10'000.0, 0.0, 0.0, true)) == material::Material::Basalt &&
           petrology::volcanicRock(petrology::chamberMeltSilica(0.45, 10'000.0, 24'000.0, 0.0, true)) == material::Material::Andesite,
           "crustal melt mixed into mafic recharge shifts the extrusive product to andesite");
    expect(tectonics::rockBudgetError(planet::planetRockBudgetInput(hadean)) < 1e-12, "Hadean mass budget closed", tectonics::rockBudgetError(planet::planetRockBudgetInput(hadean)));

    // 2. Evolve continuously from molten Hadean (0 Ga) to present Earth (4.6 Ga) with ZERO Voronoi!
    const auto t0 = std::chrono::steady_clock::now();
    World world = makeStandardWorld(42, 4.6e9, 42);
    const double buildMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

    const double err = tectonics::rockBudgetError(planet::planetRockBudgetInput(world.planet));
    expect(err < 1e-12, "closed felsic/basalt/sediment finite mass budget holds", err);
    expect(world.planet.ledger.differentiated > 0.0, "continents emerged via hydrated subduction from 0 initial felsic", world.planet.ledger.differentiated);
    expect(world.planet.state.oxygenBar == 0.0 && world.planet.state.landFlora == 0.0
               && world.planet.state.marineBio == 0.0,
           "mature abiotic evolution leaves the biosphere feedback unpopulated",
           world.planet.state.oxygenBar, world.planet.climate.surfaceKelvin);
    expect(world.planet.mantle.dayHours > 20.0 && world.planet.mantle.dayHours < 28.0, "tidal braking slowed Earth to ~24h/day", world.planet.mantle.dayHours);
    double meanSpeed = 0;
    for (const geometry::Vec3& v : world.planet.lid.velocity) meanSpeed += length(v);
    meanSpeed /= double(world.planet.lid.velocity.size());
    expect(meanSpeed > 0.005 && meanSpeed < 0.25, "emergent viscoplastic plate speeds are Earth-like (0.5..25 cm/yr)", meanSpeed * 100.0);

    // 3. Verify continuous physical laws keep running across multiple live geological steps without
    //    mutating immutable snapshots (value semantics) or draining continental felsic mass into sediment!
    const auto originalCrust = world.planet.crust.felsic;
    planet::Planet liveCopy = world.planet;
    bool allStepped = true;
    for (int step = 0; step < 5; ++step) allStepped = allStepped && stepPlanet(liveCopy, 40.0e6);
    double liveLandArea = 0;
    for (int32_t c = 0; c < liveCopy.grid->cells; ++c) {
        if (double(liveCopy.topography.elevation[size_t(c)]) >= liveCopy.ocean.seaLevel) liveLandArea += liveCopy.grid->area[size_t(c)];
    }
    const double liveLandShare = liveLandArea / (4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius);
    expect(allStepped && liveCopy.time > world.planet.time + 150.0e6 && tectonics::rockBudgetError(planet::planetRockBudgetInput(liveCopy)) < 1e-12
               && world.planet.crust.felsic == originalCrust && liveCopy.crust.felsic != originalCrust,
           "multi-step stepPlanet preserves immutable copy isolation, closed budget and stable land share",
           liveLandShare, tectonics::rockBudgetError(planet::planetRockBudgetInput(liveCopy)));

    // Check ocean volume closure (including brackish inland basins whose surface head
    // in freshwaterLevel covers both freshwaterCellM3 and retained marineCellM3).
    const grid::IcoGrid& grid = *world.planet.grid;
    double standingVol = 0, landArea = 0;
    for (size_t c = 0; c < size_t(grid.cells); ++c) {
        const double bed = world.planet.topography.elevation[c];
        const double fresh = world.planet.hydrology.freshwaterLevel[c];
        const double sea = ocean::marineLevelAt(world.planet.ocean, world.planet.topography.elevation, c);
        const double head = std::max(sea, fresh);
        standingVol += std::max(0.0, head - bed) * grid.area[c];
        if (head <= bed) landArea += grid.area[c];
    }
    const double running = world.planet.riverWater ? world.planet.riverWater->volumeM3 : 0.0;
    const double volErr = std::abs(standingVol + running - world.planet.ocean.surfaceWater) / world.planet.ocean.surfaceWater;
    expect(volErr < 1e-11, "connected sea, lakes and running rivers close the condensed water inventory", volErr);
    expect(world.planet.riverWater && !world.planet.riverWater->banks.empty(), "mature wet planet has resolved flowing river channels");
    const double landShare = landArea / (4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius);
    expect(landShare > 0.0 && landShare < 1.0, "wet ocean basins and emergent land", landShare);

    // Check analytic 3D gradient noise derivative matches central finite differences.
    for (int s = 0; s < 32; ++s) {
        const double px = (core::unit(core::hash(0x9a11ULL, s, 1)) - 0.5) * 18.0;
        const double py = (core::unit(core::hash(0x9a11ULL, s, 2)) - 0.5) * 18.0;
        const double pz = (core::unit(core::hash(0x9a11ULL, s, 3)) - 0.5) * 18.0;
        const core::Noise3Grad ng = core::gradientNoise3Grad(0x42ULL, px, py, pz);
        constexpr double Eps = 1e-6;
        const double fx = (core::gradientNoise3(0x42ULL, px + Eps, py, pz) - core::gradientNoise3(0x42ULL, px - Eps, py, pz)) / (2.0 * Eps);
        const double fy = (core::gradientNoise3(0x42ULL, px, py + Eps, pz) - core::gradientNoise3(0x42ULL, px, py - Eps, pz)) / (2.0 * Eps);
        const double fz = (core::gradientNoise3(0x42ULL, px, py, pz + Eps) - core::gradientNoise3(0x42ULL, px, py, pz - Eps)) / (2.0 * Eps);
        expect(std::abs(ng.value - core::gradientNoise3(0x42ULL, px, py, pz)) < 1e-12, "gradientNoise3Grad value exact");
        expect(std::abs(ng.dx - fx) < 1e-6 && std::abs(ng.dy - fy) < 1e-6 && std::abs(ng.dz - fz) < 1e-6,
               "gradientNoise3Grad derivatives match central differences", ng.dx - fx, ng.dy - fy, ng.dz - fz);
    }

    const auto [base, summit] = std::minmax_element(world.planet.topography.elevation.begin(), world.planet.topography.elevation.end());
    expect(*summit > *base && *summit > world.planet.ocean.seaLevel,
           "evolved surface has relief above and below the coastal datum", *summit, *base);

    // Verify westerly mid-latitude jets (eastWind > 0) in both hemispheres!
    const spectral::SpectralBasis& ab = world.air.basis;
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
    for (int s = 0; s < 20; ++s) advanceWorld(world, world.instant.seconds + 60.0);
    expect(world.air.timeSeconds == airT0 + 900.0, "incremental 60s steps complete one weather interval", world.air.timeSeconds - airT0);
    checkWeatherSteps(world);

    // Step spectral atmosphere 4 days and measure speed + stability.
    const auto a0 = std::chrono::steady_clock::now();
    advanceWorld(world, world.instant.seconds + 4.0 * 86400.0);
    const double airMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a0).count();

    // Verify default TangentAnchor is right-handed (det = +1).
    const geometry::TangentAnchor defAnchor{};
    expect(dot(cross(defAnchor.east, defAnchor.up), defAnchor.south) > 0.999999, "default TangentAnchor is right-handed");

    // Verify pure 3D ECEF query + TangentAnchor + batched sampleBlock exact consistency!
    const geometry::Vec3 spawnDir = findSpawn(world);
    const geometry::TangentAnchor anchor = geometry::anchorAt(spawnDir);
    const WorldSample surf = sampleSurface(world, spawnDir);
    expect(std::isfinite(surf.groundHeight) && std::isfinite(surf.temperature), "finite sphere sample");
    expect(std::abs(length(surf.gravity) - 9.81) < 1e-9, "radial gravity 9.81 m/s^2");
    expect(dot(surf.gravity, surf.unitDir) < -9.8, "gravity points toward centre");
    expect(surf.digFloor >= 2500.0 && surf.digFloor <= 38000.0, "physical dig floor in range", surf.digFloor);
    expect(surf.pressure > 50000.0 && surf.pressure < 110000.0, "realistic surface pressure", surf.pressure);
    const auto spawnColumn = terrain::sampleTerrain(planet::planetTerrainContext(world.planet), spawnDir);
    expect(terrain::waterSurface(spawnColumn) <= surf.groundHeight && surf.waterDepth == 0.0 &&
               length(surf.oceanCurrent) == 0.0 && surf.oceanUpwelling == 0.0,
           "dry coastal land reports zero oceanCurrent and oceanUpwelling in sampleWorld",
           length(surf.oceanCurrent), surf.oceanUpwelling);

    // DREV-028/029/030: canonical Instant{J2000, sec, age}, physical W/m² irradiance & topocentric Moon direction.
    expect(std::abs(world.instant.epoch - astronomy::J2000) < 1e-6 && std::abs(world.instant.age - 4.6e9) < 1.0,
           "world.instant keeps J2000 epoch and planet age separate", world.instant.epoch, world.instant.age);
    const geometry::Vec3 subsolar = astronomy::sunDirection(world.sky);
    const WorldSample noonSample = sampleWorld(world, subsolar * geometry::PlanetRadius);
    const WorldSample nightSample = sampleWorld(world, subsolar * (-geometry::PlanetRadius));
    const double authIrr = irradiance(world.sky);
    expect(std::abs(noonSample.solarIrradiance - authIrr) < 1e-6 && authIrr > 1200.0 && authIrr < 1500.0,
           "subsolar irradiance matches authority W/m²", noonSample.solarIrradiance, authIrr);
    expect(nightSample.solarIrradiance == 0.0, "antisolar irradiance is zero", nightSample.solarIrradiance);
    const geometry::Vec3 ecefSurf = surf.unitDir * (geometry::PlanetRadius + surf.groundHeight);
    const geometry::Vec3 wantMoon = astronomy::moonDirection(world.sky, ecefSurf);
    expect(length(surf.moonDir - wantMoon) < 1e-12, "sampleWorld returns topocentric Moon direction", length(surf.moonDir - wantMoon));

    // DREV-015: coupled Priority-Flood sea level conserves volume exactly across sill overflow & excludes dry basins.
    {
        planet::Planet p;
        p.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(0));
        const grid::IcoGrid& g = *p.grid;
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
        p.topography.elevation.assign(size_t(g.cells), 100.0f);
        p.crust.felsic.resize(size_t(g.cells));
        for (int i = 0; i < g.cells; ++i) p.crust.felsic[size_t(i)] = 10000.0 * g.area[size_t(i)];
        p.crust.felsic[size_t(ocean)] = 8000.0 * g.area[size_t(ocean)];
        p.topography.elevation[size_t(ocean)] = -10.0f;
        p.topography.elevation[size_t(saddle)] = 0.0f;
        p.topography.elevation[size_t(trapped)] = -5.0f;
        p.ocean.surfaceWater = 11.0 * g.area[size_t(ocean)];
        runSeaLevel(p);
        double wetVol = 0.0;
        for (int i = 0; i < g.cells; ++i) {
            if (p.ocean.oceanWet[size_t(i)]) wetVol += (p.ocean.seaLevel - double(p.topography.elevation[size_t(i)])) * g.area[size_t(i)];
        }
        expect(std::abs(wetVol - p.ocean.surfaceWater) / p.ocean.surfaceWater < 1e-12, "sill-overflow sea volume exact", wetVol / p.ocean.surfaceWater);
        expect(p.ocean.oceanWet[size_t(trapped)] == 0 && p.ocean.oceanMask[size_t(trapped)] == 0.0f, "isolated sub-sea basin stays dry");
    }

    // DREV-041: wet-mask zero-mean tide conserves global ocean volume across multiple lunar phases.
    for (int phase = 0; phase < 4; ++phase) {
        const astronomy::Sky phSky = astronomy::skyAt({astronomy::J2000, 86400.0 * (175.0 + phase * 7.25), astronomy::PresentAge});
        const double meanEq = astronomy::wetTideMean(phSky, world.planet.ocean.tideMoments);
        double tideVol = 0.0;
        for (int32_t c = 0; c < grid.cells; ++c) {
            if (!world.planet.ocean.oceanWet[size_t(c)]) continue;
            const geometry::Vec3 pos = grid.centre[size_t(c)] * (geometry::PlanetRadius + world.planet.ocean.seaLevel);
            const water::WaveField wf = water::computeWaveField(phSky, pos, world.planet.ocean.seaLevel, 0, 0, 0, 1.0, 0.0, 0.0, {}, meanEq);
            tideVol += wf.tideHeight * grid.area[size_t(c)];
        }
        expect(std::abs(tideVol) / std::max(1.0, world.planet.ocean.tideMoments.wetArea) < 1e-11,
               "wet-mask astronomical tide conserves global ocean volume", tideVol / world.planet.ocean.tideMoments.wetArea);
    }

    // DREV-020: seaLevelPressure is invariant with altitude while local station pressure drops exponentially.
    const WorldSample lowP = sampleWorld(world, surf.unitDir * (geometry::PlanetRadius + world.planet.ocean.seaLevel));
    const WorldSample highP = sampleWorld(world, surf.unitDir * (geometry::PlanetRadius + world.planet.ocean.seaLevel + 1500.0));
    expect(std::abs(lowP.seaLevelPressure - highP.seaLevelPressure) < 1e-6,
           "seaLevelPressure is invariant with altitude", lowP.seaLevelPressure, highP.seaLevelPressure);
    expect(highP.pressure < lowP.pressure * 0.86, "station pressure drops physically with altitude", lowP.pressure, highP.pressure);

    {
        planet::Planet grouped = world.planet, split = world.planet;
        expect(stepPlanet(grouped, 40.0e6), "grouped geological steps advance the surface");
        for (int step = 0; step < 5; ++step) expect(stepPlanet(split, 8.0e6), "one geological quantum advances");
        expect(grouped.topography.elevation == split.topography.elevation && grouped.crust.felsic == split.crust.felsic
                   && grouped.crust.basalt == split.crust.basalt && grouped.crust.sediment == split.crust.sediment
                   && grouped.hydrology.freshwaterLevel == split.hydrology.freshwaterLevel && grouped.ocean.seaLevel == split.ocean.seaLevel,
               "partitioning elapsed time preserves the committed terrain and freshwater stages");
    }

    // DREV-024: dry cool air spawns zero hurricanes.
    {
        weather::SpectralAir dryAir = world.air;
        std::fill(dryAir.temperature.begin(), dryAir.temperature.end(), 292.15);
        std::fill(dryAir.moisture.begin(), dryAir.moisture.end(), 0.0);
        std::fill(dryAir.cloudCover.begin(), dryAir.cloudCover.end(), 0.0);
        std::fill(dryAir.eastWind.begin(), dryAir.eastWind.end(), 0.0);
        std::fill(dryAir.northWind.begin(), dryAir.northWind.end(), 0.0);
        weather::initStormSystems(dryAir, planet::planetSpectralAirContext(world.planet));
        int dryHurr = 0;
        for (const auto& sc : dryAir.storms) if (sc.kind == weather::StormKind::Hurricane) ++dryHurr;
        expect(dryHurr == 0, "zero hurricanes spawn in dry 19 C air", dryHurr);
    }

    // DREV-015: coupled Priority-Flood sea level conserves volume exactly even across a sill into a sub-sill depression.
    {
        planet::Planet sillPlanet;
        sillPlanet.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(1));
        const grid::IcoGrid& g1 = *sillPlanet.grid;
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
        sillPlanet.topography.elevation.assign(size_t(g1.cells), 100.0f);
        sillPlanet.crust.felsic.resize(size_t(g1.cells));
        for (int32_t c = 0; c < g1.cells; ++c) sillPlanet.crust.felsic[size_t(c)] = 10000.0 * g1.area[size_t(c)];
        sillPlanet.crust.felsic[size_t(ocean)] = 8000.0 * g1.area[size_t(ocean)];
        sillPlanet.topography.elevation[size_t(ocean)] = -10.0f;
        sillPlanet.topography.elevation[size_t(saddle)] = 0.0f;
        sillPlanet.topography.elevation[size_t(subBasin)] = -5.0f;
        sillPlanet.topography.elevation[size_t(isolated)] = -5.0f;
        // Water falls strictly inside the [10a, 15a] sill-jump interval: must conserve volume to 1e-12 & keep isolated dry!
        sillPlanet.ocean.surfaceWater = 11.0 * g1.area[size_t(ocean)];
        runSeaLevel(sillPlanet);
        double wetVol = 0.0;
        for (int32_t c = 0; c < g1.cells; ++c) {
            if (sillPlanet.ocean.oceanWet[size_t(c)]) {
                wetVol += std::max(0.0, sillPlanet.ocean.seaLevel - double(sillPlanet.topography.elevation[size_t(c)])) * g1.area[size_t(c)];
            }
        }
        const double pool = sillPlanet.ocean.marinePoolLevel[size_t(subBasin)];
        const double poolVol = (pool - sillPlanet.topography.elevation[size_t(subBasin)]) * g1.area[size_t(subBasin)];
        const double jumpErr = std::abs(wetVol + poolVol - sillPlanet.ocean.surfaceWater) / sillPlanet.ocean.surfaceWater;
        expect(jumpErr < 1e-12 && sillPlanet.ocean.oceanWet[size_t(isolated)] == 0 && sillPlanet.ocean.oceanMask[size_t(isolated)] == 0.0f
                   && !sillPlanet.ocean.oceanWet[size_t(subBasin)] && !sillPlanet.ocean.oceanWet[size_t(saddle)]
                   && sillPlanet.ocean.tideMoments.wetArea == g1.area[size_t(ocean)] && sillPlanet.ocean.seaLevel == 0
                   && pool > -5.0 && pool < 0.0,
               "partial overflow conserves volume while the dry saddle excludes the pool from tides", jumpErr, sillPlanet.ocean.seaLevel, pool);
        const double crestVolume = 10.0 * g1.area[size_t(ocean)] + 5.0 * g1.area[size_t(subBasin)];
        sillPlanet.ocean.surfaceWater = crestVolume + g1.area[size_t(ocean)];
        runSeaLevel(sillPlanet);
        expect(sillPlanet.ocean.seaLevel > 0 && sillPlanet.ocean.oceanWet[size_t(saddle)] && sillPlanet.ocean.oceanWet[size_t(subBasin)]
                   && sillPlanet.ocean.marinePoolLevel[size_t(subBasin)] == ocean::DryWaterLevel,
               "marine pool joins the ocean after the sill becomes submerged", sillPlanet.ocean.seaLevel);

        // DREV-015 extended checks on marinePoolLevel + preexisting lakes + lowered-sill merge + symmetric Y-fork.
        auto sumModeled = [&](const planet::Planet& sp) {
            double v = 0.0;
            const auto& gr = *sp.grid;
            for (int32_t c = 0; c < gr.cells; ++c) {
                const size_t i = size_t(c);
                if (sp.ocean.oceanWet[i]) {
                    v += std::max(0.0, sp.ocean.seaLevel - double(sp.topography.elevation[i])) * gr.area[i];
                } else {
                    const double mp = i < sp.ocean.marinePoolLevel.size() ? sp.ocean.marinePoolLevel[i] : ocean::DryWaterLevel;
                    const double fw = i < sp.hydrology.freshwaterLevel.size() ? double(sp.hydrology.freshwaterLevel[i]) : ocean::DryWaterLevel;
                    const double head = std::max(mp, fw);
                    if (head > double(sp.topography.elevation[i])) v += (head - double(sp.topography.elevation[i])) * gr.area[i];
                }
            }
            return v;
        };

        // Preexisting -4.5 m & -2.5 m lakes receive full +1a overflow into marinePoolLevel and restore on re-solve.
        sillPlanet.topography.elevation.assign(size_t(g1.cells), 100.0f);
        sillPlanet.topography.elevation[size_t(ocean)] = -10.0f;
        sillPlanet.topography.elevation[size_t(saddle)] = 0.0f;
        sillPlanet.topography.elevation[size_t(subBasin)] = -5.0f;
        sillPlanet.hydrology.freshwaterLevel.assign(size_t(g1.cells), float(ocean::DryWaterLevel));
        sillPlanet.hydrology.freshwaterLevel[size_t(subBasin)] = -4.5f;
        const double retainedLakeVol = 0.5 * g1.area[size_t(subBasin)];
        sillPlanet.ocean.surfaceWater = 11.0 * g1.area[size_t(ocean)] + retainedLakeVol;
        runSeaLevel(sillPlanet);
        const double expectedRise45 = -4.5 + g1.area[size_t(ocean)] / g1.area[size_t(subBasin)];
        expect(std::abs(sillPlanet.ocean.marinePoolLevel[size_t(subBasin)] - expectedRise45) < 1e-3,
               "overflow adds full +1a volume on top of preexisting -4.5 m lake",
               sillPlanet.ocean.marinePoolLevel[size_t(subBasin)], expectedRise45);
        sillPlanet.ocean.surfaceWater = 8.0 * g1.area[size_t(ocean)] + retainedLakeVol;
        runSeaLevel(sillPlanet);
        expect(sillPlanet.ocean.marinePoolLevel[size_t(subBasin)] == ocean::DryWaterLevel
                   && std::abs(sillPlanet.hydrology.freshwaterLevel[size_t(subBasin)] - (-4.5f)) < 1e-4f,
               "re-solve restores preexisting lower fluvial lake (-4.5 m)",
               sillPlanet.hydrology.freshwaterLevel[size_t(subBasin)]);

        // Lowered sill at 0 m next to preexisting +1.0 m rain lake: must merge into ocean at common equilibrium stage!
        sillPlanet.topography.elevation[size_t(ocean)] = -10.0f;
        sillPlanet.topography.elevation[size_t(saddle)] = 0.0f;
        sillPlanet.topography.elevation[size_t(subBasin)] = -5.0f;
        sillPlanet.hydrology.freshwaterLevel.assign(size_t(g1.cells), float(ocean::DryWaterLevel));
        sillPlanet.hydrology.freshwaterLevel[size_t(subBasin)] = 1.0f;
        const double preRainVol = 6.0 * g1.area[size_t(subBasin)];
        sillPlanet.ocean.surfaceWater = 11.0 * g1.area[size_t(ocean)] + preRainVol;
        runSeaLevel(sillPlanet);
        const double commonTotal = sumModeled(sillPlanet);
        const double commonLevel = sillPlanet.ocean.seaLevel;
        expect(sillPlanet.ocean.oceanWet[size_t(saddle)] == 1 && sillPlanet.ocean.oceanWet[size_t(subBasin)] == 1
                   && sillPlanet.ocean.seaLevel > 0.0 && sillPlanet.hydrology.freshwaterLevel[size_t(subBasin)] == float(ocean::DryWaterLevel)
                   && sillPlanet.hydrology.freshwaterVolume == 0.0
                   && std::abs(commonTotal - sillPlanet.ocean.surfaceWater) / commonTotal < 1e-12,
               "lowered sill below +1.0 m rain lake merges basin with ocean at exact conserved common stage",
               commonLevel, commonTotal / sillPlanet.ocean.surfaceWater);
        runSeaLevel(sillPlanet);
        expect(std::abs(sillPlanet.ocean.seaLevel - commonLevel) < 1e-12
                   && std::abs(sumModeled(sillPlanet) - commonTotal) / commonTotal < 1e-12,
               "re-solving the merged lake preserves the total volume and common stage");

        sillPlanet.hydrology.freshwaterLevel[size_t(subBasin)] = 1.0f;
        sillPlanet.ocean.surfaceWater = 8.0 * g1.area[size_t(ocean)] + preRainVol;
        runSeaLevel(sillPlanet);
        const double expectedBelowSill = -2.0 + g1.area[size_t(subBasin)] / g1.area[size_t(ocean)];
        expect(std::abs(sillPlanet.ocean.seaLevel - expectedBelowSill) < 1e-12
                   && !sillPlanet.ocean.oceanWet[size_t(saddle)] && sillPlanet.hydrology.freshwaterLevel[size_t(subBasin)] == 0.0f
                   && std::abs(sumModeled(sillPlanet) - sillPlanet.ocean.surfaceWater) / sillPlanet.ocean.surfaceWater < 1e-12,
               "a lake above the lowered outlet also drains into an ocean below the sill",
               sillPlanet.ocean.seaLevel, expectedBelowSill);

        // Nested 7-node secondary-sill chain & symmetric Y-fork + neighbor cyclic-permutation invariance on L2 grid.
        {
            planet::Planet l2;
            l2.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(2));
            const grid::IcoGrid& g2 = *l2.grid;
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
            l2.topography.elevation.assign(size_t(g2.cells), 100.0f);
            l2.crust.felsic.resize(size_t(g2.cells));
            for (int32_t c = 0; c < g2.cells; ++c) l2.crust.felsic[size_t(c)] = 10000.0 * g2.area[size_t(c)];
            l2.crust.felsic[size_t(O)] = 8000.0 * g2.area[size_t(O)];
            l2.topography.elevation[size_t(O)] = -10.0f;
            l2.topography.elevation[size_t(S1)] = 0.0f;
            l2.topography.elevation[size_t(A)] = -3.0f;
            l2.topography.elevation[size_t(S2)] = -1.0f;
            l2.topography.elevation[size_t(B)] = -4.0f;
            l2.topography.elevation[size_t(S2b)] = -1.0f;
            l2.topography.elevation[size_t(D)] = -4.0f;
            l2.ocean.surfaceWater = 10.0 * g2.area[size_t(O)] + 2.0 * g2.area[size_t(A)] + 1.0 * g2.area[size_t(B)];
            runSeaLevel(l2);
            const double levelB = l2.ocean.marinePoolLevel[size_t(B)];
            const double levelD = l2.ocean.marinePoolLevel[size_t(D)];
            expect(std::abs(levelB - levelD) < 1e-3 && levelB > -3.8
                       && l2.ocean.marinePoolLevel[size_t(S2)] == ocean::DryWaterLevel && l2.ocean.marinePoolLevel[size_t(S2b)] == ocean::DryWaterLevel,
                   "symmetric Y-fork behind equal sills fills both branches equally with dry sills", levelB, levelD);
            grid::IcoGrid rotatedGrid = g2;
            const uint8_t degA = rotatedGrid.degree[size_t(A)];
            std::rotate(rotatedGrid.neighbors[size_t(A)].begin(),
                        rotatedGrid.neighbors[size_t(A)].begin() + 1,
                        rotatedGrid.neighbors[size_t(A)].begin() + degA);
            planet::Planet l2Rot = l2;
            l2Rot.grid = std::make_shared<const grid::IcoGrid>(std::move(rotatedGrid));
            runSeaLevel(l2Rot);
            expect(std::abs(l2Rot.ocean.marinePoolLevel[size_t(B)] - levelB) < 1e-5
                       && std::abs(l2Rot.ocean.marinePoolLevel[size_t(D)] - levelD) < 1e-5,
                   "symmetric Y-fork is invariant to cyclic permutation of neighbor order",
                   l2Rot.ocean.marinePoolLevel[size_t(B)], l2Rot.ocean.marinePoolLevel[size_t(D)]);

            // A lake above its sill releases the excess while keeping the freshwater retained behind it.
            l2.topography.elevation.assign(size_t(g2.cells), 100.0f);
            l2.topography.elevation[size_t(O)] = -10.0f;
            l2.topography.elevation[size_t(S1)] = 0.0f;
            l2.topography.elevation[size_t(A)] = -5.0f;
            l2.topography.elevation[size_t(S2)] = 0.0f;
            l2.topography.elevation[size_t(B)] = -10.0f;
            l2.hydrology.freshwaterLevel.assign(size_t(g2.cells), float(ocean::DryWaterLevel));
            l2.hydrology.freshwaterLevel[size_t(A)] = 1.0f;
            const double preLakeA = 6.0 * g2.area[size_t(A)];
            l2.ocean.surfaceWater = 10.5 * g2.area[size_t(O)] + preLakeA;
            runSeaLevel(l2);
            const double drainTotal = sumModeled(l2);
            const double expectedB = -10.0 + (0.5 * g2.area[size_t(O)] + 1.0 * g2.area[size_t(A)]) / g2.area[size_t(B)];
            expect(l2.ocean.marinePoolLevel[size_t(A)] == ocean::DryWaterLevel && l2.hydrology.freshwaterLevel[size_t(A)] == 0.0f
                       && l2.hydrology.freshwaterVolume == 5.0 * g2.area[size_t(A)]
                       && std::abs(l2.ocean.marinePoolLevel[size_t(B)] - expectedB) < 1e-4
                       && std::abs(drainTotal - l2.ocean.surfaceWater) / l2.ocean.surfaceWater < 1e-12,
                   "drained preexisting lake above breached sill keeps only the freshwater below it",
                   drainTotal / l2.ocean.surfaceWater, l2.ocean.marinePoolLevel[size_t(B)]);
            runSeaLevel(l2);
            expect(std::abs(l2.ocean.marinePoolLevel[size_t(B)] - expectedB) < 1e-12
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
        bool hasSubfreezingLand = false;
        for (size_t k = 0; k < world.air.temperature.size(); ++k) {
            if (world.air.landMask[k] > 0.5 && world.air.temperature[k] < 273.15) {
                hasSubfreezingLand = true;
                break;
            }
        }
        expect(wl.vapourMassKg > 1e12 && wl.soilMassKg > 1e12 && (!hasSubfreezingLand || wl.snowpackMassKg > 1e10),
               "vapour, soil moisture and (when sub-freezing land exists) snowpack reservoirs hold physical mass",
               wl.vapourMassKg, wl.soilMassKg, wl.snowpackMassKg);
        if (!hasSubfreezingLand) {
            // Warm greenhouse worlds hold no standing snow above 273.15 K; verify snowpack physics and exact mass
            // conservation on a cooled copy of the evolved planet with sub-freezing land.
            planet::Planet coldPlanet = world.planet;
            coldPlanet.climate.surfaceKelvin -= 40.0;
            for (float& t : coldPlanet.climate.temperature) t -= 40.0f;
            for (float& sst : coldPlanet.ocean.seaSurfaceTemp) sst = std::max(271.35f, sst - 30.0f);
            const auto coldCtx = planet::planetSpectralAirContext(coldPlanet);
            weather::SpectralAir coldAir = weather::makeSpectralAir(coldCtx, world.air.basis.truncation);
            for (int step = 0; step < 48; ++step)
                weather::stepSpectralAir(coldAir, coldCtx, world.instant, 1800.0);
            const auto& cwl = coldAir.waterLedger;
            const double coldErr = std::abs(cwl.totalMassKg() - cwl.initialMassKg) / std::max(1.0, cwl.initialMassKg);
            expect(cwl.snowpackMassKg > 1e10 && coldErr < 1e-12,
                   "sub-freezing planet accumulates physical snowpack while conserving global water mass",
                   cwl.snowpackMassKg, coldErr);
        }
        int freshCells = 0;
        double maxQ = 0.0;
        for (size_t i = 0; i < world.planet.hydrology.freshwaterLevel.size(); ++i) {
            if (world.planet.hydrology.freshwaterLevel[i] > -5e4f) ++freshCells;
            maxQ = std::max(maxQ, double(world.planet.hydrology.riverDischarge[i]));
        }
        expect(maxQ > 0.0, "rainfall drains across the generated planet", maxQ);
        expect((freshCells > 0) == (world.planet.hydrology.freshwaterVolume > 0.0),
               "standing water storage has backing wet cells", double(freshCells), world.planet.hydrology.freshwaterVolume);
    }

    // DREV-017: deterministic supercell tornado trajectory & cyclonic tangential wind sign across cardinal directions.
    {
        weather::StormCell sc{};
        sc.kind = weather::StormKind::Supercell;
        sc.center = normalized(geometry::Vec3{0.6, 0.4, 0.7});
        sc.radiusMax = 35000.0;
        sc.radiusOuter = 120000.0;
        sc.intensity = 0.9;
        sc.seed = 0x123456789ABCDEFULL;
        const weather::SupercellTornado a = weather::sampleSupercellTornado(sc, 100.0);
        const weather::SupercellTornado b = weather::sampleSupercellTornado(sc, 100.0);
        expect(a.active && length(a.unitPos - b.unitPos) == 0.0 && a.radius == b.radius,
               "sampleSupercellTornado is pure and observer-independent");
        // NH (spin=+1): player East of center (inward rx=-1, rz=0) must be pushed North (tz=-1, CCW).
        const auto [eTx, eTz] = weather::cyclonicTangentLocal(-1.0, 0.0, 1.0);
        const auto [nTx, nTz] = weather::cyclonicTangentLocal(0.0, 1.0, 1.0);
        const auto [wTx, wTz] = weather::cyclonicTangentLocal(1.0, 0.0, 1.0);
        const auto [sTx, sTz] = weather::cyclonicTangentLocal(0.0, -1.0, 1.0);
        expect(eTx == 0.0 && eTz == -1.0 && nTx == -1.0 && nTz == 0.0 && wTx == 0.0 && wTz == 1.0 && sTx == 1.0 && sTz == 0.0,
               "NH cyclonic tangent matches CCW swirl across all 4 cardinal directions");
        const auto [seTx, seTz] = weather::cyclonicTangentLocal(-1.0, 0.0, -1.0);
        expect(seTx == 0.0 && seTz == 1.0, "SH cyclonic tangent mirrors CW swirl");
    }

    // Check sampleBlock agrees voxel-for-voxel with sampleWorld!
    constexpr int side = 8;
    const double step = 0.5;
    const double originY = surf.groundHeight - 2.0;
    std::vector<material::Material> block(side * side * side);
    sampleBlock(world, anchor, -2.0, originY, -2.0, step, side, side, side, block.data());
    for (int y = 0; y < side; ++y)
        for (int z = 0; z < side; ++z)
            for (int x = 0; x < side; ++x) {
                const geometry::Vec3 ecef = geometry::localToEcef(anchor, -2.0 + (x + 0.5) * step, originY + (y + 0.5) * step, -2.0 + (z + 0.5) * step);
                const material::Material one = sampleWorld(world, ecef).material;
                const material::Material got = block[(size_t(y) * side + size_t(z)) * side + size_t(x)];
                expect(got == one, "sampleBlock matches sampleWorld voxel-for-voxel");
            }

    // Check circulation and the sign of the temperature gradient in the evolved climate.
    {
        double maxCur = 0.0, eqSstSum = 0.0, hiSstSum = 0.0, subSalSum = 0.0, polSalSum = 0.0;
        double maxTropIce = 0.0, eqArea = 0.0, hiArea = 0.0;
        int subSalN = 0, polSalN = 0;
        for (int32_t c = 0; c < grid.cells; ++c) {
            const size_t i = size_t(c);
            const double spd = length(world.planet.ocean.oceanCurrent[i]);
            if (!ocean::marineWetAt(world.planet.ocean, world.planet.topography.elevation, i)) {
                expect(spd == 0.0 && world.planet.ocean.oceanUpwelling[i] == 0.0f && world.planet.ocean.seaIce[i] == 0.0f,
                       "mature planet dry land has zero ocean current, upwelling, and sea ice");
                continue;
            }
            maxCur = std::max(maxCur, spd);
            const double absZ = std::abs(grid.centre[i].z);
            if (absZ < 0.25) {
                eqSstSum += grid.area[i] * world.planet.ocean.seaSurfaceTemp[i];
                eqArea += grid.area[i];
            }
            if (absZ < 0.35) maxTropIce = std::max(maxTropIce, double(world.planet.ocean.seaIce[i]));
            if (absZ > 0.80) {
                hiSstSum += grid.area[i] * world.planet.ocean.seaSurfaceTemp[i];
                hiArea += grid.area[i];
            }
            const double freeze = std::clamp(273.15 - 0.054 * world.planet.ocean.oceanSalinity[i], 270.5, 273.15);
            if (world.planet.ocean.seaSurfaceTemp[i] > freeze + 2.201)
                expect(world.planet.ocean.seaIce[i] == 0.0f, "water above the freezing transition has no ice");
            if (absZ > 0.30 && absZ < 0.55) subSalSum += double(world.planet.ocean.oceanSalinity[i]), ++subSalN;
            if (absZ > 0.78) polSalSum += double(world.planet.ocean.oceanSalinity[i]), ++polSalN;
        }
        expect(maxCur > 0.10 && maxCur <= 2.0, "mature planet has physical ocean current speeds", maxCur);
        expect(eqArea > 0.0 && hiArea > 0.0 && eqSstSum / eqArea > hiSstSum / hiArea,
               "mature planet tropical waters are warmer than polar waters",
               eqArea > 0.0 ? eqSstSum / eqArea - 273.15 : 0.0, hiArea > 0.0 ? hiSstSum / hiArea - 273.15 : 0.0);
        // Concentration contrasts are smaller in a less saline climate.
        const double salinityContrast = (0.3 / 35.0) * world.planet.ocean.salinity;
        expect(subSalN > 0 && polSalN > 0 &&
               (subSalSum / subSalN) > (polSalSum / polSalN) + salinityContrast,
               "subtropical ocean salinity exceeds subpolar salinity",
               subSalN ? subSalSum / subSalN : 0.0, polSalN ? polSalSum / polSalN : 0.0);
        expect(maxTropIce == 0.0, "warm tropical waters stay ice-free", maxTropIce);
    }

    const GlobeMeshData mesh = buildGlobeMesh(world);
    const size_t expectedTris = grid.level <= 5 ? grid.triangles.size() * 16
                              : (grid.level == 6 ? grid.triangles.size() * 4 : grid.triangles.size());
    expect(mesh.indices.size() == expectedTris * 3, "globe mesh index count");
    expect(mesh.oceanFlow.size() == (mesh.positions.size() / 3) * 4, "globe mesh oceanFlow vertex stream sized");
    double maxMeshCur = 0.0, maxMeshIce = 0.0;
    for (size_t i = 0; i < mesh.elevations.size(); ++i) {
        maxMeshCur = std::max(maxMeshCur, std::hypot(double(mesh.oceanFlow[i * 4 + 0]), double(mesh.oceanFlow[i * 4 + 1])));
        maxMeshIce = std::max(maxMeshIce, double(mesh.oceanFlow[i * 4 + 2]));
    }
    const double peakIce = *std::max_element(world.planet.ocean.seaIce.begin(), world.planet.ocean.seaIce.end());
    expect(maxMeshCur > 0.10 && maxMeshIce <= peakIce + 1.0e-6 && (peakIce == 0.0 || maxMeshIce > 0.0),
           "globe mesh carries ocean currents and ice from the planet", maxMeshCur, maxMeshIce);
    std::printf("  [SphereFirst] L5 4.6 Gyr + T42 spin-up: %.1f ms (land %.1f%%, sea %.1f m, budgetErr %.1e) | +4d T42 air: %.1f ms\n",
                buildMs, landShare * 100.0, world.planet.ocean.seaLevel, err, airMs);
}

void checkSphereBitDeterminism() {
    // CORE-MATH exact:: + thread-order-independent loops must make 1-thread and 4-thread worlds bit-identical.
    core::Workers pool(4);
    const World single = makeWorld(77, 4.6e9, grid::PlanetaryGridSpec::fromLevels(4, 4, 6), 21, nullptr);
    const World multi = makeWorld(77, 4.6e9, grid::PlanetaryGridSpec::fromLevels(4, 4, 6), 21, &pool);

    auto sameVec = [](const auto& a, const auto& b) {
        return a.size() == b.size()
            && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(a[0])) == 0);
    };
    expect(std::memcmp(&single.planet.ocean.seaLevel, &multi.planet.ocean.seaLevel, sizeof(double)) == 0,
           "1-thread vs 4-thread seaLevel bit-identical");
    expect(sameVec(single.planet.topography.elevation, multi.planet.topography.elevation), "1-thread vs 4-thread elevation bit-identical");
    expect(sameVec(single.planet.ocean.oceanWet, multi.planet.ocean.oceanWet), "1-thread vs 4-thread oceanWet bit-identical");
    expect(sameVec(single.planet.hydrology.freshwaterLevel, multi.planet.hydrology.freshwaterLevel),
           "1-thread vs 4-thread freshwaterLevel bit-identical");
    expect(sameVec(single.planet.hydrology.riverDischarge, multi.planet.hydrology.riverDischarge),
           "1-thread vs 4-thread riverDischarge bit-identical");
    expect(sameVec(single.planet.climate.temperature, multi.planet.climate.temperature),
           "1-thread vs 4-thread climate temperature bit-identical");
    expect(sameVec(single.planet.climate.precipitation, multi.planet.climate.precipitation),
           "1-thread vs 4-thread climate precipitation bit-identical");
    expect(sameVec(single.planet.ocean.seaSurfaceTemp, multi.planet.ocean.seaSurfaceTemp),
           "1-thread vs 4-thread ocean SST bit-identical");
    expect(sameVec(single.planet.ocean.oceanSalinity, multi.planet.ocean.oceanSalinity),
           "1-thread vs 4-thread ocean salinity bit-identical");
    expect(sameVec(single.planet.ocean.oceanUpwelling, multi.planet.ocean.oceanUpwelling),
           "1-thread vs 4-thread ocean upwelling bit-identical");
    expect(sameVec(single.planet.ocean.oceanCurrent, multi.planet.ocean.oceanCurrent),
           "1-thread vs 4-thread ocean current bit-identical");
    expect(sameVec(single.planet.ocean.seaIce, multi.planet.ocean.seaIce),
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
    planet::Planet basin;
    basin.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(4));
    const grid::IcoGrid& g = *basin.grid;
    const size_t n = size_t(g.cells);
    basin.ocean.surfaceWater = 1.0e18;
    basin.climate.surfaceKelvin = 288.0;
    basin.ocean.salinity = 35.0;
    basin.mantle.omega = 7.292115e-5;
    basin.crust.magmaShare.assign(n, 0.0f);
    basin.climate.precipitation.assign(n, 1.0f);
    basin.ocean.oceanWet.assign(n, 1);
    basin.topography.elevation.assign(n, -3000.0f);
    for (size_t i = 0; i < n; ++i) {
        const double lon = std::atan2(g.centre[i].y, g.centre[i].x);
        if (std::abs(lon) < 0.5235987756) { // ±30 deg meridional continental barrier
            basin.ocean.oceanWet[i] = 0;
            basin.topography.elevation[i] = 500.0f;
        }
    }

    runOcean(basin);

    double westVNorth = 0.0, eastVNorth = 0.0;
    double westSst = 0.0, eastSst = 0.0;
    double eqArea = 0.0, hiArea = 0.0, eqHeat = 0.0, hiHeat = 0.0;
    double maxPolarIce = 0.0;
    double eqUpwell = 0.0;
    int westN = 0, eastN = 0, eqN = 0;
    double maxSpeed = 0.0;

    for (size_t i = 0; i < n; ++i) {
        const geometry::Vec3 u = g.centre[i];
        const double spd = length(basin.ocean.oceanCurrent[i]);
        if (!basin.ocean.oceanWet[i]) {
            expect(spd == 0.0 && basin.ocean.oceanUpwelling[i] == 0.0f, "dry land has zero ocean current and upwelling");
            continue;
        }
        maxSpeed = std::max(maxSpeed, spd);
        const double absZ = std::abs(u.z);
        if (absZ < 0.25) {
            eqHeat += g.area[i] * basin.ocean.seaSurfaceTemp[i];
            eqArea += g.area[i];
        }
        if (absZ > 0.8) {
            hiHeat += g.area[i] * basin.ocean.seaSurfaceTemp[i];
            hiArea += g.area[i];
            maxPolarIce = std::max(maxPolarIce, double(basin.ocean.seaIce[i]));
        }
        const double lat = std::asin(std::clamp(u.z, -1.0, 1.0));
        const double lon = std::atan2(u.y, u.x);
        const geometry::SurfaceFrame f = geometry::geographicFrame(u);
        const double vNorth = dot(basin.ocean.oceanCurrent[i], f.second);

        if (lat > 0.35 && lat < 0.80) { // 20..46 deg N subtropical/mid-latitude gyre
            if (lon > 0.55 && lon < 1.05) {
                westVNorth += vNorth;
                westSst += double(basin.ocean.seaSurfaceTemp[i]);
                ++westN;
            } else if (lon < -0.55 && lon > -1.05) {
                eastVNorth += vNorth;
                eastSst += double(basin.ocean.seaSurfaceTemp[i]);
                ++eastN;
            }
        }
        if (std::abs(lat) < 0.14) { // ±8 deg equatorial belt
            eqUpwell += double(basin.ocean.oceanUpwelling[i]);
            ++eqN;
        }
    }
    // The magnitude check belongs to this controlled 288 K forcing. A
    // different radiating mean changes the contrast at the freezing limit.
    expect(eqArea > 0.0 && hiArea > 0.0 && eqHeat / eqArea - hiHeat / hiArea > 15.0,
           "the temperate reference ocean maintains a tropical-to-polar contrast over 15 K");
    expect(maxPolarIce > 0.0, "the temperate reference ocean produces polar ice");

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

    // A dense atmosphere keeps the hot, low-salinity early ocean liquid.
    planet::Planet young = basin;
    young.climate.surfaceKelvin = 420.0;
    young.state.co2Bar = 4.0;
    young.ledger.waterInventory = basin.ocean.surfaceWater * 1.01;
    updateSurfaceBoilingPoint(young);
    young.ocean.salinity = 1.5;
    runOcean(young);
    double youngMeanSst = 0.0, youngMaxSal = 0.0, youngMaxIce = 0.0;
    int youngWetN = 0;
    for (size_t i = 0; i < n; ++i) {
        if (!young.ocean.oceanWet[i]) continue;
        youngMeanSst += double(young.ocean.seaSurfaceTemp[i]);
        youngMaxSal = std::max(youngMaxSal, double(young.ocean.oceanSalinity[i]));
        youngMaxIce = std::max(youngMaxIce, double(young.ocean.seaIce[i]));
        ++youngWetN;
    }
    youngMeanSst /= double(std::max(1, youngWetN));
    expect(youngMeanSst > 400.0 && youngMaxSal > 0.0 && youngMaxSal < 3.0 && youngMaxIce == 0.0,
           "young hot low-salinity ocean preserves hot SST, low salinity, and zero sea ice",
           youngMeanSst, youngMaxSal, youngMaxIce);
}

void checkLithology() {
    const planet::Planet planet = evolvePlanet(77, 300.0e6, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const geometry::Vec3 direction = planet.grid->centre.front();
    terrain::TerrainColumn column = terrain::sampleTerrain(planet::planetTerrainContext(planet), direction);
    column.basement = petrology::Basement::Craton;
    column.felsicM = 20.0;
    column.basaltM = 50.0;
    column.geologicalLavaM = 0.0;
    column.felsicIntrusionM = 4.0;
    column.maficIntrusionM = 6.0;
    column.residueM = 4.0;
    column.digFloor = 200.0;
    column.strataCount = 0; // synthetic unstratified veneer check (clear sampled #67 lithified strata)
    column.preVolcanicCoverM = 3.0;
    column.preVolcanicSurface = material::Material::Gravel;
    expect(terrain::solidAt(column, direction, column.ground - 1.0) == material::Material::Gravel,
           "sediment thickness caps the rock column");
    expect(terrain::solidAt(column, direction, column.ground - 10.0) == material::Material::Granite
               && terrain::solidAt(column, direction, column.ground - 35.0) == material::Material::Basalt,
           "rock samples read the conserved felsic and mafic thicknesses");
    expect(terrain::solidAt(column, direction, column.ground - 75.0) == material::moltenMaterial(material::Material::Granite)
               && terrain::solidAt(column, direction, column.ground - 80.0) == material::moltenMaterial(material::Material::Basalt)
               && terrain::solidAt(column, direction, column.ground - 85.0) == material::Material::Eclogite,
           "the felsic melt, mafic melt and residue lie below the solid basalt in order");
    expect(terrain::solidAt(column, direction, column.ground + 0.1) == material::Material::Air
               && terrain::solidAt(column, direction, column.ground - 90.0) == material::Material::Peridotite,
           "material column has one exposed surface and a mantle floor");

    // 3. Whipple & Tucker (1999) lithology-coupled incision: unconsolidated sediment/arc erodes faster than crystalline craton.
    auto makeSlopePlanet = [&](petrology::Basement bm, bool withSedCover) {
        planet::Planet sp;
        sp.seed = 77;
        sp.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(2));
        const size_t m = size_t(sp.grid->cells);
        sp.ocean.surfaceWater = 1.0e18;
        sp.ocean.seaLevel = 0.0;
        sp.crust.basement.assign(m, bm);
        sp.climate.precipitation.assign(m, 1.2f);
        sp.ocean.oceanWet.assign(m, 0);
        sp.ocean.oceanMask.assign(m, 0.0f);
        sp.crust.felsic.assign(m, 0.0);
        sp.crust.basalt.assign(m, 0.0);
        sp.crust.sediment.assign(m, 0.0);
        sp.crust.basaltSediment.assign(m, 0.0);
        sp.topography.elevation.assign(m, 0.0f);
        sp.hydrology.freshwaterLevel.assign(m, float(ocean::DryWaterLevel));
        sp.hydrology.riverLevel.assign(m, float(ocean::DryWaterLevel));
        sp.ocean.marinePoolLevel.assign(m, ocean::DryWaterLevel);
        for (size_t i = 0; i < m; ++i) {
            const double z = sp.grid->centre[i].z;
            if (z < 0.0) {
                sp.ocean.oceanWet[i] = 1;
                sp.ocean.oceanMask[i] = 1.0f;
                sp.topography.elevation[i] = -500.0f;
                sp.crust.basalt[i] = 6000.0 * sp.grid->area[i];
            } else {
                sp.topography.elevation[i] = float(2000.0 * z);
                sp.crust.felsic[i] = 20000.0 * sp.grid->area[i];
                if (withSedCover) sp.crust.sediment[i] = 100.0 * sp.grid->area[i];
            }
        }
        return sp;
    };
    planet::Planet hardCraton = makeSlopePlanet(petrology::Basement::Craton, false);
    planet::Planet softSed = makeSlopePlanet(petrology::Basement::Arc, true);
    [&]() { auto _c = planet::planetHydrologyContext(hardCraton); return hydrology::erodeSurface(_c, 2.0e6); }();
    [&]() { auto _c = planet::planetHydrologyContext(softSed); return hydrology::erodeSurface(_c, 2.0e6); }();
    expect(softSed.ledger.eroded > hardCraton.ledger.eroded * 1.25,
           "unconsolidated sediment/arc erodes faster than hard crystalline craton bedrock",
           softSed.ledger.eroded, hardCraton.ledger.eroded);
}

void checkGeoEvents() {
    // 1. Dead/empty planet yields zero sites and zero events safely.
    {
        planet::Planet dead;
        dead.grid = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(2));
        const size_t n = size_t(dead.grid->cells);
        dead.lid.divergence.assign(n, 0.0f);
        dead.lid.strainRate.assign(n, 0.0f);
        dead.crust.basement.assign(n, petrology::Basement::Craton);
        dead.crust.magmaShare.assign(n, 0.0f);
        dead.ocean.oceanWet.assign(n, 0);
        const auto sites = planet::extractWorldGeoSites(dead);
        expect(sites.empty(), "tectonically dead planet yields zero seismic/volcanic sites");
        expect(planet::activeWorldGeoEvents(dead, sites, 100000.0).empty(), "dead planet yields zero active geo events");

        planet::Planet fed = dead;
        fed.tectonics.nucleated = true;
        fed.lid.solidLid.assign(n, 1000.0f);
        fed.lid.divergence[0] = 1e-7f;
        fed.crust.basement[0] = petrology::Basement::Arc;
        expect(planet::extractWorldGeoSites(fed).empty(), "an active rift or old arc cannot feed a chamber on its own");
        fed.lid.divergence[0] = 0.0f;
        fed.crust.felsic.resize(n);
        fed.crust.felsic[0] = 8000.0 * fed.grid->area[0];
        fed.volcanism.feed.resize(n);
        fed.volcanism.feed[0] = {1e-6, 0.0};
        const auto mafic = planet::extractWorldGeoSites(fed);
        expect(mafic.size() == 1 && mafic.front().kind == seismology::GeoEventKind::Eruption && !mafic.front().silicic
               && mafic.front().magmaSupplyM3S == fed.volcanism.feed[0].extrusiveM3S,
               "weak paid melt feeds a chamber even without contemporary rift or arc signals");
        fed.volcanism.feed[0].arcM3S = 1e-4 * fed.volcanism.feed[0].extrusiveM3S;
        const auto traceArc = planet::extractWorldGeoSites(fed);
        expect(traceArc.size() == 1 && !traceArc.front().silicic,
               "a trace fraction of hydrous melt preserves a basaltic chamber");
        fed.volcanism.feed[0].arcM3S = 0.5 * fed.volcanism.feed[0].extrusiveM3S;
        const auto arc = planet::extractWorldGeoSites(fed);
        expect(arc.size() == 1 && arc.front().silicic && arc.front().magmaSupplyM3S == mafic.front().magmaSupplyM3S
               && arc.front().silicaMassFraction > mafic.front().silicaMassFraction,
               "wedge melt enriches the chamber mixture without changing its total magma supply");
        fed.lid.solidLid[0] = 0.0f;
        expect(planet::extractWorldGeoSites(fed).empty(), "an open cell cannot hold a chamber even after recent melt extraction");

        // The molten Hadean has neither a brittle fault nor a pressurized chamber.
        planet::Planet hadean = fed;
        hadean.tectonics.nucleated = false;
        hadean.state.lithosphereM = 0.0;
        hadean.lid.solidLid.assign(n, 0.0f);
        hadean.lid.divergence.assign(n, -1.0e-7f);
        hadean.lid.strainRate.assign(n, 1.0e-7f);
        hadean.crust.magmaShare.assign(n, 1.0f);
        hadean.volcanism.vents = {{arc.front()}};
        [&]() { auto _c = planet::planetVolcanicVentContext(hadean); return volcanism::locateVolcanicVents(_c); }();
        const auto hSites = planet::extractWorldGeoSites(hadean);
        expect(hadean.volcanism.vents.empty() && hSites.empty(),
               "molten Hadean magma ocean publishes neither brittle faults nor retained chambers");
        expect(planet::activeWorldGeoEvents(hadean, hSites, 1e8).empty(), "molten crust does not hold a pressurized chamber");
    }

    // 2. An evolved L4 planet extracts spaced seismic zones and volcanic vents
    //    from the current terrain. Events follow Gutenberg–Richter and Kanamori.
    World w = makeWorld(42, 4.6e9, grid::PlanetaryGridSpec::fromLevels(4, 4, 6), 21, nullptr);
    double extrusionM3S = 0.0;
    for (const auto& feed : w.planet.volcanism.feed) {
        expect(std::isfinite(feed.extrusiveM3S) && feed.extrusiveM3S >= feed.arcM3S && feed.arcM3S >= 0.0,
               "hydrous melt is part of the paid extrusive volume rate");
        extrusionM3S += feed.extrusiveM3S;
    }
    const double sphereArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    const double extrusionKgM2s = extrusionM3S * petrology::BasaltDensity / sphereArea;
    expect(std::abs(extrusionKgM2s - w.planet.state.volcanicExtrusionKgM2s) <= 1e-12 * extrusionKgM2s,
           "per-cell extrusion rates sum to the paid planetary extrusion rate", extrusionKgM2s,
           w.planet.state.volcanicExtrusionKgM2s);
    int quakeSites = 0, volcSites = 0, subQuakeSites = 0;
    for (const seismology::GeoSite& s : w.geoSites) {
        if (s.kind == seismology::GeoEventKind::Earthquake) {
            ++quakeSites;
            expect(s.cell >= 0 && s.cell < w.planet.grid->cells &&
                   s.submarine == bool(w.planet.ocean.oceanWet[s.cell]),
                   "a seismic source uses the current water domain at its cell");
            if (s.submarine) ++subQuakeSites;
        } else {
            ++volcSites;
            expect(s.cell >= 0 && size_t(s.cell) < w.planet.volcanism.feed.size()
                   && s.magmaSupplyM3S == w.planet.volcanism.feed[s.cell].extrusiveM3S,
                   "published chambers recharge at the extracted surface supply");
        }
    }
    expect(quakeSites >= 4 && volcSites >= 2,
           "mature planet extracts seismic and volcanic sites from its evolving lid",
           double(quakeSites), double(volcSites));

    int seenQuakes = 0;
    double minMw = 99.0, maxMw = 0.0;
    for (int h = 0; h < 240; ++h) {
        const auto events = planet::activeWorldGeoEvents(w.planet, w.geoSites, w.instant.seconds + double(h) * 3600.0);
        for (const seismology::GeoEvent& ev : events) {
            if (ev.kind != seismology::GeoEventKind::Earthquake) continue;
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
        seismology::GeoEvent eq{};
        eq.id = 0x777ULL;
        eq.kind = seismology::GeoEventKind::Earthquake;
        eq.unitDir = geometry::Vec3{1.0, 0.0, 0.0};
        eq.startSeconds = 1000.0;
        eq.durationSec = 3600.0;
        eq.magnitude = 7.2;
        const std::vector<seismology::GeoEvent> evs{eq};
        const geometry::Vec3 dirNear = normalized(geometry::Vec3{1.0, 10.0 / (geometry::PlanetRadius * 0.001), 0.0});   // ~10 km away
        const geometry::Vec3 dirMid = normalized(geometry::Vec3{1.0, 80.0 / (geometry::PlanetRadius * 0.001), 0.0});    // ~80 km away
        const geometry::Vec3 dirFar = normalized(geometry::Vec3{0.0, 1.0, 0.0});                              // ~10,000 km away
        const seismology::SeismicShaking preArrive = seismology::seismicShakingAt(evs, dirMid, 1005.0);           // S-wave needs ~22.9 s
        const seismology::SeismicShaking nearShake = seismology::seismicShakingAt(evs, dirNear, 1006.0);
        const seismology::SeismicShaking midShake = seismology::seismicShakingAt(evs, dirMid, 1026.0);
        const seismology::SeismicShaking farShake = seismology::seismicShakingAt(evs, dirFar, 1026.0);
        expect(preArrive.pgaG == 0.0 && farShake.pgaG == 0.0,
               "no seismic shaking before S-wave arrival or beyond felt range", preArrive.pgaG, farShake.pgaG);
        expect(nearShake.pgaG > 0.15 && nearShake.intensity01 > 0.5 && nearShake.pgaG > midShake.pgaG * 3.0 && midShake.pgaG > 0.01,
               "Joyner-Boore GMPE attenuates PGA strongly with epicentral distance", nearShake.pgaG, midShake.pgaG);
    }

    std::printf("  [GeoEvents] %d seismic (%d sub) + %d vents | 10d: %d quakes (M%.1f..%.1f)\n",
                quakeSites, subQuakeSites, volcSites, seenQuakes, minMw, maxMw);
}

void checkMagmaDrainageFlexureAndShelves() {
    // 1. Sub-lid liquid magma drainage & convective cooling: excess liquid magma extending below
    //    solidLid drains back to the mantle with exact volume, enthalpy, and water conservation.
    {
        planet::Planet p = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        constexpr double planetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
        p.time = 200.0e6;
        p.climate.surfaceKelvin = 300.0;
        p.state.surfaceThermalResponse = 0.0;
        p.state.mantlePotentialKelvin = 1600.0;
        p.state.magmaOceanClosed = true;
        p.state.lithosphereM = 28'000.0;
        p.lid.solidLid.assign(n, 28'000.0f);
        std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 0.0);
        std::fill(p.mantle.divergence.begin(), p.mantle.divergence.end(), 0.0);
        p.lid.divergence.assign(n, 0.0f);
        p.crust.felsic.assign(n, 0.0);
        p.crust.basalt.assign(n, 0.0);
        p.crust.primordialMafic.clear();
        p.crust.sediment.assign(n, 0.0);
        p.crust.basaltSediment.assign(n, 0.0);
        p.crust.alteredCrust.assign(n, {});
        p.crust.magmaticCrust.assign(n, {});
        const double area0 = g.area[0];
        const double bas0 = 20'000.0 * area0;
        const double fel0 = 5'000.0 * area0;
        const double intrVol = 50'000.0 * area0;
        const double felMagVol = 5'000.0 * area0;
        const double intrH = intrVol * petrology::BasaltDensity * (petrology::SilicateFusionJkg + petrology::SilicateHeatCapacity * (1500.0 - 300.0));
        const double felMagH = felMagVol * petrology::FelsicDensity * (petrology::SilicateFusionJkg + petrology::SilicateHeatCapacity * (1100.0 - 300.0));
        const double intrW = intrVol * 0.01;
        const double felMagW = felMagVol * 0.02;
        p.crust.basalt[0] = bas0;
        p.crust.felsic[0] = fel0;
        p.crust.magmaticCrust[0].intrusion = {intrVol, intrH, intrW};
        p.crust.magmaticCrust[0].felsic = {felMagVol, felMagH, felMagW};
        p.ledger.initialFelsic = fel0 + felMagVol;
        p.ledger.interiorFelsic = 0.0;
        p.ledger.interiorBasalt = std::max(0.0, p.ledger.initialBasalt - bas0 - intrVol);
        p.ledger.magmaticWater = intrW + felMagW;
        p.ledger.waterInventory = p.ocean.surfaceWater + p.ledger.dissolvedWater + p.ledger.trappedWater
                                + p.ledger.boundWater + p.ledger.slabWater + p.ledger.magmaticWater
                                + p.ledger.iceSheetWater + p.ledger.escapedWater;
        const double storedBefore = intrH + felMagH;
        const double dtYears = 1.0e6;
        const double interiorBasaltBefore = p.ledger.interiorBasalt;
        planet::applyHeatPipeResult(p, magmatism::stepHeatPipes(planet::planetHeatPipesContext(p), dtYears));
        const double magmaM = p.crust.magmaticCrust.empty() ? 0.0
            : (p.crust.magmaticCrust[0].intrusion.volume + p.crust.magmaticCrust[0].felsic.volume + p.crust.magmaticCrust[0].lava.volume) / area0;
        const double maficMagmaM = p.crust.magmaticCrust.empty() ? 0.0
            : (p.crust.magmaticCrust[0].intrusion.volume + p.crust.magmaticCrust[0].lava.volume) / area0;
        double storedAfter = 0.0;
        for (const auto& m : p.crust.magmaticCrust)
            storedAfter += m.intrusion.enthalpy + m.lava.enthalpy + m.felsic.enthalpy;
        const double heatBudget = storedAfter + planetArea * (dtYears * astronomy::JulianYear)
            * (p.state.heatPipeFlux - p.state.magmaExtractionFlux);
        expect(maficMagmaM <= double(p.lid.solidLid[0]) + 1.0 && magmaM < 15'000.0 &&
                   p.ledger.interiorBasalt > interiorBasaltBefore + 15'000.0 * area0 &&
                   p.crust.felsic[0] > fel0 + 1'000.0 * area0 && p.ledger.interiorFelsic == 0.0 &&
                   std::abs(heatBudget - storedBefore) <= 1.0e-12 * storedBefore &&
                   tectonics::rockBudgetError(planet::planetRockBudgetInput(p)) < 1.0e-13 && waterBudgetError(p) < 1.0e-13,
               "excess sub-lid mafic magma drains conservatively while buoyant felsic melt crystallizes in crust",
               magmaM, std::abs(heatBudget - storedBefore) / storedBefore);
    }

    // 2. Bounded fractured-lithosphere elastic thickness (Burov & Diament 1995; Watts 2001):
    //    damaged orogens retain ~45% of intact effective elastic thickness (not 15% collapse).
    {
        planet::Planet flex = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const size_t n = size_t(flex.grid->cells);
        flex.time = astronomy::PresentAge;
        flex.climate.surfaceKelvin = 288.0;
        flex.state.surfaceThermalResponse = 0.0;
        flex.state.mantlePotentialKelvin = 1600.0;
        flex.lid.solidLid.assign(n, 120'000.0f);
        flex.crust.magmaShare.assign(n, 0.0f);
        flex.mantleTemp.assign(n, 0.0f);
        flex.crust.cratonKeel.assign(n, 0.0f);
        flex.crust.felsic.assign(n, 45'000.0 * flex.grid->area[0]);
        flex.tectonics.damage.assign(n, 1.0f);
        const double intactTe = tectonics::effectiveElasticThicknessM(planet::planetElasticThicknessInput(flex), 0, false);
        const double damagedTe = tectonics::effectiveElasticThicknessM(planet::planetElasticThicknessInput(flex), 0, true);
        const double intactMu = petrology::ByerleeHighFriction * (1.0 - physics::LiquidEquivalentDensity / petrology::FelsicDensity);
        const double expectedDamagedRatio = std::cbrt(petrology::MinFaultFriction / intactMu);
        expect(intactTe > 10'000.0 && std::abs(damagedTe / intactTe - expectedDamagedRatio) < 1.0e-5,
               "damaged lithosphere retains physical (MinFaultFriction / intactMu)^(1/3) effective elastic thickness",
               damagedTe / intactTe, expectedDamagedRatio);
    }

    // 3. Smooth passive-margin continental shelf taper in FelsicCreep and CICSAM abyssal-toe
    //    advection: spreads smoothly into thin shelf crust while keeping zero-felsic abyssal
    //    plains clean and preserving graded shelves under advection.
    {
        planet::Planet shelf = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& g = *shelf.grid;
        const size_t n = size_t(g.cells);
        shelf.time = astronomy::PresentAge;
        shelf.climate.surfaceKelvin = 300.0;
        shelf.state.surfaceThermalResponse = 0.0;
        shelf.state.mantlePotentialKelvin = 1650.0;
        shelf.lid.solidLid.assign(n, 20'000.0f);
        shelf.mantleTemp.assign(n, 0.0f);
        shelf.crust.cratonKeel.assign(n, 0.0f);
        shelf.crust.felsic.assign(n, 0.0);
        shelf.crust.basalt.assign(n, 0.0);
        shelf.crust.primordialMafic.clear();
        shelf.crust.sediment.assign(n, 0.0);
        shelf.crust.basaltSediment.assign(n, 0.0);
        shelf.crust.alteredCrust.assign(n, {});
        const size_t core = 0;
        const size_t margin = size_t(g.neighbors[core][0]);
        const size_t abyss = size_t(g.neighbors[core][1]);
        // Warm 2.5 km shelf margin receives lower-crustal spreading; 0 km abyssal seafloor stays zero.
        shelf.crust.felsic[core] = 32'000.0 * g.area[core];
        shelf.crust.felsic[margin] = 2'500.0 * g.area[margin];
        shelf.crust.sediment[margin] = 4'000.0 * g.area[margin]; // buried shelf warms past 650 K
        shelf.ledger.initialFelsic = shelf.crust.felsic[core] + shelf.crust.felsic[margin] + shelf.crust.sediment[margin];
        shelf.ledger.interiorBasalt = shelf.ledger.initialBasalt;
        const double marginBefore = shelf.crust.felsic[margin];
        tectonics::exchangeCrust(planet::planetCrustExchangeInput(shelf), 5.0e6);
        expect(shelf.crust.felsic[margin] > marginBefore + 1.0 && shelf.crust.felsic[abyss] == 0.0 &&
                   tectonics::rockBudgetError(planet::planetRockBudgetInput(shelf)) < 1.0e-13,
               "passive-margin shelf taper spreads into thin warm shelf crust without smearing into abyssal ocean",
               shelf.crust.felsic[margin] / g.area[margin], shelf.crust.felsic[abyss]);

        // Advect a graded continental shelf under rigid solid-body rotation: intermediate shelf
        // thicknesses survive smoothly without collapsing into a vertical 1-cell cliff or dissolving.
        planet::Planet adv = evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
        const auto& ga = *adv.grid;
        const size_t na = size_t(ga.cells);
        adv.lid.solidLid.assign(na, 80'000.0f);
        adv.crust.felsic.assign(na, 0.0);
        adv.crust.basalt.assign(na, 0.0);
        adv.crust.primordialMafic.clear();
        adv.crust.sediment.assign(na, 0.0);
        adv.crust.basaltSediment.assign(na, 0.0);
        double totalFelsicBefore = 0.0;
        for (size_t i = 0; i < na; ++i) {
            const double x = ga.centre[i].x;
            double thickM = 0.0;
            if (x > 0.55) thickM = 35'000.0;
            else if (x > 0.25) thickM = 35'000.0 * (x - 0.25) / 0.30; // graded shelf
            adv.crust.felsic[i] = thickM * ga.area[i];
            totalFelsicBefore += adv.crust.felsic[i];
        }
        adv.ledger.initialFelsic = totalFelsicBefore;
        adv.ledger.interiorBasalt = adv.ledger.initialBasalt;
        std::vector<double> rotFlux(ga.edges.size(), 0.0);
        const geometry::Vec3 omega{0.0, 0.0, 0.05 / geometry::PlanetRadius};
        for (size_t e = 0; e < ga.edges.size(); ++e) {
            const auto& edge = ga.edges[e];
            const geometry::Vec3 mid = normalized(ga.centre[size_t(edge.left)] + ga.centre[size_t(edge.right)]);
            rotFlux[e] = dot(cross(omega, mid) * geometry::PlanetRadius, edge.normal) * edge.length;
        }
        for (int s = 0; s < 25; ++s) tectonics::moveCrust(planet::planetCrustTransportContext(adv), rotFlux, 1.0e6, nullptr);
        int shelfCells = 0, cleanAbyssCells = 0;
        double totalFelsicAfter = 0.0;
        for (size_t i = 0; i < na; ++i) {
            const double h = adv.crust.felsic[i] / ga.area[i];
            totalFelsicAfter += adv.crust.felsic[i];
            if (h >= 3'000.0 && h <= 28'000.0) ++shelfCells;
            if (h < 10.0) ++cleanAbyssCells;
        }
        expect(shelfCells >= 20 && cleanAbyssCells >= int(na / 2) &&
                   std::abs(totalFelsicAfter - totalFelsicBefore) <= 1.0e-13 * totalFelsicBefore &&
                   tectonics::rockBudgetError(planet::planetRockBudgetInput(adv)) < 1.0e-13,
               "continental shelf advection preserves graded shelf cells and clean zero-felsic abyssal plains",
               double(shelfCells), double(cleanAbyssCells));
    }
}

} // namespace

void testSphereFirst() {
    checkIcoGrid();
    checkSpectralBasis();
    checkOceanGyresAndUpwelling();
    checkLithology();
    checkGeoEvents();
    checkMagmaDrainageFlexureAndShelves();
    checkSphereWorld();
    checkSphereBitDeterminism();
}
