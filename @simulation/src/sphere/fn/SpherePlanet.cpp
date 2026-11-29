// Continuous planetary evolution driver on S²: molten Hadean origin -> condensed ocean ->
// Archean supercontinent assembly -> brittle rifting & rigid SO(3) Euler-pole continental drift ->
// subduction cordilleras, collision sutures, mid-ocean ridges & Priority-Flood river erosion.
#include "sphere/fn/SpherePlanet.hpp"
#include "sphere/fn/VolcanicTerrain.hpp"
#include "core/fn/Exact.hpp"

#include "astronomy/fn/DeepTime.hpp"
#include "climate/type/Climate.hpp"
#include "core/fn/Hash.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "planet/constant/Scale.hpp"
#include "planet/fn/Heat.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/Impacts.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/MagmaComposition.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "sphere/fn/SphereTectonics.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double StepYears = 50.0 * Myr;             // geological integration step from Hadean to target age
constexpr double LiveStepThreshold = 1.0e5;          // yr accumulated in live play before geological update
constexpr double EarthOceanVolume = 1.04e18;         // m³ finite global water inventory (~27-32% emergent land!)
constexpr double TotalFelsicInventory = 9.0e18;      // m³ finite felsic crust + sediment + interior mantle budget
constexpr double TotalBasaltInventory = 4.5e19;      // m³ finite mafic crust + upper mantle reservoir
constexpr double MatureSalinity = 35.0;              // kg/m³
constexpr double SalinityTime = 1.5e9;               // yr

void publishHydrology(SpherePlanet& planet) {
    erodeSphereSurface(planet, 0.0);
    solveSphereSeaLevel(planet);
}

void runFluvialErosion(SpherePlanet& planet, Workers* workers) {
    if (planet.surfaceWater <= 0.0) return;
    // Relax the young relief for a tenth of its wet age, at most 450 Myr. This is a
    // startup approximation for missing erosion during the coarse tectonic history.
    constexpr double PassYears = 45.0 * Myr;
    const double exposure = std::clamp((planet.time - RainStart) * 0.1, 0.0, 10 * PassYears);
    finalizeSphereClimate(planet, nullptr, workers);
    for (double elapsed = 0.0; elapsed < exposure; elapsed += PassYears) {
        erodeSphereSurface(planet, std::min(PassYears, exposure - elapsed));
        updateSphereElevation(planet, workers);
        solveSphereSeaLevel(planet);
    }
}

void runGeologicalStep(SpherePlanet& planet, double dtYears, bool rasterize, Workers* workers) {
    planet.surfaceKelvin = coolingSurface(planet.time);
    planet.surfaceWater = std::max(0.0, planet.ledger.waterInventory * condensedShare(planet.time));
    const bool hasOcean = planet.surfaceWater > 0.0;

    std::vector<double> blanketing, slabCooling, emptyTorque;
    projectTectonicFeedbackToMantle(planet, blanketing, slabCooling);
    stepSphereMantle(planet.mantle, blanketing, slabCooling, emptyTorque, planet.time, dtYears, hasOcean);
    stepSphereTectonics(planet, dtYears);
    if (rasterize) {
        rasterizeTectonicsToPlanet(planet, workers);
        updateSphereElevation(planet, workers);
    }
    const double prevTime = planet.time;
    planet.time += dtYears;
    planet.surfaceKelvin = coolingSurface(planet.time);
    planet.surfaceWater = std::max(0.0, planet.ledger.waterInventory * condensedShare(planet.time));
    planet.salinity = MatureSalinity * (1.0 - exact::exp(-std::max(0.0, planet.time - RainStart) / SalinityTime));
    stepPlanetaryImpacts(planet, prevTime, planet.time);
}

} // namespace

bool stepSpherePlanet(SpherePlanet& planet, double dtYears) {
    if (dtYears <= 0.0) return false;
    planet.pendingYears += dtYears;

    if (planet.pendingYears < LiveStepThreshold) {
        const double liveTime = planet.time + planet.pendingYears;
        const double secondsPerDay = std::max(14400.0, solarDay(deepTimeAt(liveTime).siderealDay));
        planet.mantle.dayHours = secondsPerDay / 3600.0;
        planet.mantle.omega = 2.0 * std::numbers::pi / secondsPerDay;
        return false;
    }

    // Advance live geology in fixed `LiveStepThreshold` (100 kyr) quanta so live fluvial erosion integrates
    // actual elapsed time and produces identical results regardless of command batching (DREV-016).
    // Expensive plate rasterization & climate re-fetch run on a fixed planet-time cadence (20 Myr), strictly
    // independent of how calls are batched, while mantle/tectonics/erosion/elevation/sea level advance every 100 kyr.
    constexpr double TectonicRasterCadence = 20.0 * Myr;
    while (planet.pendingYears >= LiveStepThreshold) {
        const double prevTime = planet.time;
        const bool hadWater = planet.surfaceWater > 0.0;
        planet.pendingYears -= LiveStepThreshold;
        const bool rasterDue = std::floor((prevTime + LiveStepThreshold) / TectonicRasterCadence)
                            != std::floor(prevTime / TectonicRasterCadence);
        runGeologicalStep(planet, LiveStepThreshold, rasterDue, nullptr);
        const bool craterExcavated = applyCratersToPlanet(planet);
        const bool waterAppeared = !hadWater && planet.surfaceWater > 0.0;
        if (rasterDue || waterAppeared || craterExcavated) {
            if (craterExcavated) updateSphereElevation(planet);
            solveSphereSeaLevel(planet);
        }
        if (planet.surfaceWater > 0.0) {
            erodeSphereSurface(planet, LiveStepThreshold);
            updateSphereElevation(planet);
            solveSphereSeaLevel(planet);
        }
        if (rasterDue || waterAppeared) finalizeSphereClimate(planet);
        publishHydrology(planet);
        locateVolcanicVents(planet);
    }
    const double liveTime = planet.time + planet.pendingYears;
    const double secondsPerDay = std::max(14400.0, solarDay(deepTimeAt(liveTime).siderealDay));
    planet.mantle.dayHours = secondsPerDay / 3600.0;
    planet.mantle.omega = 2.0 * std::numbers::pi / secondsPerDay;
    return true;
}

SpherePlanet evolveSpherePlanet(uint64_t seed, double time, int icoLevel, Workers* workers) {
    SpherePlanet planet;
    planet.seed = seed;
    planet.time = 0.0;
    planet.primitiveSilicaMassFraction = seedPrimitiveSilica(seed);
    planet.grid = std::make_shared<const IcoGrid>(makeIcoGrid(icoLevel));
    const IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);

    // Primordial molten Earth (t = 0): zero felsic continents, uniform thin primordial mafic skin,
    // all finite felsic potential still undifferentiated inside the hot convecting magma mantle!
    planet.mantle = makeSphereMantle(seed, 0.0, 21);
    {
        const SpectralBasis& mb = planet.mantle.basis;
        planet.mantleCellBin.resize(n);
        for (size_t i = 0; i < n; ++i) {
            const Vec3 u = grid.centre[i];
            const double lat = exact::asin(std::clamp(u.z, -1.0, 1.0));
            double lon = exact::atan2(u.y, u.x);
            if (lon < 0.0) lon += 2.0 * std::numbers::pi;
            int j = 0;
            while (j + 1 < mb.nLat && mb.lat[size_t(j + 1)] > lat) ++j;
            const int ii = int(std::floor(lon / (2.0 * std::numbers::pi) * double(mb.nLon))) % mb.nLon;
            planet.mantleCellBin[i] = uint32_t(size_t(j) * size_t(mb.nLon) + size_t(ii));
        }
    }
    planet.tectonics = SphereTectonics{};
    planet.tectonics.seed = seed;
    planet.felsic.assign(n, 0.0);
    planet.basalt.assign(n, 0.0);
    planet.sediment.assign(n, 0.0);
    planet.basaltSediment.assign(n, 0.0);
    planet.crustAge.assign(n, 0.0f);
    planet.meltTime.assign(n, 0.0f);
    planet.magmaShare.assign(n, 1.0f);
    planet.viscosity.assign(n, 1.0f);
    planet.velocity.assign(n, Vec3{});
    planet.divergence.assign(n, 0.0f);
    planet.strainRate.assign(n, 0.0f);
    planet.mantleTemp.assign(n, 0.0f);
    planet.basement.assign(n, Basement::Primordial);
    planet.elevation.assign(n, 0.0f);
    planet.oceanWet.assign(n, 0);
    planet.oceanMask.assign(n, 1.0f);
    planet.macroGrad.assign(n, Vec3{});
    planet.crust.assign(n, 0.0f);
    planet.temperature.assign(n, 1800.0f);
    planet.precipitation.assign(n, 0.0f);
    planet.geotherm.assign(n, 0.06f);
    planet.digFloor.assign(n, 3000.0f);
    planet.riverDischarge.assign(n, 0.0f);
    planet.oceanCurrent.assign(n, Vec3{});
    planet.seaSurfaceTemp.assign(n, 271.35f);
    planet.oceanSalinity.assign(n, 0.0f);
    planet.oceanUpwelling.assign(n, 0.0f);
    planet.seaIce.assign(n, 0.0f);

    planet.ledger.waterInventory = EarthOceanVolume * ranged(hash(stream(seed, 0x57415452), 1), 0.96, 1.04);
    planet.ledger.initialFelsic = TotalFelsicInventory * ranged(hash(stream(seed, 0x46454c53), 1), 0.92, 1.08);
    planet.ledger.interiorFelsic = planet.ledger.initialFelsic;
    double surfaceBasalt = 0.0;
    for (size_t i = 0; i < n; ++i) {
        planet.basalt[i] = 4500.0 * grid.area[i];
        surfaceBasalt += planet.basalt[i];
    }
    planet.ledger.initialBasalt = TotalBasaltInventory;
    planet.ledger.interiorBasalt = TotalBasaltInventory - surfaceBasalt;

    planet.surfaceKelvin = coolingSurface(0.0);
    planet.surfaceWater = 0.0;
    rasterizeTectonicsToPlanet(planet, workers);
    updateSphereElevation(planet, workers);

    if (time > 0.0) {
        const int steps = std::max(1, int(std::ceil(time / StepYears)));
        for (int s = 0; s < steps; ++s) {
            // A different requested age shares the same prefix. Only the last interval is shortened.
            runGeologicalStep(planet, std::min(StepYears, time - planet.time), s % 6 == 0, workers);
        }
    }
    planet.time = time;
    planet.surfaceKelvin = coolingSurface(time);
    planet.surfaceWater = std::max(0.0, planet.ledger.waterInventory * condensedShare(time));
    planet.salinity = MatureSalinity * (1.0 - exact::exp(-std::max(0.0, time - RainStart) / SalinityTime));

    // Final high-precision rasterization + conservative basin cratering + sea level + global Priority-Flood river erosion!
    rasterizeTectonicsToPlanet(planet, workers);
    applyCratersToPlanet(planet);
    updateSphereElevation(planet, workers);
    solveSphereSeaLevel(planet);
    runFluvialErosion(planet, workers);
    finalizeSphereClimate(planet, nullptr, workers);
    publishHydrology(planet);
    locateVolcanicVents(planet);
    return planet;
}

} // namespace derivean::sim
