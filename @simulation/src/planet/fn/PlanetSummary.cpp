#include "planet/fn/WorldSnapshot.hpp"

#include "astronomy/fn/DeepTime.hpp"
#include "weather/constant/Weather.hpp"

#include <algorithm>

namespace derivean::planet {
namespace {

const char* classifyStageLabel(const Planet& planet) noexcept {
    const bool hasOcean = planet.ocean.surfaceWater > 0.0;
    if (!planet.state.magmaOceanClosed) {
        return hasOcean ? "Ocean condensation" : "Magma ocean cooling";
    }
    if (!hasOcean) {
        return planet.climate.surfaceKelvin > 1200.0 ? "Red giant remelting" : "Dry stagnant lid";
    }
    if (planet.climate.surfaceKelvin > 335.0) return "Moist greenhouse";
    return "Plate tectonics";
}

// Voronoi-area-weighted land fraction so irregular / polar cells carry exact physical area weight.
double computeWeightedLandFraction(const Planet& planet) noexcept {
    const size_t n = planet.topography.elevation.size();
    if (n == 0) return 0.0;
    const bool hasOcean = planet.ocean.surfaceWater > 0.0 && planet.ocean.seaLevel > -50000.0;
    if (!hasOcean) return planet.state.magmaOceanClosed ? 1.0 : 0.0;
    const bool hasAreas = planet.grid && planet.grid->area.size() == n;
    const bool hasWet = planet.ocean.oceanWet.size() == n;
    double dryArea = 0.0;
    double totalArea = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double w = hasAreas ? planet.grid->area[i] : 1.0;
        totalArea += w;
        const bool isDry = hasWet ? (planet.ocean.oceanWet[i] == 0)
                                  : (double(planet.topography.elevation[i]) > planet.ocean.seaLevel);
        if (isDry) dryArea += w;
    }
    return totalArea > 0.0 ? std::clamp(dryArea / totalArea, 0.0, 1.0) : 0.0;
}

} // namespace

grid::PlanetaryGridSpec productionGridSpec() noexcept {
    return grid::PlanetaryGridSpec::standard();
}

grid::PlanetaryGridSpec planetGridSpec(const Planet& planet) noexcept {
    if (planet.grids.tectonic) return planet.grids.spec;
    if (planet.grid) {
        const int32_t lvl = planet.grid->level;
        return grid::PlanetaryGridSpec::fromLevels(lvl, lvl, lvl <= 5 ? lvl + 2 : (lvl == 6 ? 7 : lvl));
    }
    return productionGridSpec();
}

bool matchesProductionProfile(const Planet& planet) noexcept {
    return matchesGridSpec(planet, productionGridSpec());
}

bool matchesGridSpec(const Planet& planet, grid::PlanetaryGridSpec spec) noexcept {
    return planet.grid != nullptr && planetGridSpec(planet) == spec;
}

double computeLandFraction(const Planet& planet) noexcept {
    return computeWeightedLandFraction(planet);
}

PlanetSummary planetMeta(const Planet& planet) noexcept {
    PlanetSummary s{};
    s.seed = planet.seed;
    s.gridSpec = planetGridSpec(planet);
    s.ageYears = planet.time;
    s.pendingYears = planet.pendingYears;
    s.surfaceKelvin = planet.climate.surfaceKelvin;
    s.co2Bar = planet.state.co2Bar;
    s.lithosphereKm = planet.state.lithosphereM * 0.001;
    s.seaLevel = planet.ocean.seaLevel;
    s.salinity = planet.ocean.salinity;
    s.marineBio = planet.state.marineBio;
    s.weatherDatumM = weather::weatherDatum(planet.climate);
    s.primitiveSilicaMassFraction = planet.primitiveSilicaMassFraction;
    s.magneticFieldMicroT = planet.state.magneticFieldMicroT;
    s.magneticPolarity = planet.state.magneticPolarity;
    s.reversalFactor = planet.state.reversalFactor;
    s.snowballActive = planet.state.snowballActive;
    s.hasOcean = planet.ocean.surfaceWater > 0.0 && planet.ocean.seaLevel > -50000.0;
    s.magmaOceanClosed = planet.state.magmaOceanClosed;
    s.nucleated = planet.tectonics.nucleated;
    s.hasVolcanicDeposits = planet.volcanicDeposits != nullptr;
    s.tideMoments = planet.ocean.tideMoments;
    s.stageLabel = classifyStageLabel(planet);
    s.eventCount = planet.events.events.size();
    s.lastGeologyStatus = planet.lastGeologyStatus;
    return s;
}

PlanetSummary summarizePlanet(const Planet& planet) {
    PlanetSummary s = planetMeta(planet);
    s.landFraction = computeWeightedLandFraction(planet);
    return s;
}

void syncPlanetRotationClock(Planet& planet) {
    const astronomy::PlanetaryRotation rot = astronomy::planetaryRotationAt(planet.time);
    planet.mantle.dayHours = rot.dayHours;
    planet.mantle.omega = rot.omegaRadPerSec;
}

void resetPlanetPendingYears(Planet& planet) noexcept {
    planet.pendingYears = 0.0;
}

bool hasPublishedSurface(const Planet& planet) noexcept {
    if (!planet.grid) return false;
    const size_t n = size_t(planet.grid->cells);
    return planet.publishedSurfaceAgeYears >= 0.0
        && planet.publishedSurfaceAgeYears == planet.time
        && planet.ocean.seaSurfaceTemp.size() == n;
}

std::shared_ptr<const Planet> makeGlobePreviewSnapshot(const Planet& pl) {
    auto snap = std::make_shared<Planet>();
    snap->grids = pl.grids;
    snap->grid = pl.grid;
    snap->seed = pl.seed;
    snap->time = pl.time;
    snap->pendingYears = pl.pendingYears;
    snap->publishedSurfaceAgeYears = pl.publishedSurfaceAgeYears;
    snap->ocean.seaLevel = pl.ocean.seaLevel;
    snap->ocean.surfaceWater = pl.ocean.surfaceWater;
    snap->ocean.oceanWet = pl.ocean.oceanWet;
    snap->ocean.marinePoolLevel = pl.ocean.marinePoolLevel;
    snap->ocean.oceanMask = pl.ocean.oceanMask;
    snap->hydrology.freshwaterVolume = pl.hydrology.freshwaterVolume;
    snap->hydrology.freshwaterLevel = pl.hydrology.freshwaterLevel;
    snap->hydrology.riverDischarge = pl.hydrology.riverDischarge;
    snap->climate.surfaceKelvin = pl.climate.surfaceKelvin;
    snap->climate.weatherDatumM = pl.climate.weatherDatumM;
    snap->climate.temperature = pl.climate.temperature;
    snap->climate.precipitation = pl.climate.precipitation;
    snap->primitiveSilicaMassFraction = pl.primitiveSilicaMassFraction;
    snap->state = pl.state;
    snap->topography.elevation = pl.topography.elevation;
    snap->topography.macroGrad = pl.topography.macroGrad;
    snap->topography.curvature = pl.topography.curvature;
    snap->crust.geotherm = pl.crust.geotherm;
    snap->crust.digFloor = pl.crust.digFloor;
    snap->crust.basement = pl.crust.basement;
    snap->crust.felsic = pl.crust.felsic;
    snap->crust.basalt = pl.crust.basalt;
    snap->crust.sediment = pl.crust.sediment;
    snap->crust.basaltSediment = pl.crust.basaltSediment;
    snap->crust.magmaShare = pl.crust.magmaShare;
    snap->crust.magmaticCrust = pl.crust.magmaticCrust;
    snap->crust.alteredCrust = pl.crust.alteredCrust;
    snap->lid.solidLid = pl.lid.solidLid;
    snap->tectonics.nucleated = pl.tectonics.nucleated;
    snap->tectonics.fabric = pl.tectonics.fabric;
    snap->impacts.craters = pl.impacts.craters;
    snap->volcanism.vents = pl.volcanism.vents;
    snap->events = pl.events;
    snap->landform = pl.landform;
    snap->riverWater = pl.riverWater;
    snap->volcanicDeposits = pl.volcanicDeposits;
    return snap;
}

const std::vector<PlanetaryEvent>& planetEvents(const Planet& planet) noexcept {
    return planet.events.events;
}

const std::vector<volcanism::VolcanicVent>& planetVolcanicVents(const Planet& planet) noexcept {
    return planet.volcanism.vents;
}

const volcanism::VolcanicDepositSnapshot* planetVolcanicDeposits(const Planet& planet) noexcept {
    return planet.volcanicDeposits.get();
}

} // namespace derivean::planet
