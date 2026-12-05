#include "planet/fn/SurfaceContext.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/type/Planet.hpp"
#include "planet/type/World.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "terrain/fn/Terrain.hpp"
#include "volcanism/fn/VolcanicEvents.hpp"
#include "volcanism/fn/VolcanicFlow.hpp"
#include "weather/fn/Climate.hpp"

#include <algorithm>

namespace derivean::planet {
namespace {

volcanism::VolcanicSurfaceSample samplePlanetVolcanicSurface(const void* user, geometry::Vec3 unitDir, double footprintM) {
    const auto& planet = *static_cast<const Planet*>(user);
    const auto col = terrain::sampleTerrain(planetTerrainContext(planet), unitDir, nullptr, footprintM);
    const double waterHead = std::max({col.oceanConnected ? col.seaLevel : ocean::DryWaterLevel,
                                       col.freshwaterLevel, col.riverLevel});
    return {
        col.ground, waterHead, col.temperatureK, col.preVolcanicCoverM, col.cover,
        col.surface, col.preVolcanicSurface, col.volcanicDeposit,
    };
}

} // namespace

hydrology::HydrologyContext planetHydrologyContext(Planet& planet) {
    double lapseKPerM = 0.0065, tropoK = 216.65;
    if (planet.state.surfacePressurePa > 0.0 && planet.climate.surfaceKelvin > 0.0) {
        const bool hasOcean = planet.ocean.surfaceWater > 0.0 && planet.ocean.seaLevel > ocean::DryWaterLevel * 0.5;
        lapseKPerM = radiation::environmentalAirState(
            {planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5},
            planet.state.surfacePressurePa, std::max(150.0, planet.climate.surfaceKelvin), hasOcean).lapseKelvinPerM;
        tropoK = planetTropopauseKelvin(planet);
    }
    return {
        *planet.grid, planet.crust, planet.topography, planet.ocean, planet.hydrology,
        planet.climate.temperature, planet.climate.precipitation,
        planet.ledger.boundWater, planet.ledger.eroded, planet.ledger.deposited,
        planet.ledger.waterInventory, planet.riverWater ? planet.riverWater->volumeM3 : 0.0,
        planet.ice.thicknessM, lapseKPerM, tropoK, &planet.tectonics.fabric, planet.ice.ablationMeltM3Yr,
        planet.ice.basalSlideSpeedMYr, planet.ice.basalMeltMYr,
    };
}

landform::LandformColumnContext planetLandformColumnContext(const Planet& planet) {
    return {
        *planet.grid, planet.crust, planet.topography, planet.ocean, planet.hydrology,
        planet.climate.temperature, planet.climate.precipitation, planet.landform.get(),
    };
}

channels::ChannelEvolutionContext planetChannelEvolutionContext(const Planet& planet) {
    return {*planet.grid, planet.crust, planet.lid, planet.topography, planet.ocean, planet.hydrology};
}

channels::ChannelFlowContext planetChannelFlowContext(const Planet& planet) {
    return {*planet.grid, planet.topography, planet.landform.get()};
}

channels::RiverWaterContext planetRiverWaterContext(Planet& planet) {
    return {
        *planet.grid, planet.crust, planet.topography, planet.ocean, planet.hydrology,
        planet.climate.temperature, planet.climate.precipitation, planet.landform.get(),
        planet.riverWater, planet.ledger.waterInventory,
    };
}

channels::RiverSampleContext planetRiverSampleContext(const Planet& planet) {
    return {*planet.grid, planet.landform.get(), planet.riverWater.get()};
}

geomorphology::AdvanceLandformContext planetAdvanceLandformContext(Planet& planet) {
    return {
        planet.grid, planet.crust, planet.lid, planet.topography, planet.ocean, planet.hydrology,
        planet.climate.temperature, planet.climate.precipitation, planet.time, planet.landform,
        planet.grids.catchmentDetail,
    };
}

geomorphology::HypsometryInput planetHypsometryInput(const Planet& planet) {
    return {planet.grid.get(), planet.crust, planet.lid, planet.topography, planet.ocean, planet.state.lithosphereM};
}

aeolian::AeolianContext planetAeolianContext(Planet& planet) {
    return {
        planet.grid.get(), planet.crust, planet.lid, planet.topography, planet.ocean, planet.hydrology,
        planet.climate.temperature, planet.climate.precipitation,
        planet.climate.surfaceKelvin, planet.climate.weatherDatumM, planetTropopauseKelvin(planet),
        vaporWaterVolume(planet), planet.state.surfacePressurePa, planet.state.co2Bar,
        planet.state.oxygenBar, planet.state.landFlora, planet.state.lithosphereM, planet.mantle.omega,
    };
}

weather::WeatherSurfaceContext planetWeatherSurfaceContext(const Planet& planet) {
    return {planet.grid.get(), planet.crust, planet.topography, planet.ocean, planet.hydrology, planet.climate.weatherDatumM};
}

weather::ClimateContext planetClimateContext(Planet& planet) {
    const double ledgerSaltKg = (planet.ledger.oceanSaltKg > 0.0 || planet.ocean.salinity <= 0.0)
        ? planet.ledger.oceanSaltKg : -1.0;
    return {
        planet.grid.get(), planet.crust, planet.topography, planet.ocean, planet.hydrology,
        planet.climate, planet.mantleTemp, planet.time, planet.mantle.omega,
        planet.state.co2Bar, planet.state.oxygenBar, planet.state.surfacePressurePa,
        planet.state.boilingKelvin, planet.state.surfaceThermalResponse, planetTropopauseKelvin(planet),
        &planet.tectonics.fabric, {},
        planet.grids.synoptic.get(), planet.grids.tectonicToSynoptic.get(),
        0.0, ledgerSaltKg, planet.ice.ablationMeltM3Yr,
    };
}

weather::SpectralAirContext planetSpectralAirContext(const Planet& planet) {
    return {
        planet.grid.get(), planet.crust, planet.topography, planet.ocean, planet.hydrology, planet.climate,
        planet.seed, planet.time, planet.mantle.omega, planet.state.co2Bar, planet.state.oxygenBar,
        planet.state.surfacePressurePa, planet.state.boilingKelvin, planet.state.bondAlbedo,
        planet.state.mantleHeatFlux, planetTropopauseKelvin(planet), vaporWaterVolume(planet),
        rockWaterVolume(planet), planet.ledger.iceSheetWater, planet.ledger.escapedWater,
        planet.riverWater ? planet.riverWater->volumeM3 : 0.0,
    };
}

carbon::CarbonView planetCarbonView(const Planet& planet) {
    return {
        planet.grid.get(), planet.crust, planet.lid, planet.tectonics, planet.topography,
        planet.ocean, planet.hydrology, planet.climate, planet.carbon,
        planet.state.co2Bar, planet.state.oxygenBar, planet.state.surfacePressurePa,
        planet.state.boilingKelvin, planet.state.mantlePotentialKelvin, planet.state.equilibratingMeltKgM2,
        planet.state.lithosphereM, planet.state.landFlora, planet.state.ridgeMagmaKm3Yr,
        planet.state.felsicMaturity, planet.ledger.initialBasalt, planet.ledger.initialFelsic,
        vaporWaterVolume(planet), planet.state.magmaOceanClosed,
    };
}

carbon::CarbonContext planetCarbonContext(Planet& planet) {
    return {
        planet.grid.get(), planet.crust, planet.lid, planet.tectonics, planet.topography,
        planet.ocean, planet.hydrology, planet.climate, planet.carbon,
        planet.state.co2Bar, planet.state.oxygenBar, planet.state.surfacePressurePa,
        planet.state.boilingKelvin, planet.state.mantlePotentialKelvin, planet.state.equilibratingMeltKgM2,
        planet.state.lithosphereM, planet.state.landFlora, planet.state.ridgeMagmaKm3Yr,
        planet.state.felsicMaturity, planet.ledger.initialBasalt, planet.ledger.initialFelsic,
        vaporWaterVolume(planet), planet.state.magmaOceanClosed,
    };
}

impacts::ImpactView planetImpactView(const Planet& planet) {
    return {
        planet.grid.get(), planet.crust, planet.topography, planet.ocean, planet.hydrology,
        planet.climate, planet.impacts, planet.mantleTemp, planet.seed, planet.time,
        planet.state.co2Bar, planet.state.oxygenBar, planet.state.surfacePressurePa,
        planet.state.surfaceThermalResponse,
    };
}

impacts::ImpactContext planetImpactContext(Planet& planet) {
    const double nonBoundRock = planet.ledger.dissolvedWater + planet.ledger.trappedWater
                              + planet.ledger.slabWater + planet.ledger.magmaticWater;
    return {
        planet.grid.get(), planet.crust, planet.lid, planet.tectonics, planet.topography,
        planet.ocean, planet.hydrology, planet.climate, planet.impacts, planet.mantleTemp,
        planet.seed, planet.time, planet.mantle.omega, planet.state.co2Bar, planet.state.oxygenBar,
        planet.state.surfacePressurePa, planet.state.boilingKelvin, planet.state.mantlePotentialKelvin,
        planet.state.lithosphereM, planet.state.surfaceThermalResponse, planetTropopauseKelvin(planet),
        planet.ledger.boundWater, planet.ledger.waterInventory, nonBoundRock,
        planet.ledger.iceSheetWater, planet.ledger.escapedWater,
    };
}

seismology::SeismicSiteInput planetSeismicSiteInput(const Planet& planet) {
    return {planet.grid.get(), planet.lid, planet.crust, planet.ocean, planet.tectonics.nucleated};
}

volcanism::VolcanicSiteInput planetVolcanicSiteInput(const Planet& planet) {
    return {
        planet.grid.get(), planet.lid, planet.crust, planet.topography, planet.ocean,
        planet.hydrology, planet.volcanism, planet.mantleTemp, planet.state.mantlePotentialKelvin,
        planet.state.lithosphereM, planet.primitiveSilicaMassFraction, planet.tectonics.nucleated,
    };
}

volcanism::SurfaceSampler planetVolcanicSurfaceSampler(const Planet& planet) {
    return {&samplePlanetVolcanicSurface, &planet};
}

volcanism::VolcanicVentContext planetVolcanicVentContext(Planet& planet) {
    return {planetVolcanicSiteInput(planet), planet.volcanism, planetVolcanicSurfaceSampler(planet)};
}

volcanism::VolcanicAshContext planetVolcanicAshContext(const Planet& planet,
                                                       const volcanism::VolcanicFlowState* flowState) {
    return {planet.climate.weatherDatumM, planet.volcanicDeposits.get(),
            planetVolcanicSurfaceSampler(planet), flowState};
}

volcanism::VolcanicFlowContext planetVolcanicFlowContext(Planet& planet, uint64_t geologyRevision) {
    return {planet.grid.get(), planet.crust, planet.ledger.magmaticWater, planet.ledger.interiorFelsic,
            planet.ledger.interiorBasalt, planet.ledger.liveVolcanicFelsic, planet.ledger.liveVolcanicBasalt,
            planet.climate.weatherDatumM, planet.volcanicDeposits, planetVolcanicSurfaceSampler(planet),
            &planet.state.co2Bar, nullptr, geologyRevision};
}

terrain::TerrainContext planetTerrainContext(const Planet& planet, const geomorphology::CascadeSampleProvider* cascade) {
    return {
        *planet.grid, planet.crust, planet.lid, planet.topography, planet.ocean,
        planet.hydrology, planet.climate, planet.impacts, planet.mantleTemp,
        planet.landform.get(), planet.riverWater.get(), planet.volcanicDeposits.get(),
        planet.seed, planet.time, planet.state.surfaceThermalResponse,
        planet.state.mantlePotentialKelvin, planet.state.surfacePressurePa,
        planet.state.lithosphereM, planet.primitiveSilicaMassFraction,
        &planet.tectonics.fabric, &planet.ice, cascade,
    };
}
terrain::TerrainContext planetTerrainContext(const World& world) { return planetTerrainContext(world.planet, world.cascade.get()); }

std::vector<seismology::GeoSite> extractWorldGeoSites(const Planet& planet) {
    auto sites = seismology::extractSeismicSites(planetSeismicSiteInput(planet));
    auto vents = volcanism::extractVolcanicSites(planetVolcanicSiteInput(planet));
    sites.insert(sites.end(), vents.begin(), vents.end());
    return sites;
}

std::vector<seismology::GeoEvent> activeWorldGeoEvents(const Planet& planet,
                                                       const std::vector<seismology::GeoSite>& sites,
                                                       double calendarSeconds) {
    auto events = seismology::activeEarthquakes(planet.seed, sites, calendarSeconds);
    auto eruptions = volcanism::activeVolcanicEruptions(sites, calendarSeconds);
    events.insert(events.end(), eruptions.begin(), eruptions.end());
    return events;
}

aeolian::AeolianWindStep transportPlanetSand(Planet& planet, double years, bool annualClimate,
                                             core::Workers* workers,
                                             std::span<tectonics::SurfaceExchange> exchange) {
    if (!annualClimate) {
        auto climateCtx = planetClimateContext(planet);
        weather::updateAtmosphericDatum(climateCtx, workers);
    }
    auto ctx = planetAeolianContext(planet);
    return aeolian::transportSand(ctx, years, annualClimate, workers, exchange);
}

} // namespace derivean::planet
