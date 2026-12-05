#pragma once

#include "aeolian/fn/AeolianWind.hpp"
#include "carbon/type/CarbonContext.hpp"
#include "channels/type/ChannelsContext.hpp"
#include "geomorphology/type/GeomorphologyContext.hpp"
#include "hydrology/type/HydrologyContext.hpp"
#include "impacts/type/ImpactContext.hpp"
#include "landform/type/Landform.hpp"
#include "seismology/fn/GeoEvents.hpp"
#include "terrain/type/TerrainContext.hpp"
#include "volcanism/type/VolcanicContext.hpp"
#include "weather/type/WeatherContext.hpp"

#include <vector>

namespace derivean::planet {

struct Planet;
struct World;

hydrology::HydrologyContext planetHydrologyContext(Planet& planet);
landform::LandformColumnContext planetLandformColumnContext(const Planet& planet);
channels::ChannelEvolutionContext planetChannelEvolutionContext(const Planet& planet);
channels::ChannelFlowContext planetChannelFlowContext(const Planet& planet);
channels::RiverWaterContext planetRiverWaterContext(Planet& planet);
channels::RiverSampleContext planetRiverSampleContext(const Planet& planet);
geomorphology::AdvanceLandformContext planetAdvanceLandformContext(Planet& planet);
geomorphology::HypsometryInput planetHypsometryInput(const Planet& planet);
aeolian::AeolianContext planetAeolianContext(Planet& planet);
weather::WeatherSurfaceContext planetWeatherSurfaceContext(const Planet& planet);
weather::ClimateContext planetClimateContext(Planet& planet);
weather::SpectralAirContext planetSpectralAirContext(const Planet& planet);
carbon::CarbonView planetCarbonView(const Planet& planet);
carbon::CarbonContext planetCarbonContext(Planet& planet);
impacts::ImpactView planetImpactView(const Planet& planet);
impacts::ImpactContext planetImpactContext(Planet& planet);
seismology::SeismicSiteInput planetSeismicSiteInput(const Planet& planet);
volcanism::VolcanicSiteInput planetVolcanicSiteInput(const Planet& planet);
volcanism::SurfaceSampler planetVolcanicSurfaceSampler(const Planet& planet);
volcanism::VolcanicVentContext planetVolcanicVentContext(Planet& planet);
volcanism::VolcanicAshContext planetVolcanicAshContext(const Planet& planet,
                                                       const volcanism::VolcanicFlowState* flowState = nullptr);
volcanism::VolcanicFlowContext planetVolcanicFlowContext(Planet& planet, uint64_t geologyRevision = 0);
terrain::TerrainContext planetTerrainContext(const Planet& planet,
                                             const geomorphology::CascadeSampleProvider* cascade = nullptr);
terrain::TerrainContext planetTerrainContext(const World& world);

std::vector<seismology::GeoSite> extractWorldGeoSites(const Planet& planet);
std::vector<seismology::GeoEvent> activeWorldGeoEvents(const Planet& planet,
                                                       const std::vector<seismology::GeoSite>& sites,
                                                       double calendarSeconds);
aeolian::AeolianWindStep transportPlanetSand(Planet& planet, double years, bool annualClimate,
                                             core::Workers* workers = nullptr,
                                             std::span<tectonics::SurfaceExchange> exchange = {});

} // namespace derivean::planet
