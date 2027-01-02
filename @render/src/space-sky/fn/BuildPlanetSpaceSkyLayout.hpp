#pragma once

#include "astronomy/schema/PlanetEarthshineState.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "world/schema/PlanetAtmosphericRenderingState.hpp"

namespace derivean::simulation::astronomy {
struct PlanetSkyAstronomyState;
struct LunarObservation;
struct SolarDiscOccultation;
enum class LunarEclipseKind;
} // namespace derivean::simulation::astronomy

namespace derivean::render::world {

[[nodiscard]] SpaceSkyLayout buildPlanetSpaceSkyLayout(
    const ::derivean::simulation::astronomy::PlanetSkyAstronomyState& sky,
    const ::derivean::simulation::astronomy::LunarObservation& moon,
    const ::derivean::simulation::astronomy::SolarDiscOccultation& solar,
    ::derivean::simulation::astronomy::LunarEclipseKind lunarEclipse, double planetRadiusMeters,
    const ::derivean::simulation::astronomy::PlanetEarthshineState& planetEarthshine = {},
    const PlanetAtmosphericRenderingState& planetAtmosphere = {}) noexcept;

} // namespace derivean::render::world
