#pragma once

#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "lunar-eclipse/schema/LunarEclipseKind.hpp"
#include "lunar-observation/schema/LunarObservation.hpp"
#include "math/schema/Vector3Double.hpp"
#include "solar-eclipse/schema/SolarDiscOccultation.hpp"

namespace derivean::engine::surfaceSession {

// Pure engine-side astronomical and eclipse observation from the active orbital or surface camera position.
struct PlanetSkyObservation {
    simulation::astronomy::PlanetSkyAstronomyState sky{};
    simulation::math::Vector3Double observerPositionMeters{};
    simulation::astronomy::LunarObservation moonObservation{};
    simulation::astronomy::SolarDiscOccultation solarEclipse{};
    simulation::astronomy::LunarEclipseKind lunarEclipse = simulation::astronomy::LunarEclipseKind::None;
};

} // namespace derivean::engine::surfaceSession
