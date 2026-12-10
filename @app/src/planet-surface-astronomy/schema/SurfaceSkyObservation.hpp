#pragma once

#include "lunar-eclipse/schema/LunarEclipseKind.hpp"
#include "lunar-observation/schema/LunarObservation.hpp"
#include "solar-eclipse/schema/SolarDiscOccultation.hpp"

namespace derivean::application {

struct SurfaceSkyObservation {
    simulation::astronomy::LunarObservation moon;
    simulation::astronomy::SolarDiscOccultation solarEclipse;
    simulation::astronomy::LunarEclipseKind lunarEclipse;
    bool moonAboveHorizon;
};

} // namespace derivean::application
