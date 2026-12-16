#pragma once

#include "eclipse-light/schema/EclipseGeometry.hpp"
#include "space-sky/schema/SolarOpticsLayout.hpp"
#include "space-sky/schema/SolarSystemSkyLayout.hpp"

#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) SpaceSkyLayout {
    glm::vec4 sunDirectionAndIrradianceScale;
    glm::vec4 moonDirectionAndAngularRadius;
    glm::vec4 moonSunwardDirectionAndIrradianceScale;
    glm::vec4 moonPrimeMeridianDirectionAndDistanceMeters;
    glm::vec4 moonNorthDirectionAndFill;
    glm::vec4 galacticAxisCenter;
    glm::vec4 galacticAxisEast;
    glm::vec4 galacticAxisNorth;
    EclipseGeometry eclipseGeometry{};
    glm::vec4 solarDiscAndEclipseModes{}; // Sine of solar angular radius, total occultation, lunar eclipse, planet
                                          // shadow possible.
    SolarOpticsLayout solarOptics{};
    SolarSystemSkyLayout solarSystem{};
};

static_assert(sizeof(SpaceSkyLayout) == 624U);

} // namespace derivean::render::world
