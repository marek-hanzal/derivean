#pragma once

#include "eclipse-light/schema/EclipseGeometry.hpp"
#include "eclipse-light/schema/PlanetaryUmbralRefraction.hpp"
#include "space-sky/schema/SolarOpticsLayout.hpp"
#include "space-sky/schema/SolarSystemSkyLayout.hpp"

#include <cstddef>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) SpaceSkyLayout {
    glm::vec4 sunDirectionAndIrradianceScale;
    glm::vec4 moonDirectionAndAngularRadius;
    glm::vec4 moonSunwardDirectionAndIrradianceScale;
    glm::vec4 moonPrimeMeridianDirectionAndDistanceMeters;
    glm::vec4 moonNorthDirectionAndFill;
    // rgb: normalized linear Lunar Earthshine chromaticity, w: physical Earthshine illumination strength.
    glm::vec4 moonEarthshineColorAndStrength{};
    glm::vec4 galacticAxisCenter;
    glm::vec4 galacticAxisEast;
    glm::vec4 galacticAxisNorth;
    EclipseGeometry eclipseGeometry{};
    glm::vec4 solarDiscAndEclipseModes{}; // Sine of solar angular radius, total occultation, lunar eclipse, planet
                                          // shadow possible.
    PlanetaryUmbralRefraction planetaryUmbralRefraction{};
    SolarOpticsLayout solarOptics{};
    SolarSystemSkyLayout solarSystem{};
};

static_assert(sizeof(SpaceSkyLayout) == 640U);
static_assert(offsetof(SpaceSkyLayout, moonEarthshineColorAndStrength) == 80U);
static_assert(offsetof(SpaceSkyLayout, galacticAxisCenter) == 96U);
static_assert(offsetof(SpaceSkyLayout, planetaryUmbralRefraction) == 192U);
static_assert(offsetof(SpaceSkyLayout, solarOptics) == 224U);
static_assert(offsetof(SpaceSkyLayout, solarSystem) == 288U);

} // namespace derivean::render::world
