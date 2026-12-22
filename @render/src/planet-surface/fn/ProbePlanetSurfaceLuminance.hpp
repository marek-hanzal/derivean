#pragma once

#include "planet-surface/schema/SurfaceExposureAtmosphereProbe.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Evaluates atmospheric sky thermal underglow, direct solar attenuation, and diffuse sky-dome irradiance
// at the observer's nadir for planet-surface physical exposure metering (vacuum-identical at 0 pressure).
[[nodiscard]] SurfaceExposureAtmosphereProbe evaluateSurfaceExposureAtmosphereProbe(
    const glm::dvec3& nadirWorldDirection, double planetRadiusMeters, double referenceGroundElevationMeters,
    const glm::dvec3& sunDirectionUnit, double solarIrradianceScale, const SpaceSkyLayout& skyLayout,
    const PlanetSurfaceDrawOptions& options) noexcept;

// Intersects one surface metering ray against the authoritative ground relief and evaluates reflected
// solar/sky luminance plus Planck blackbody thermal emission luminance.
[[nodiscard]] double evaluateSurfaceExposureGroundRayLuminance(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    const glm::dvec3& observerFromCenter, double observerRadiusMeters, double planetRadiusMeters,
    double referenceGroundElevationMeters, double referenceSphereRadiusMeters, const glm::dvec3& sunDirectionUnit,
    double solarIrradianceScale, const SurfaceExposureAtmosphereProbe& atmosphereProbe,
    const PlanetSurfaceDrawOptions& options, const glm::dvec3& localRayDirectionUnit,
    std::uint32_t& localTriangleHint) noexcept;

} // namespace derivean::render::world
