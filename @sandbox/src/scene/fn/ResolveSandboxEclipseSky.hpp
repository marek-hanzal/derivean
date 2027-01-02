#pragma once

#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "scene/schema/SandboxEclipseMode.hpp"
#include "solar-eclipse/fn/ObserveSolarEclipse.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"
#include "space-sky/fn/ComputeSolarLunarDisplayScale.hpp"
#include "space-sky/fn/ExtractPlanetEarthshineState.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-session/fn/EvaluatePlanetSkyObservation.hpp"
#include "world/schema/PlanetAtmosphericRenderingState.hpp"

#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::sandbox {

struct SandboxSpaceSkyResolution {
    render::world::SpaceSkyLayout layout{};
    glm::dvec3 sunDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 moonDirectionUnit{0.0, -1.0, 0.0};
};

// Evaluates authoritative planetary astronomy, optionally aligning the Moon at physical perigee syzygy or umbral
// geometry through the exact same observeMoon / observeSolarEclipse / evaluateLunarEclipse physics laws.
[[nodiscard]] inline SandboxSpaceSkyResolution resolveSandboxSpaceSky(
    const simulation::time::SampleTime& sampleTime, std::uint64_t astronomySeed, double localElapsedSeconds,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief* relief,
    double planetRadiusMeters, double meanSurfaceTemperatureKelvin,
    const render::world::PlanetAtmosphericRenderingState& atmosphericRendering,
    SandboxEclipseMode eclipseMode) noexcept {
    using namespace simulation::astronomy;
    using namespace simulation::math;

    const auto earthshineState = render::world::extractPlanetEarthshineState(nullptr, meanSurfaceTemperatureKelvin);
    auto skyObservation = engine::surfaceSession::evaluatePlanetSkyObservation(
        sampleTime, {}, true, false, localElapsedSeconds, explorer, relief, planetRadiusMeters, astronomySeed);

    if (eclipseMode != SandboxEclipseMode::None) {
        constexpr double perigeeLunarDistanceMeters = 362'000'000.0;
        constexpr double meanLunarDistanceMeters = 384'400'000.0;
        const Vector3Double observerPosition = skyObservation.observerPositionMeters;
        const Vector3Double sunPosition = skyObservation.sky.earthCenteredSunPositionMeters;
        const Vector3Double observerToSunUnit = normalizeVector(subtractVectors(sunPosition, observerPosition));
        const Vector3Double geocentricSunUnit = normalizeVector(sunPosition);

        const auto makeOrthogonalAxis = [](const Vector3Double& axisUnit) noexcept {
            const glm::dvec3 axisVector{axisUnit.coordinateX, axisUnit.coordinateY, axisUnit.coordinateZ};
            const glm::dvec3 reference =
                std::abs(axisVector.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
            const glm::dvec3 orthogonal = glm::normalize(glm::cross(axisVector, reference));
            return Vector3Double{orthogonal.x, orthogonal.y, orthogonal.z};
        };

        if (eclipseMode == SandboxEclipseMode::SolarTotality) {
            skyObservation.sky.moon.earthCenteredPositionMeters =
                addVectors(observerPosition, scaleVector(observerToSunUnit, perigeeLunarDistanceMeters));
        } else if (eclipseMode == SandboxEclipseMode::SolarDiamondRing) {
            // Exact 2nd-contact lunar limb separation (0.048 display solar radii) producing Diamond Ring + Baily's
            // Beads alongside the solar K-corona.
            const auto solarReference = observeSolarEclipse(skyObservation.sky, observerPosition, planetRadiusMeters);
            auto centeredSky = skyObservation.sky;
            centeredSky.moon.earthCenteredPositionMeters =
                addVectors(observerPosition, scaleVector(observerToSunUnit, perigeeLunarDistanceMeters));
            const auto lunarReference = observeMoon(centeredSky, observerPosition);
            const auto displayRadii = render::world::computeSolarLunarDisplayRadii(
                solarReference.solarAngularRadiusRadians, lunarReference.angularRadiusRadians);
            const double separationRadians = 0.048 * displayRadii.displaySolarAngularRadiusRadians;
            const Vector3Double offsetAxis = makeOrthogonalAxis(observerToSunUnit);
            const Vector3Double offsetMoonUnit =
                normalizeVector(addVectors(scaleVector(observerToSunUnit, std::cos(separationRadians)),
                                           scaleVector(offsetAxis, std::sin(separationRadians))));
            skyObservation.sky.moon.earthCenteredPositionMeters =
                addVectors(observerPosition, scaleVector(offsetMoonUnit, perigeeLunarDistanceMeters));
        } else if (eclipseMode == SandboxEclipseMode::LunarBloodMoon) {
            // Slightly off-axis umbral placement (0.0056 rad) revealing both copper-red umbral refraction and the
            // stratospheric Chappuis ozone turquoise fringe.
            constexpr double umbralOffCenterRadians = 0.0056;
            const Vector3Double antiSolarUnit = scaleVector(geocentricSunUnit, -1.0);
            const Vector3Double offsetAxis = makeOrthogonalAxis(antiSolarUnit);
            const Vector3Double bloodMoonUnit =
                normalizeVector(addVectors(scaleVector(antiSolarUnit, std::cos(umbralOffCenterRadians)),
                                           scaleVector(offsetAxis, std::sin(umbralOffCenterRadians))));
            skyObservation.sky.moon.earthCenteredPositionMeters = scaleVector(bloodMoonUnit, meanLunarDistanceMeters);
        }

        skyObservation.moonObservation = observeMoon(skyObservation.sky, observerPosition);
        skyObservation.solarEclipse = observeSolarEclipse(skyObservation.sky, observerPosition, planetRadiusMeters);
        skyObservation.lunarEclipse = evaluateLunarEclipse(skyObservation.sky, planetRadiusMeters);
    }

    const render::world::SpaceSkyLayout layout = render::world::buildPlanetSpaceSkyLayout(
        skyObservation.sky, skyObservation.moonObservation, skyObservation.solarEclipse, skyObservation.lunarEclipse,
        planetRadiusMeters, earthshineState, atmosphericRendering);

    return SandboxSpaceSkyResolution{
        .layout = layout,
        .sunDirectionUnit =
            glm::normalize(glm::dvec3{layout.sunDirectionAndIrradianceScale.x, layout.sunDirectionAndIrradianceScale.y,
                                      layout.sunDirectionAndIrradianceScale.z}),
        .moonDirectionUnit =
            glm::normalize(glm::dvec3{layout.moonDirectionAndAngularRadius.x, layout.moonDirectionAndAngularRadius.y,
                                      layout.moonDirectionAndAngularRadius.z}),
    };
}

} // namespace derivean::sandbox
