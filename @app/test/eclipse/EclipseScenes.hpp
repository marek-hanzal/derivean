#pragma once

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "lunar-eclipse/fn/EvaluateLunarEclipse.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-surface-astronomy/fn/ObserveSurfaceSky.hpp"
#include "planet-surface-site/fn/BuildSurfaceSpawn.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"

#include <array>
#include <cmath>
#include <optional>

namespace derivean::application::test {

struct EclipseSkyScene {
    simulation::math::Vector3Double observer;
    SurfaceSkyObservation observation;
    render::world::SpaceSkyLayout layout;
};

inline std::optional<simulation::math::Vector3Double> findSolarShadowAxisObserver(
    const simulation::astronomy::PlanetSkyAstronomyState& sky) {
    using namespace simulation::math;
    constexpr double radius = simulation::secularThermal::planetReferenceRadiusMeters;
    const auto& moon = sky.moon.earthCenteredPositionMeters;
    const auto shadowDirection = normalizeVector(subtractVectors(moon, sky.earthCenteredSunPositionMeters));
    if (computeDotProduct(moon, shadowDirection) >= 0.0) {
        return std::nullopt;
    }
    const auto closest = projectOntoTangentPlane(moon, shadowDirection);
    const double squaredDistance = computeVectorLengthSquared(closest);
    if (squaredDistance >= radius * radius) {
        return std::nullopt;
    }
    return subtractVectors(closest, scaleVector(shadowDirection, std::sqrt(radius * radius - squaredDistance)));
}

inline EclipseSkyScene makeEclipseScene(const simulation::astronomy::PlanetSkyAstronomyState& sky,
                                        const simulation::math::Vector3Double& observer) {
    constexpr double radius = simulation::secularThermal::planetReferenceRadiusMeters;
    const auto observation = observeSurfaceSky(sky, observer, radius);
    return {observer, observation,
            render::world::buildPlanetSpaceSkyLayout(sky, observation.moon, observation.solarEclipse,
                                                     observation.lunarEclipse, radius)};
}

inline std::optional<std::array<EclipseSkyScene, 3>> findSolarEclipseScenes(
    simulation::astronomy::SolarCoronaDensityModel model =
        simulation::astronomy::SolarCoronaDensityModel::SaitoQuietSun) {
    using namespace simulation::astronomy;
    using namespace simulation::math;
    constexpr double radius = simulation::secularThermal::planetReferenceRadiusMeters;
    auto configuration = makePostImpactOrbitConfiguration();
    configuration.modernSolarCoronaDensityModel = model;
    const auto stateAtHour = [&](double hour) {
        return evaluatePlanetSkyAstronomy(configuration,
                                          {simulation::chronology::planetGenerationEnd.epochSeconds, hour * 3600.0});
    };
    // Locate both a total solar eclipse and an annular solar eclipse in the live orbit after planetGenerationEnd.
    constexpr int searchHours = 12 * 366 * 24;
    std::optional<EclipseSkyScene> total;
    std::optional<EclipseSkyScene> annular;
    std::optional<PlanetSkyAstronomyState> totalSky;
    for (int hour = 0; hour < searchHours && (!total || !annular); ++hour) {
        const auto sky = stateAtHour(hour);
        const auto observer = findSolarShadowAxisObserver(sky);
        if (!observer) {
            continue;
        }
        const auto scene = makeEclipseScene(sky, *observer);
        if (!total && scene.observation.solarEclipse.kind == SolarDiscOccultationKind::Total) {
            total = scene;
            totalSky = sky;
        } else if (!annular && scene.observation.solarEclipse.kind == SolarDiscOccultationKind::Annular &&
                   scene.observation.solarEclipse.obscuredSolarDiscFraction < 0.97) {
            annular = scene;
        }
    }
    if (!total || !annular || !totalSky) {
        return std::nullopt;
    }

    const auto up = normalizeVector(total->observer);
    const auto sideways = normalizeVector(computeCrossProduct({0.0, 1.0, 0.0}, up));
    std::optional<EclipseSkyScene> partial;
    for (int step = 1; step <= 60; ++step) {
        const double angle = 0.005 * step;
        const auto observer =
            scaleVector(addVectors(scaleVector(up, std::cos(angle)), scaleVector(sideways, std::sin(angle))), radius);
        const auto scene = makeEclipseScene(*totalSky, observer);
        const double obscuration = scene.observation.solarEclipse.obscuredSolarDiscFraction;
        if (scene.observation.solarEclipse.kind == SolarDiscOccultationKind::Partial && obscuration >= 0.25 &&
            obscuration <= 0.70) {
            partial = scene;
            break;
        }
    }
    if (!partial) {
        return std::nullopt;
    }
    return std::array{*partial, *annular, *total};
}

inline std::optional<std::array<EclipseSkyScene, 3>> findLunarEclipseScenes() {
    using namespace simulation::astronomy;
    using namespace simulation::math;
    constexpr double radius = simulation::secularThermal::planetReferenceRadiusMeters;
    const auto configuration = makePostImpactOrbitConfiguration();
    const auto sceneAtHour = [&](double hour) {
        const auto sky = evaluatePlanetSkyAstronomy(
            configuration, {simulation::chronology::planetGenerationEnd.epochSeconds, hour * 3600.0});
        return makeEclipseScene(sky, scaleVector(normalizeVector(sky.moon.earthCenteredPositionMeters), radius));
    };
    constexpr int searchHalfHours = 4 * 366 * 48;
    std::optional<double> totalHour;
    std::optional<EclipseSkyScene> total;
    for (int halfHour = 0; halfHour < searchHalfHours; ++halfHour) {
        const double hour = 0.5 * halfHour;
        const auto scene = sceneAtHour(hour);
        if (scene.observation.lunarEclipse == LunarEclipseKind::Total) {
            totalHour = hour;
            total = scene;
            break;
        }
    }
    if (!totalHour || !total) {
        return std::nullopt;
    }
    std::optional<EclipseSkyScene> partial;
    std::optional<EclipseSkyScene> penumbral;
    for (int step = 1; step <= 120; ++step) {
        const auto scene = sceneAtHour(*totalHour - step * 0.05);
        if (scene.observation.lunarEclipse == LunarEclipseKind::Partial) {
            partial = scene;
        }
        if (scene.observation.lunarEclipse == LunarEclipseKind::Penumbral) {
            penumbral = scene;
            // Move farther into the partial phase for an easily visible umbral edge.
            const auto stronger = sceneAtHour(*totalHour - step * 0.05 + 0.30);
            if (stronger.observation.lunarEclipse == LunarEclipseKind::Partial) {
                partial = stronger;
            }
            break;
        }
    }
    if (!partial || !penumbral) {
        return std::nullopt;
    }
    return std::array{*penumbral, *partial, *total};
}

inline std::optional<double> findVisibleLunarEclipseFromSpawn() {
    using namespace simulation::astronomy;
    using namespace simulation::math;
    const auto spawn = buildSurfaceSpawn();
    const Vector3Double up{spawn.up.x, spawn.up.y, spawn.up.z};
    constexpr double radius = simulation::secularThermal::planetReferenceRadiusMeters;
    const auto configuration = makePostImpactOrbitConfiguration();
    constexpr int searchIntervals = 366 * 24 * 4;
    std::optional<double> visible;
    auto deepest = LunarEclipseKind::None;
    for (int interval = 0; interval < searchIntervals; ++interval) {
        const double seconds = 900.0 * interval;
        const auto sky = evaluatePlanetSkyAstronomy(
            configuration, {simulation::chronology::planetGenerationEnd.epochSeconds, seconds});
        const auto eclipse = evaluateLunarEclipse(sky, radius);
        if (eclipse > deepest && computeDotProduct(up, normalizeVector(sky.moon.earthCenteredPositionMeters)) > 0.3) {
            visible = seconds;
            deepest = eclipse;
            if (eclipse == LunarEclipseKind::Total) {
                break;
            }
        }
    }
    return visible;
}

} // namespace derivean::application::test
