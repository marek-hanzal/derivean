#include "sky/fn/BuildSkyDomeUniforms.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "lighting/fn/AtmosphericOpticalDepth.hpp"
#include "lighting/fn/EvaluateSkyLight.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <glm/matrix.hpp>
#include <numbers>

namespace derivean::render::world {

SkyDomeUniforms buildSkyDomeUniforms(
    const engine::world::SimulationWorldState& worldState,
    const glm::mat4& viewProjectionMatrix,
    const glm::vec3& cameraPositionMeters,
    const glm::vec3& shadingDirectionUnit,
    float toneMapExposure,
    bool isOrbitalGlobeView
) noexcept {
    SkyDomeUniforms uniforms{};

    // Remove camera translation in FP64 before inverting so perspective ray reconstruction retains
    // full precision from 0.08 m ground level up to 30,000 km orbital flight without far-plane cancellation.
    const glm::dmat4 viewProjectionDouble(viewProjectionMatrix);
    const glm::dmat4 cameraTranslationDouble =
        glm::translate(glm::dmat4(1.0), glm::dvec3(cameraPositionMeters));
    const glm::dmat4 cameraRelativeViewProjectionDouble = viewProjectionDouble * cameraTranslationDouble;
    if (std::abs(glm::determinant(cameraRelativeViewProjectionDouble)) > 1.0e-18) {
        uniforms.cameraRelativeInverseViewProjection = glm::mat4(glm::inverse(cameraRelativeViewProjectionDouble));
    }

    const auto astronomyState = simulation::astronomy::evaluatePlanetaryAstronomy(
        worldState.planetConfiguration.astronomyConfiguration,
        engine::world::readWorldSimulationClock(worldState)
    );
    const float solarLuminosityScale = static_cast<float>(
        computeAuthoritativeSolarIrradianceScale(astronomyState.solarConstantWattsPerSquareMeter)
    );

    // Convert orbital display units and the surface tangent frame to planet-centered metres.
    // Keep the render axes so the inverse projection and shading direction still describe the same ray.
    const double planetRadiusMeters = worldState.planetConfiguration.planetRadiusMeters;
    const glm::dvec3 observerPositionMeters = isOrbitalGlobeView
        ? glm::dvec3(cameraPositionMeters) * (planetRadiusMeters / engine::globe::orbitalGlobeRenderRadius)
        : glm::dvec3(cameraPositionMeters) + glm::dvec3{0.0, planetRadiusMeters, 0.0};
    const double surfacePressurePascals = worldState.currentPlanetState.surfaceAtmosphericPressurePascals;
    const double refractionColumnScale = computeCameraAtmosphericColumnScale(
        surfacePressurePascals, glm::length(observerPositionMeters) - planetRadiusMeters, isOrbitalGlobeView
    );

    const float shadingDirectionLength = glm::length(shadingDirectionUnit);
    const glm::vec3 geometricSkySunDirection =
        (shadingDirectionLength > 1.0e-6f)
            ? (shadingDirectionUnit / shadingDirectionLength)
            : glm::vec3{0.0f, 1.0f, 0.0f};
    // Refraction shifts the apparent disc near the observer. The shell still sees the geometric Sun.
    const glm::vec3 apparentSkySunDirection = (refractionColumnScale > 1.0e-6)
        ? applyBennettAtmosphericRefractionToDirection(geometricSkySunDirection, refractionColumnScale)
        : geometricSkySunDirection;
    uniforms.sunDirectionAndSolarScale = glm::vec4{apparentSkySunDirection, solarLuminosityScale};

    // Planet rotates eastward around +Y by spinPhaseRadians (PlanetaryAstronomy.cpp); transforming
    // Earth-centered directions into the inertial celestial frame rotates by -spinPhaseRadians so stars
    // stay fixed on the celestial sphere and visibly rise in the East and set in the West.
    constexpr double twoPiRadians = 2.0 * std::numbers::pi;
    const double wrappedSpinPhaseRadians = std::remainder(
        worldState.planetConfiguration.astronomyConfiguration.initialSpinPhaseRadians +
            astronomyState.wrappedIntegratedSpinAngleRadians,
        twoPiRadians
    );
    const double cosineSpinPhase = std::cos(wrappedSpinPhaseRadians);
    const double sineSpinPhase = std::sin(wrappedSpinPhaseRadians);

    const auto transformEarthCenteredToCelestialInertial = [&](const glm::dvec3& directionEarthCentered) -> glm::vec4 {
        return glm::vec4{
            static_cast<float>(directionEarthCentered.x * cosineSpinPhase + directionEarthCentered.z * sineSpinPhase),
            static_cast<float>(directionEarthCentered.y),
            static_cast<float>(-directionEarthCentered.x * sineSpinPhase + directionEarthCentered.z * cosineSpinPhase),
            0.0f,
        };
    };

    if (isOrbitalGlobeView) {
        uniforms.celestialBasisEastOrAxisX = transformEarthCenteredToCelestialInertial(glm::dvec3{1.0, 0.0, 0.0});
        uniforms.celestialBasisUpOrAxisY = transformEarthCenteredToCelestialInertial(glm::dvec3{0.0, 1.0, 0.0});
        uniforms.celestialBasisSouthOrAxisZ = transformEarthCenteredToCelestialInertial(glm::dvec3{0.0, 0.0, 1.0});
    } else {
        const glm::dvec3 anchorEast{
            worldState.surfaceAnchor.eastAxis.coordinateX,
            worldState.surfaceAnchor.eastAxis.coordinateY,
            worldState.surfaceAnchor.eastAxis.coordinateZ,
        };
        const glm::dvec3 anchorUp{
            worldState.surfaceAnchor.upAxis.coordinateX,
            worldState.surfaceAnchor.upAxis.coordinateY,
            worldState.surfaceAnchor.upAxis.coordinateZ,
        };
        const glm::dvec3 anchorSouth{
            -worldState.surfaceAnchor.northAxis.coordinateX,
            -worldState.surfaceAnchor.northAxis.coordinateY,
            -worldState.surfaceAnchor.northAxis.coordinateZ,
        };
        uniforms.celestialBasisEastOrAxisX = transformEarthCenteredToCelestialInertial(anchorEast);
        uniforms.celestialBasisUpOrAxisY = transformEarthCenteredToCelestialInertial(anchorUp);
        uniforms.celestialBasisSouthOrAxisZ = transformEarthCenteredToCelestialInertial(anchorSouth);
    }

    const bool enableSkyLighting = !(isOrbitalGlobeView && worldState.cameraState.orbitalUnlitEnabled);
    const bool enableSunDisc = enableSkyLighting && solarLuminosityScale > 0.0f;
    const double surfacePressureScale = enableSkyLighting
        ? computeSurfaceAtmosphericOpticalDepthScale(surfacePressurePascals) : 0.0;

    uniforms.atmosphereAndExposure = glm::vec4{
        static_cast<float>(referenceAtmosphericScaleHeightMeters),
        toneMapExposure,
        isOrbitalGlobeView ? 1.0f : 0.0f,
        enableSunDisc ? 1.0f : 0.0f,
    };
    uniforms.atmosphereObserverPositionAndRadius = glm::vec4{
        glm::vec3(observerPositionMeters), static_cast<float>(planetRadiusMeters),
    };
    uniforms.atmosphericSunDirectionAndPressureScale = glm::vec4{
        geometricSkySunDirection, static_cast<float>(surfacePressureScale),
    };
    return uniforms;
}

} // namespace derivean::render::world
