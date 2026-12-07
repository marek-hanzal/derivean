#include "world/fn/BuildSkyDomeUniforms.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"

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
        worldState.elapsedSimulationSeconds
    );
    const double referenceSolarConstantWattsPerSquareMeter = std::max(
        worldState.planetConfiguration.astronomyConfiguration.presentSolarConstantWattsPerSquareMeter,
        1.0
    );
    const float solarLuminosityScale = static_cast<float>(
        std::max(0.0, astronomyState.solarConstantWattsPerSquareMeter / referenceSolarConstantWattsPerSquareMeter)
    );

    const float shadingDirectionLength = glm::length(shadingDirectionUnit);
    const glm::vec3 normalizedSunDirection =
        (shadingDirectionLength > 1.0e-6f)
            ? (shadingDirectionUnit / shadingDirectionLength)
            : glm::vec3{0.0f, 1.0f, 0.0f};
    uniforms.sunDirectionAndSolarScale = glm::vec4{normalizedSunDirection, solarLuminosityScale};

    // Planet rotates eastward around +Y by spinPhaseRadians (PlanetaryAstronomy.cpp); transforming
    // Earth-centered directions into the inertial celestial frame rotates by -spinPhaseRadians so stars
    // stay fixed on the celestial sphere and visibly rise in the East and set in the West.
    constexpr double twoPiRadians = 2.0 * std::numbers::pi;
    const double unwrappedSpinPhaseRadians =
        worldState.planetConfiguration.astronomyConfiguration.initialSpinPhaseRadians +
        astronomyState.integratedSpinAngleRadians;
    const double wrappedSpinPhaseRadians = std::remainder(unwrappedSpinPhaseRadians, twoPiRadians);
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

    // Gate Rayleigh/Mie atmospheric optical depth strictly from authoritative planetary atmospheric pressure,
    // attenuated exponentially with camera altitude so flying into orbital space transitions smoothly to vacuum.
    constexpr double standardEarthSurfacePressurePascals = 101325.0;
    constexpr double referenceAtmosphericScaleHeightMeters = 8400.0;
    float atmosphericColumnScale = 0.0f;
    if (!isOrbitalGlobeView && worldState.currentPlanetState.surfaceAtmosphericPressurePascals > 0.0) {
        const double pressureRatio =
            worldState.currentPlanetState.surfaceAtmosphericPressurePascals / standardEarthSurfacePressurePascals;
        const double cameraAltitudeMeters = std::max(0.0, static_cast<double>(cameraPositionMeters.y));
        const double altitudeColumnFraction = std::exp(-cameraAltitudeMeters / referenceAtmosphericScaleHeightMeters);
        atmosphericColumnScale = static_cast<float>(std::max(0.0, pressureRatio * altitudeColumnFraction));
    }

    const bool enableSunDisc =
        (solarLuminosityScale > 0.0f) &&
        !(isOrbitalGlobeView && worldState.cameraState.orbitalUnlitEnabled);

    uniforms.atmosphereAndExposure = glm::vec4{
        atmosphericColumnScale,
        toneMapExposure,
        isOrbitalGlobeView ? 1.0f : 0.0f,
        enableSunDisc ? 1.0f : 0.0f,
    };
    return uniforms;
}

} // namespace derivean::render::world
