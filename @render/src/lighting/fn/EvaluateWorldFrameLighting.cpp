#include "lighting/fn/EvaluateWorldFrameLighting.hpp"

#include "lighting/fn/EvaluateSkyLight.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "lighting/fn/AtmosphericOpticalDepth.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::render::world {

WorldFrameLighting evaluateWorldFrameLighting(
    const engine::world::SimulationWorldState& worldState,
    const glm::vec3& shadingDirectionUnit
) noexcept {
    // Evaluate unified pressure-gated and irradiance-coupled atmospheric lighting once per frame so CSM shadows,
    // local surface shading, orbital globe shading, and sky dome rendering share one authoritative astronomy
    // and optical-depth contract (#126).
    const auto astronomyState = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
        worldState.planetConfiguration.astronomyConfiguration,
        engine::world::readWorldSimulationClock(worldState)
    );
    const double solarIrradianceScale =
        computeAuthoritativeSolarIrradianceScale(astronomyState.solarConstantWattsPerSquareMeter);
    const double surfaceAtmosphericPressurePascals =
        worldState.currentPlanetState.surfaceAtmosphericPressurePascals;
    const float surfaceAtmosphericOpticalDepthScale = static_cast<float>(
        computeSurfaceAtmosphericOpticalDepthScale(surfaceAtmosphericPressurePascals)
    );
    const SkyLightingState skyLight = evaluateSkyLighting(
        shadingDirectionUnit,
        surfaceAtmosphericPressurePascals,
        solarIrradianceScale
    );
    return {skyLight, solarIrradianceScale, surfaceAtmosphericOpticalDepthScale};
}

} // namespace derivean::render::world
