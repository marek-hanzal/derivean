#include "lighting/fn/EvaluateWorldFrameLighting.hpp"


#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "lighting/fn/AtmosphericOpticalDepth.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::render::world {

WorldFrameLighting evaluateWorldFrameLighting(
    const engine::world::SimulationWorldState& worldState
) noexcept {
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
    return {solarIrradianceScale, surfaceAtmosphericOpticalDepthScale};
}

} // namespace derivean::render::world
