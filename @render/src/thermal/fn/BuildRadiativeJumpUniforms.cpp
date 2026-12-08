#include "thermal/fn/BuildRadiativeJumpUniforms.hpp"
#include "thermal/fn/PackInteriorUniformVectors.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/solar/fn/ComputeSolarIntervalArc.hpp"
#include "time/type/SimulationClock.hpp"
#include "gpu/fn/GpuCrustAgeEncoding.hpp"
#include "pipeline/fn/CompileProductionSimulationPlan.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::render::simulation {

bool hasSurfaceThermalForcing(const derivean::simulation::planet::PlanetConfiguration& configuration) noexcept {
    return configuration.enableRadiativeCoolingToSpace || configuration.astronomyConfiguration.enableSolarInsolation ||
        configuration.interiorConfiguration.enableInteriorGeothermalHeat;
}

RadiativeJumpUniforms buildRadiativeJumpUniforms(
    std::uint32_t elementCount,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double jumpDeltaSeconds,
    const derivean::simulation::pipeline::SimulationPlanToggleState* resolvedToggleState
) noexcept {
    const derivean::simulation::pipeline::SimulationPlanToggleState activeProcessToggles =
        (resolvedToggleState != nullptr)
            ? *resolvedToggleState
            : derivean::simulation::pipeline::extractSimulationPlanToggleState(worldState.planetConfiguration);

    RadiativeJumpUniforms jumpUniforms{};
    jumpUniforms.elementCount = elementCount;
    jumpUniforms.jumpDeltaSeconds = static_cast<float>(jumpDeltaSeconds);
    jumpUniforms.crustAgeDurationWords = engine::gpu::packGpuCrustAgeSeconds(jumpDeltaSeconds);
    jumpUniforms.spaceBackgroundTemperatureKelvin =
        static_cast<float>(worldState.planetConfiguration.spaceBackgroundTemperatureKelvin);
    jumpUniforms.thermalMixedLayerReferenceDepthMeters =
        static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters);

    const auto& orbitConfiguration = worldState.planetConfiguration.astronomyConfiguration;
    const auto midAstronomy = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
        orbitConfiguration, derivean::simulation::time::advanceSimulationClock(startElapsedClock, 0.5 * jumpDeltaSeconds)
    );
    const auto solarArc = derivean::simulation::astronomy::computeSolarIntervalArcParameters(
        orbitConfiguration, startElapsedClock, jumpDeltaSeconds
    );
    const float solarConstant =
        activeProcessToggles.enableSolarInsolation
            ? static_cast<float>(solarArc.solarConstantWattsPerSquareMeter)
            : 0.0f;

    jumpUniforms.sunDirectionAndSolarConstant = glm::vec4{
        static_cast<float>(midAstronomy.sunDirectionUnit.coordinateX),
        static_cast<float>(midAstronomy.sunDirectionUnit.coordinateY),
        static_cast<float>(midAstronomy.sunDirectionUnit.coordinateZ),
        solarConstant,
    };
    jumpUniforms.solarArcPhaseParameters = glm::vec4{
        static_cast<float>(solarArc.startSubsolarWestRadians),
        static_cast<float>(solarArc.fullSolarDayCount),
        static_cast<float>(solarArc.remainderDeltaHourAngleRadians),
        static_cast<float>(solarArc.totalDeltaHourAngleRadians),
    };
    jumpUniforms.solarArcGeometryParameters = glm::vec4{
        static_cast<float>(solarArc.startOrbitalLongitudeRadians),
        static_cast<float>(solarArc.deltaOrbitalLongitudeRadians),
        static_cast<float>(solarArc.sineAxialObliquity),
        static_cast<float>(std::sin(solarArc.midpointDeclinationRadians)),
    };

    const auto& anchorDirection = surfaceAnchor.anchorDirection;
    jumpUniforms.surfaceAnchorDirection = glm::vec4{
        static_cast<float>(anchorDirection.coordinateX),
        static_cast<float>(anchorDirection.coordinateY),
        static_cast<float>(anchorDirection.coordinateZ),
        activeProcessToggles.enableRadiativeCoolingToSpace ? 1.0f : 0.0f,
    };
    packInteriorUniformVectors(
        worldState.planetConfiguration,
        activeProcessToggles,
        derivean::simulation::time::toTotalSeconds(startElapsedClock),
        jumpDeltaSeconds,
        jumpUniforms.interiorReservoirParameters,
        jumpUniforms.interiorCrustParameters,
        jumpUniforms.interiorConvectionParameters,
        jumpUniforms.interiorPlumeParameters,
        jumpUniforms.interiorTwoLayerParameters,
        jumpUniforms.interiorRayleighBenardParameters,
        jumpUniforms.interiorInverseHeatCapacitySplit,
        jumpUniforms.interiorRayleighPhysicsParameters,
        jumpUniforms.interiorDifferentiationDensityParameters,
        jumpUniforms.interiorDifferentiationRateParameters,
        jumpUniforms.interiorIsostasyParameters,
        jumpUniforms.interiorIsostasyBoundsParameters,
        jumpUniforms.initialMantleSourceMassLow
    );
    const auto& interiorConfiguration = worldState.planetConfiguration.interiorConfiguration;
    jumpUniforms.surfaceInteriorAnchorState = glm::vec4{
        0.0f,
        0.0f,
        static_cast<float>(interiorConfiguration.crustSolidusTemperatureKelvin),
        0.0f,
    };
    return jumpUniforms;
}

RadiativeJumpUniforms buildRadiativeJumpUniforms(
    std::uint32_t elementCount,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double startElapsedSeconds,
    double jumpDeltaSeconds,
    const derivean::simulation::pipeline::SimulationPlanToggleState* resolvedToggleState
) noexcept {
    return buildRadiativeJumpUniforms(
        elementCount,
        worldState,
        surfaceAnchor,
        derivean::simulation::time::makeSimulationClock(startElapsedSeconds),
        jumpDeltaSeconds,
        resolvedToggleState
    );
}

} // namespace derivean::render::simulation
