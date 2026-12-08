#include "planet/fn/BuildPlanetAtmosphereDynamicsUniforms.hpp"

#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"

#include <algorithm>

namespace derivean::render::simulation {

PlanetAtmosphereDynamicsUniforms buildPlanetAtmosphereDynamicsUniforms(
    std::uint32_t edgeCount,
    std::uint32_t cellCount,
    double substepDeltaSeconds,
    double signedCoriolisAngularVelocityRadiansPerSecond,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    const derivean::simulation::pipeline::SimulationPlanToggleState& activeProcessToggles
) noexcept {
    const auto& atmosphereConfiguration = planetConfiguration.atmosphereConfiguration;
    const bool dynamicsActive =
        activeProcessToggles.enablePlanetaryAtmosphere && activeProcessToggles.enableAtmosphericDynamics;
    const double adiabaticIndexGamma =
        derivean::simulation::planet::computeAtmosphereAdiabaticIndexGamma(atmosphereConfiguration);

    PlanetAtmosphereDynamicsUniforms uniforms{};
    uniforms.edgeCount = edgeCount;
    uniforms.cellCount = cellCount;
    uniforms.substepDeltaSeconds = static_cast<float>(std::max(substepDeltaSeconds, 0.0));
    uniforms.signedCoriolisAngularVelocityRadiansPerSecond = activeProcessToggles.enableCoriolisForce
        ? static_cast<float>(signedCoriolisAngularVelocityRadiansPerSecond)
        : 0.0f;

    uniforms.dragAndOrographyParameters = glm::vec4{
        static_cast<float>(std::max(atmosphereConfiguration.surfaceMomentumDragCoefficient, 0.0)),
        static_cast<float>(std::max(atmosphereConfiguration.orographicDragCoefficient, 0.0)),
        static_cast<float>(std::max(atmosphereConfiguration.orographicDragScaleHeightMeters, 0.0)),
        static_cast<float>(planetConfiguration.referenceFluidDepthMeters),
    };
    uniforms.verticalExchangeParameters = glm::vec4{
        static_cast<float>(std::clamp(atmosphereConfiguration.lowerLayerMassFraction, 0.01, 0.99)),
        static_cast<float>(atmosphereConfiguration.verticalMassExchangeTimescaleSeconds),
        static_cast<float>(atmosphereConfiguration.verticalMomentumMixingTimescaleSeconds),
        static_cast<float>(atmosphereConfiguration.upperLayerRayleighDampingTimescaleSeconds),
    };
    uniforms.numericalStabilityParameters = glm::vec4{
        static_cast<float>(std::clamp(atmosphereConfiguration.maximumEdgeOutflowDonorFraction, 0.01, 0.166)),
        static_cast<float>(std::max(atmosphereConfiguration.minimumRegularizationColumnMassKilogramsPerSquareMeter, 1.0e-6)),
        static_cast<float>(std::max(adiabaticIndexGamma, 1.0)),
        dynamicsActive ? 1.0f : 0.0f,
    };
    return uniforms;
}

} // namespace derivean::render::simulation
