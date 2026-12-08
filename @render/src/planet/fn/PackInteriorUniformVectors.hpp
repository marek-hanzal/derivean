#pragma once

#include "pipeline/type/SimulationPlanToggleState.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include <glm/vec4.hpp>

namespace derivean::render::simulation {

void packInteriorUniformVectors(
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    const derivean::simulation::pipeline::SimulationPlanToggleState& activeProcessToggles,
    double startElapsedSeconds,
    double deltaSeconds,
    glm::vec4& outReservoirParameters,
    glm::vec4& outCrustParameters,
    glm::vec4& outConvectionParameters,
    glm::vec4& outPlumeParameters,
    glm::vec4& outTwoLayerParameters,
    glm::vec4& outRayleighBenardParameters,
    glm::vec4& outInverseHeatCapacitySplit,
    glm::vec4& outRayleighPhysicsParameters,
    glm::vec4& outDifferentiationDensityParameters,
    glm::vec4& outDifferentiationRateParameters,
    glm::vec4& outIsostasyParameters,
    glm::vec4& outIsostasyBoundsParameters,
    float& outInitialMantleSourceMassLow
) noexcept;

} // namespace derivean::render::simulation
