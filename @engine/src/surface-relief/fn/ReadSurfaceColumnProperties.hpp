#pragma once

#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-relief/fn/ComputeMatteSurfaceAlbedo.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceColumnProperties {
    double elevationMeters = 0.0;
    double temperatureKelvin = 0.0;
    double pressureGigapascals = 0.0;
    double densityKilogramsPerCubicMeter = 0.0;
    double ironFraction = 0.0;
    double liquidFraction = 0.0;
    double gravityMetersPerSecondSquared = 0.0;
    glm::vec3 matteAlbedoRgb{0.14f, 0.125f, 0.105f};
};

[[nodiscard]] inline bool hasValidSurfaceSnapshot(const planetRun::Snapshot& snapshot) noexcept {
    if (!snapshot.sample || !snapshot.sample->matter || !snapshot.sample->matter->fields ||
        !snapshot.sample->matter->grid) {
        return false;
    }
    const auto& matter = *snapshot.sample->matter;
    const auto& fields = *matter.fields;
    return matter.grid->totalCellCount > 0U && fields.radialLayerCount > 0U &&
           fields.surfaceRadiusMeters.size() == matter.grid->totalCellCount;
}

[[nodiscard]] inline SurfaceColumnProperties readSurfaceColumnProperties(const planetRun::Snapshot& snapshot,
                                                                         std::uint32_t columnIndex) noexcept {
    const auto& matter = *snapshot.sample->matter;
    const auto& fields = *matter.fields;
    const std::uint32_t topCell = world::surfaceCellIndex(columnIndex, fields.radialLayerCount);

    SurfaceColumnProperties properties{};
    properties.elevationMeters = fields.surfaceRadiusMeters[columnIndex] - matter.reference.meanSurfaceRadiusMeters;
    if (topCell >= snapshot.material.size()) {
        return properties;
    }

    const auto& state = snapshot.material[topCell];
    const auto componentLaws = simulation::thermodynamics::defaultComponentLaws();
    const double cellMass = world::cellMassKilograms(fields, topCell);
    double ironMass = 0.0;
    double liquidMass = 0.0;
    double albedoMass = 0.0;
    glm::vec3 weightedAlbedo{0.0f, 0.0f, 0.0f};
    for (const auto& phase : state.components) {
        const double speciesMass = phase.solidMassKilograms + phase.liquidMassKilograms;
        if (phase.component == simulation::thermodynamics::ironComponent) {
            ironMass += speciesMass;
        }
        liquidMass += phase.liquidMassKilograms;
        if (const auto* equation =
                simulation::thermodynamics::findMaterialEquationOfState(componentLaws, phase.component);
            equation != nullptr && speciesMass > 0.0) {
            weightedAlbedo +=
                static_cast<float>(speciesMass) * glm::vec3{static_cast<float>(equation->matteAlbedoRed),
                                                            static_cast<float>(equation->matteAlbedoGreen),
                                                            static_cast<float>(equation->matteAlbedoBlue)};
            albedoMass += speciesMass;
        }
    }

    properties.ironFraction = cellMass > 0.0 ? std::clamp(ironMass / cellMass, 0.0, 1.0) : 0.0;
    properties.liquidFraction = cellMass > 0.0 ? std::clamp(liquidMass / cellMass, 0.0, 1.0) : 0.0;
    // Authoritative outer radiating surface skin temperature (Stefan conductive lid + active lava flows).
    properties.temperatureKelvin = snapshot.surfaceSkinTemperatureKelvin(columnIndex);
    properties.pressureGigapascals = state.pressurePascals * 1.0e-9;
    properties.densityKilogramsPerCubicMeter = state.densityKilogramsPerCubicMeter;
    if (topCell < snapshot.mechanics.volumes.size()) {
        properties.gravityMetersPerSecondSquared =
            core::computeVectorLength(snapshot.mechanics.volumes[topCell].meanAccelerationMetersPerSecondSquared);
    }
    if (albedoMass > 0.0) {
        const glm::vec3 mineralAlbedo = weightedAlbedo / static_cast<float>(albedoMass);
        const float meltDarken =
            static_cast<float>(std::clamp((properties.temperatureKelvin - 900.0) / 700.0, 0.0, 1.0) *
                               std::clamp(properties.liquidFraction, 0.0, 1.0));
        properties.matteAlbedoRgb = glm::mix(mineralAlbedo, glm::vec3{0.052f, 0.042f, 0.038f}, meltDarken);
    } else {
        properties.matteAlbedoRgb = computeMatteSurfaceAlbedoRgb(properties.ironFraction, properties.liquidFraction,
                                                                 properties.temperatureKelvin);
    }
    return properties;
}

} // namespace derivean::engine::surfaceExplorer
