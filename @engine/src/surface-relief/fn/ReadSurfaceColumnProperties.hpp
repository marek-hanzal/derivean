#pragma once

#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-relief/fn/ComputeMatteSurfaceAlbedo.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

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

    const auto& state = snapshot.material.at(topCell);
    const double cellMass = world::cellMassKilograms(fields, topCell);
    double ironMass = 0.0;
    double liquidMass = 0.0;
    for (const auto& phase : state.components) {
        if (phase.component == simulation::thermodynamics::ironComponent) {
            ironMass += phase.solidMassKilograms + phase.liquidMassKilograms;
        }
        liquidMass += phase.liquidMassKilograms;
    }

    properties.ironFraction = cellMass > 0.0 ? std::clamp(ironMass / cellMass, 0.0, 1.0) : 0.0;
    properties.liquidFraction = cellMass > 0.0 ? std::clamp(liquidMass / cellMass, 0.0, 1.0) : 0.0;
    properties.temperatureKelvin = state.temperatureKelvin;
    properties.pressureGigapascals = state.pressurePascals * 1.0e-9;
    properties.densityKilogramsPerCubicMeter = state.densityKilogramsPerCubicMeter;
    if (topCell < snapshot.mechanics.volumes.size()) {
        properties.gravityMetersPerSecondSquared =
            world::computeVectorLength(snapshot.mechanics.volumes[topCell].meanAccelerationMetersPerSecondSquared);
    }
    properties.matteAlbedoRgb =
        computeMatteSurfaceAlbedoRgb(properties.ironFraction, properties.liquidFraction, properties.temperatureKelvin);
    return properties;
}

} // namespace derivean::engine::surfaceExplorer
