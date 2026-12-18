// Cohesive surface-column diagnostic and albedo reader (~280 lines): evaluates authoritative surface stratigraphy
// (elevation, skin temperature, thermal emissivity, density, Fe, melt, 0 GPa pressure) with Year-0 bare-mantle parity.
#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "surface-relief/fn/ComputeMatteSurfaceAlbedo.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>

namespace derivean::engine::surfaceExplorer {

struct SurfaceColumnProperties {
    double elevationMeters = 0.0;
    double temperatureKelvin = 0.0;
    double surfaceThermalEmissivity = 0.92;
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
    double weightedEmissivity = 0.0;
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
            weightedEmissivity += speciesMass * equation->surfaceThermalEmissivity;
            albedoMass += speciesMass;
        }
    }

    properties.ironFraction = cellMass > 0.0 ? std::clamp(ironMass / cellMass, 0.0, 1.0) : 0.0;
    properties.liquidFraction = cellMass > 0.0 ? std::clamp(liquidMass / cellMass, 0.0, 1.0) : 0.0;
    // Authoritative outer radiating surface skin temperature (Stefan conductive lid + active lava flows).
    properties.temperatureKelvin = snapshot.surfaceSkinTemperatureKelvin(columnIndex);
    properties.surfaceThermalEmissivity =
        albedoMass > 0.0 ? std::clamp(weightedEmissivity / albedoMass, 0.05, 1.0) : 0.92;
    properties.pressureGigapascals = state.pressurePascals * 1.0e-9;
    properties.densityKilogramsPerCubicMeter = state.densityKilogramsPerCubicMeter;
    if (topCell < snapshot.mechanics.volumes.size()) {
        properties.gravityMetersPerSecondSquared =
            core::computeVectorLength(snapshot.mechanics.volumes[topCell].meanAccelerationMetersPerSecondSquared);
    }

    // When authoritative CrustalSurfaceState exists, derive surface elevation, skin temperature, density, iron
    // fraction, liquid melt fraction, and free-surface pressure strictly from the actual surface stratigraphy layer
    // rather than projecting 100 km deep L_mantle interior shell properties onto 2D surface maps.
    const auto* crustal =
        snapshot.crustalSurface ? snapshot.crustalSurface.get() : snapshot.sample->continuation.crustalSurface.get();
    if (crustal != nullptr && crustal->cellCount > 0U && crustal->subdivisionLevel > 0U &&
        crustal->mantleSubdivisionLevel == matter.grid->subdivisionLevel &&
        crustal->surfaceElevationMeters.size() == crustal->cellCount &&
        crustal->surfaceSkinTemperatureKelvin.size() == crustal->cellCount) {
        thread_local std::uint32_t cachedMantleLevel = 0U;
        thread_local std::uint32_t cachedSurfaceLevel = 0U;
        thread_local std::shared_ptr<const simulation::sphericalMultigrid::MantleToSurfaceGridMapping> cachedMapping;
        if (!cachedMapping || cachedMantleLevel != crustal->mantleSubdivisionLevel ||
            cachedSurfaceLevel != crustal->subdivisionLevel) {
            cachedMapping = simulation::sphericalMultigrid::acquireMantleToSurfaceGridMapping(
                crustal->mantleSubdivisionLevel, crustal->subdivisionLevel);
            cachedMantleLevel = crustal->mantleSubdivisionLevel;
            cachedSurfaceLevel = crustal->subdivisionLevel;
        }
        if (cachedMapping && columnIndex + 1U < cachedMapping->surfaceChildrenOffsetsByMantleColumn.size()) {
            const std::uint32_t beginOffset = cachedMapping->surfaceChildrenOffsetsByMantleColumn[columnIndex];
            const std::uint32_t endOffset = cachedMapping->surfaceChildrenOffsetsByMantleColumn[columnIndex + 1U];
            if (endOffset > beginOffset && endOffset <= cachedMapping->surfaceChildrenByMantleColumn.size()) {
                double elevationSum = 0.0;
                double skinTemperatureSum = 0.0;
                double emissivitySum = 0.0;
                double densitySum = 0.0;
                double ironSum = 0.0;
                double liquidSum = 0.0;
                glm::vec3 albedoSum{0.0f, 0.0f, 0.0f};
                std::uint32_t validChildCount = 0U;
                const bool hasLayerData = crustal->layerThicknessMeters[0U].size() == crustal->cellCount &&
                                          crustal->layerPrimarySpeciesKeys[0U].size() == crustal->cellCount &&
                                          crustal->layerSecondarySpeciesKeys[0U].size() == crustal->cellCount &&
                                          crustal->layerSecondaryFractionBytes[0U].size() == crustal->cellCount;
                for (std::uint32_t cursor = beginOffset; cursor < endOffset; ++cursor) {
                    const std::uint32_t surfaceCell = cachedMapping->surfaceChildrenByMantleColumn[cursor];
                    if (surfaceCell >= crustal->cellCount) {
                        continue;
                    }
                    const double cellElevation = std::isfinite(crustal->surfaceElevationMeters[surfaceCell])
                                                     ? static_cast<double>(crustal->surfaceElevationMeters[surfaceCell])
                                                     : 0.0;
                    const double cellSkinKelvin =
                        (std::isfinite(crustal->surfaceSkinTemperatureKelvin[surfaceCell]) &&
                         crustal->surfaceSkinTemperatureKelvin[surfaceCell] > 0.0f)
                            ? static_cast<double>(crustal->surfaceSkinTemperatureKelvin[surfaceCell])
                            : properties.temperatureKelvin;
                    elevationSum += cellElevation;
                    skinTemperatureSum += cellSkinKelvin;

                    double cellEmissivity = properties.surfaceThermalEmissivity;
                    double cellDensity = properties.densityKilogramsPerCubicMeter;
                    double cellIron = properties.ironFraction;
                    double cellLiquid = properties.liquidFraction;
                    glm::vec3 cellAlbedo =
                        albedoMass > 0.0 ? (weightedAlbedo / static_cast<float>(albedoMass))
                                         : computeMatteSurfaceAlbedoRgb(properties.ironFraction,
                                                                        properties.liquidFraction, cellSkinKelvin);
                    if (hasLayerData) {
                        std::uint32_t exposedLayer = 0U;
                        bool foundDifferentiatedLayer = false;
                        // Only override undifferentiated magma-ocean composition when a real crustal/cap layer
                        // (surfaceCap, upperCrust, or lowerCrust) has formed; bare basement (layer 0) retains mantle
                        // Fe.
                        for (int layer =
                                 static_cast<int>(simulation::crustalSurface::crustalStratigraphyLayerCount) - 1;
                             layer >= static_cast<int>(simulation::crustalSurface::lowerCrustLayerIndex); --layer) {
                            const auto layerIndex = static_cast<std::uint32_t>(layer);
                            if (crustal->layerThicknessMeters[layerIndex][surfaceCell] > 1.0e-3f &&
                                crustal->layerPrimarySpeciesKeys[layerIndex][surfaceCell] != 0U) {
                                exposedLayer = layerIndex;
                                foundDifferentiatedLayer = true;
                                break;
                            }
                        }
                        if (foundDifferentiatedLayer) {
                            const std::uint8_t primaryKey = crustal->layerPrimarySpeciesKeys[exposedLayer][surfaceCell];
                            const std::uint8_t secondaryKey =
                                crustal->layerSecondarySpeciesKeys[exposedLayer][surfaceCell];
                            const double secondaryFraction =
                                secondaryKey != 0U
                                    ? (static_cast<double>(
                                           crustal->layerSecondaryFractionBytes[exposedLayer][surfaceCell]) /
                                       255.0)
                                    : 0.0;
                            const double primaryFraction = 1.0 - secondaryFraction;
                            const auto evaluateSpecies = [&](std::uint8_t key, double weight,
                                                             double& emissivityAccumulator, double& densityAccumulator,
                                                             double& ironAccumulator, double& liquidAccumulator,
                                                             glm::vec3& albedoAccumulator, double& weightSum) noexcept {
                                if (key == 0U || !(weight > 0.0)) {
                                    return;
                                }
                                const auto* equation =
                                    simulation::thermodynamics::findMaterialEquationOfState(componentLaws, key);
                                if (equation == nullptr) {
                                    return;
                                }
                                emissivityAccumulator += weight * equation->surfaceThermalEmissivity;
                                densityAccumulator += weight * equation->referenceDensityKilogramsPerCubicMeter;
                                if (key == simulation::thermodynamics::ironComponent) {
                                    ironAccumulator += weight;
                                }
                                const double solidus =
                                    simulation::thermodynamics::solidusTemperatureKelvin(*equation, 0.0);
                                const double liquidus =
                                    simulation::thermodynamics::liquidusTemperatureKelvin(*equation, 0.0);
                                if (solidus > 0.0 && cellSkinKelvin > solidus) {
                                    const double span = std::max(liquidus - solidus, 1.0);
                                    liquidAccumulator +=
                                        weight * std::clamp((cellSkinKelvin - solidus) / span, 0.0, 1.0);
                                }
                                albedoAccumulator += static_cast<float>(weight) *
                                                     glm::vec3{static_cast<float>(equation->matteAlbedoRed),
                                                               static_cast<float>(equation->matteAlbedoGreen),
                                                               static_cast<float>(equation->matteAlbedoBlue)};
                                weightSum += weight;
                            };
                            double localEmissivity = 0.0;
                            double localDensity = 0.0;
                            double localIron = 0.0;
                            double localLiquid = 0.0;
                            glm::vec3 localAlbedo{0.0f, 0.0f, 0.0f};
                            double localWeightSum = 0.0;
                            evaluateSpecies(primaryKey, primaryFraction, localEmissivity, localDensity, localIron,
                                            localLiquid, localAlbedo, localWeightSum);
                            evaluateSpecies(secondaryKey, secondaryFraction, localEmissivity, localDensity, localIron,
                                            localLiquid, localAlbedo, localWeightSum);
                            if (localWeightSum > 1.0e-6) {
                                cellEmissivity = std::clamp(localEmissivity / localWeightSum, 0.05, 1.0);
                                cellDensity = localDensity / localWeightSum;
                                cellIron = localIron / localWeightSum;
                                cellLiquid = localLiquid / localWeightSum;
                                cellAlbedo = localAlbedo / static_cast<float>(localWeightSum);
                            }
                        }
                    }
                    emissivitySum += cellEmissivity;
                    densitySum += cellDensity;
                    ironSum += cellIron;
                    liquidSum += cellLiquid;
                    albedoSum += cellAlbedo;
                    ++validChildCount;
                }
                if (validChildCount > 0U) {
                    const double inverseCount = 1.0 / static_cast<double>(validChildCount);
                    properties.elevationMeters = elevationSum * inverseCount;
                    properties.temperatureKelvin = skinTemperatureSum * inverseCount;
                    properties.surfaceThermalEmissivity = std::clamp(emissivitySum * inverseCount, 0.05, 1.0);
                    properties.densityKilogramsPerCubicMeter = densitySum * inverseCount;
                    properties.ironFraction = std::clamp(ironSum * inverseCount, 0.0, 1.0);
                    properties.liquidFraction = std::clamp(liquidSum * inverseCount, 0.0, 1.0);
                    // Authoritative free-surface pressure (0.0 GPa without an atmosphere), not 50 km mantle lid depth.
                    properties.pressureGigapascals = 0.0;
                    const glm::vec3 mineralAlbedo = albedoSum * static_cast<float>(inverseCount);
                    const float meltDarken =
                        static_cast<float>(std::clamp((properties.temperatureKelvin - 900.0) / 700.0, 0.0, 1.0) *
                                           std::clamp(properties.liquidFraction, 0.0, 1.0));
                    properties.matteAlbedoRgb = glm::mix(mineralAlbedo, glm::vec3{0.052f, 0.042f, 0.038f}, meltDarken);
                    return properties;
                }
            }
        }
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
