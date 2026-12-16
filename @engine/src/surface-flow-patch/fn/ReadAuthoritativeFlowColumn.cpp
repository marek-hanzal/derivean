#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow/fn/EvaluateSurfaceFlowMixture.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <span>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] double computeSeriesInterfaceConductance(double firstHalfThicknessMeters,
                                                       double firstConductivityWattsPerMeterKelvin,
                                                       double secondHalfThicknessMeters,
                                                       double secondConductivityWattsPerMeterKelvin) noexcept {
    if (!(firstHalfThicknessMeters > 0.0) || !(secondHalfThicknessMeters > 0.0) ||
        !(firstConductivityWattsPerMeterKelvin > 0.0) || !(secondConductivityWattsPerMeterKelvin > 0.0)) {
        return 0.0;
    }
    const double thermalResistance = (firstHalfThicknessMeters / firstConductivityWattsPerMeterKelvin) +
                                     (secondHalfThicknessMeters / secondConductivityWattsPerMeterKelvin);
    return thermalResistance > 0.0 ? (1.0 / thermalResistance) : 0.0;
}

[[nodiscard]] double evaluateIsobaricThermalExpansivityPerKelvin(
    const world::MaterialFields& fields, std::uint32_t topCellIndex, double pressurePascals, double temperatureKelvin,
    std::span<const simulation::thermodynamics::ComponentLaw> laws) noexcept {
    if (topCellIndex + 1U >= fields.componentOffsets.size() || !std::isfinite(temperatureKelvin) ||
        !(temperatureKelvin > 50.0)) {
        return 0.0;
    }
    const std::size_t beginSlot = fields.componentOffsets[topCellIndex];
    const std::size_t endSlot = fields.componentOffsets[topCellIndex + 1U];
    if (endSlot <= beginSlot || endSlot > fields.components.size()) {
        return 0.0;
    }
    const std::span<const world::ComponentMass> cellComponents(fields.components.data() + beginSlot,
                                                               endSlot - beginSlot);
    constexpr double temperatureStepKelvin = 1.0;
    const double safePressurePascals = std::max(0.0, pressurePascals);
    const auto lowerState = simulation::thermodynamics::evaluateAtPressureAndTemperature(
        cellComponents, laws, safePressurePascals, temperatureKelvin - temperatureStepKelvin);
    const auto upperState = simulation::thermodynamics::evaluateAtPressureAndTemperature(
        cellComponents, laws, safePressurePascals, temperatureKelvin + temperatureStepKelvin);
    if (!lowerState || !upperState || !(lowerState->densityKilogramsPerCubicMeter > 0.0) ||
        !(upperState->densityKilogramsPerCubicMeter > 0.0)) {
        return 0.0;
    }
    const double meanDensity =
        0.5 * (lowerState->densityKilogramsPerCubicMeter + upperState->densityKilogramsPerCubicMeter);
    const double expansivity =
        -(upperState->densityKilogramsPerCubicMeter - lowerState->densityKilogramsPerCubicMeter) /
        (2.0 * temperatureStepKelvin * meanDensity);
    if (!std::isfinite(expansivity)) {
        return 0.0;
    }
    return std::clamp(expansivity, 0.0, defaultLocalFlowMaximumThermalExpansivityPerKelvin);
}

[[nodiscard]] glm::dvec3 extractGlobalColumnTangentVelocity(const world::MaterialFields& fields,
                                                            const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                            std::uint32_t columnIndex, std::uint32_t topCellIndex,
                                                            double totalMassKilograms) noexcept {
    if (!(totalMassKilograms > 0.0) || topCellIndex >= fields.momentumKilogramMetersPerSecond.size() ||
        columnIndex >= grid.cellDirections.size()) {
        return {0.0, 0.0, 0.0};
    }
    const auto& momentum = fields.momentumKilogramMetersPerSecond[topCellIndex];
    if (momentum.coordinateX == 0.0 && momentum.coordinateY == 0.0 && momentum.coordinateZ == 0.0) {
        return {0.0, 0.0, 0.0};
    }
    const glm::dvec3 velocity{
        momentum.coordinateX / totalMassKilograms,
        momentum.coordinateY / totalMassKilograms,
        momentum.coordinateZ / totalMassKilograms,
    };
    const auto& normal = grid.cellDirections[columnIndex];
    const glm::dvec3 normalUnit{normal.coordinateX, normal.coordinateY, normal.coordinateZ};
    const glm::dvec3 tangentVelocity = velocity - glm::dot(velocity, normalUnit) * normalUnit;
    return (std::isfinite(tangentVelocity.x) && std::isfinite(tangentVelocity.y) && std::isfinite(tangentVelocity.z))
               ? tangentVelocity
               : glm::dvec3{0.0, 0.0, 0.0};
}

} // namespace

AuthoritativeFlowColumnData readAuthoritativeFlowColumnData(const planetRun::Snapshot& planetSnapshot,
                                                            std::uint32_t columnIndex) noexcept {
    AuthoritativeFlowColumnData columnData{};
    if (!planetSnapshot.sample || !planetSnapshot.sample->matter || !planetSnapshot.sample->matter->fields ||
        !planetSnapshot.sample->matter->grid) {
        return columnData;
    }

    const auto& matter = *planetSnapshot.sample->matter;
    const auto& fields = *matter.fields;
    const auto& grid = *matter.grid;
    if (columnIndex >= grid.totalCellCount || fields.radialLayerCount == 0U) {
        return columnData;
    }

    const std::uint32_t topCellIndex = world::surfaceCellIndex(columnIndex, fields.radialLayerCount);
    if (topCellIndex >= planetSnapshot.material.size() || topCellIndex >= planetSnapshot.mechanics.volumes.size()) {
        return columnData;
    }

    const double gravityMagnitude = core::computeVectorLength(
        planetSnapshot.mechanics.volumes[topCellIndex].meanAccelerationMetersPerSecondSquared);
    if (!std::isfinite(gravityMagnitude) || !(gravityMagnitude > 0.0)) {
        return columnData;
    }

    const auto& topState = planetSnapshot.material[topCellIndex];
    const auto laws = simulation::thermodynamics::defaultComponentLaws();
    const auto mixture = simulation::surfaceFlow::evaluateSurfaceFlowMixture(topState, laws);
    if (!mixture || !std::isfinite(topState.temperatureKelvin) || !(topState.temperatureKelvin > 0.0)) {
        return columnData;
    }

    const double outerRadiusMeters = fields.outerRadiusMeters[topCellIndex];
    const double innerRadiusMeters = fields.innerRadiusMeters[topCellIndex];
    const double surfaceColumnAreaSquareMeters =
        world::radialFaceAreaSquareMeters(grid.cellSolidAnglesSteradians[columnIndex], outerRadiusMeters);
    if (!std::isfinite(surfaceColumnAreaSquareMeters) || !(surfaceColumnAreaSquareMeters > 0.0)) {
        return columnData;
    }

    double ironMassKilograms = 0.0;
    double albedoMassKilograms = 0.0;
    glm::vec3 weightedMatteAlbedoRgb{0.0f, 0.0f, 0.0f};
    for (const auto& phase : topState.components) {
        const double speciesMassKilograms = phase.solidMassKilograms + phase.liquidMassKilograms;
        if (phase.component == simulation::thermodynamics::ironComponent) {
            ironMassKilograms += speciesMassKilograms;
        }
        if (const auto* equation = simulation::thermodynamics::findMaterialEquationOfState(laws, phase.component);
            equation != nullptr && speciesMassKilograms > 0.0) {
            weightedMatteAlbedoRgb +=
                static_cast<float>(speciesMassKilograms) * glm::vec3{static_cast<float>(equation->matteAlbedoRed),
                                                                     static_cast<float>(equation->matteAlbedoGreen),
                                                                     static_cast<float>(equation->matteAlbedoBlue)};
            albedoMassKilograms += speciesMassKilograms;
        }
    }

    const double totalMassKilograms = mixture->totalMassKilograms;
    const double cellVolumeCubicMeters = fields.volumeCubicMeters[topCellIndex];
    const double shellThicknessMeters = std::max(0.0, cellVolumeCubicMeters / surfaceColumnAreaSquareMeters);
    // Match global BuildPlanetSurfaceFlowState percolation gating (Costa et al. 2009): locked crystalline mush
    // below meltPercolationThreshold behaves as rigid crust (0 m mobile depth) and never activates a fluid overlay.
    const double liquidVolumeFraction =
        mixture->totalVolumeCubicMeters > 0.0
            ? std::clamp(mixture->liquidVolumeCubicMeters / mixture->totalVolumeCubicMeters, 0.0, 1.0)
            : 0.0;
    const double percolationThreshold = std::clamp(mixture->meltPercolationThreshold, 0.0, 0.999);
    const double mobileMeltFraction =
        liquidVolumeFraction > percolationThreshold
            ? std::clamp((liquidVolumeFraction - percolationThreshold) / (1.0 - percolationThreshold), 0.0, 1.0)
            : 0.0;
    const double availableLiquidDepthMeters = mobileMeltFraction * shellThicknessMeters;

    double substrateTemperatureKelvin = topState.temperatureKelvin;
    double substrateConductanceWattsPerSquareMeterKelvin = 0.0;
    if (fields.radialLayerCount >= 2U) {
        const std::uint32_t underlyingCellIndex =
            world::columnCellIndex(columnIndex, fields.radialLayerCount - 2U, fields.radialLayerCount);
        if (underlyingCellIndex < planetSnapshot.material.size()) {
            const auto& underlyingState = planetSnapshot.material[underlyingCellIndex];
            if (std::isfinite(underlyingState.temperatureKelvin) && underlyingState.temperatureKelvin > 0.0) {
                substrateTemperatureKelvin = underlyingState.temperatureKelvin;
            }
            const auto underlyingMixture = simulation::surfaceFlow::evaluateSurfaceFlowMixture(underlyingState, laws);
            const double underlyingConductivity = underlyingMixture
                                                      ? underlyingMixture->thermalConductivityWattsPerMeterKelvin
                                                      : mixture->thermalConductivityWattsPerMeterKelvin;
            const double topHalfThickness = 0.5 * std::max(outerRadiusMeters - innerRadiusMeters, 1.0e-3);
            const double underlyingHalfThickness = 0.5 * std::max(fields.outerRadiusMeters[underlyingCellIndex] -
                                                                      fields.innerRadiusMeters[underlyingCellIndex],
                                                                  1.0e-3);
            substrateConductanceWattsPerSquareMeterKelvin =
                computeSeriesInterfaceConductance(topHalfThickness, mixture->thermalConductivityWattsPerMeterKelvin,
                                                  underlyingHalfThickness, underlyingConductivity);
        }
    }

    if (planetSnapshot.tectonicSurface != nullptr && columnIndex < planetSnapshot.tectonicSurface->columns.size()) {
        const double convectiveHeatFlux =
            planetSnapshot.tectonicSurface->columns[columnIndex].convectiveHeatFluxWattsPerSquareMeter;
        const double temperatureGradientKelvin = substrateTemperatureKelvin - topState.temperatureKelvin;
        if (std::isfinite(convectiveHeatFlux) && convectiveHeatFlux > 0.0 && temperatureGradientKelvin > 1.0e-3) {
            substrateConductanceWattsPerSquareMeterKelvin += convectiveHeatFlux / temperatureGradientKelvin;
        }
    }

    columnData.elevationMeters = fields.surfaceRadiusMeters[columnIndex] - matter.reference.meanSurfaceRadiusMeters;
    columnData.temperatureKelvin = topState.temperatureKelvin;
    const double rawSkinTemperature = planetSnapshot.surfaceSkinTemperatureKelvin(columnIndex);
    columnData.surfaceSkinTemperatureKelvin = (std::isfinite(rawSkinTemperature) && rawSkinTemperature > 0.0)
                                                  ? std::clamp(rawSkinTemperature, 1.0, topState.temperatureKelvin)
                                                  : topState.temperatureKelvin;
    columnData.pressurePascals = std::max(0.0, topState.pressurePascals);
    columnData.ironFraction =
        totalMassKilograms > 0.0 ? std::clamp(ironMassKilograms / totalMassKilograms, 0.0, 1.0) : 0.0;
    columnData.liquidMassFraction =
        totalMassKilograms > 0.0 ? std::clamp(mixture->liquidMassKilograms / totalMassKilograms, 0.0, 1.0) : 0.0;
    columnData.availableLiquidDepthMeters = availableLiquidDepthMeters;
    columnData.shellThicknessMeters = shellThicknessMeters;
    columnData.gravityMetersPerSecondSquared = gravityMagnitude;
    columnData.substrateTemperatureKelvin = substrateTemperatureKelvin;
    columnData.substrateConductanceWattsPerSquareMeterKelvin = substrateConductanceWattsPerSquareMeterKelvin;
    columnData.thermalExpansivityPerKelvin =
        availableLiquidDepthMeters > 0.0
            ? evaluateIsobaricThermalExpansivityPerKelvin(fields, topCellIndex, columnData.pressurePascals,
                                                          columnData.temperatureKelvin, laws)
            : 0.0;
    columnData.globalTangentVelocityMetersPerSecond =
        extractGlobalColumnTangentVelocity(fields, grid, columnIndex, topCellIndex, totalMassKilograms);
    if (albedoMassKilograms > 0.0) {
        const glm::vec3 mineralMatteAlbedoRgb = weightedMatteAlbedoRgb / static_cast<float>(albedoMassKilograms);
        const float meltDarkening =
            static_cast<float>(std::clamp((columnData.surfaceSkinTemperatureKelvin - 900.0) / 700.0, 0.0, 1.0) *
                               std::clamp(columnData.liquidMassFraction, 0.0, 1.0));
        columnData.matteAlbedoRgb = glm::mix(mineralMatteAlbedoRgb, glm::vec3{0.052f, 0.042f, 0.038f}, meltDarkening);
    }
    columnData.mixture = *mixture;
    columnData.valid = true;
    return columnData;
}

} // namespace derivean::engine::surfaceFlowPatch
