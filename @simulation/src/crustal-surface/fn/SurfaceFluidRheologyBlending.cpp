#include "crustal-surface/fn/AdvanceSurfaceFluidGravityCurrent.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalSurface {

void finalizeSurfaceFluidRheology(SurfaceFluidRheologyParameters& rheology) noexcept {
    rheology.solidusTemperatureKelvin = std::max(rheology.solidusTemperatureKelvin, 1.0);
    rheology.liquidusTemperatureKelvin =
        std::max(rheology.liquidusTemperatureKelvin, rheology.solidusTemperatureKelvin);
    rheology.lockupCrystalFraction = std::clamp(rheology.lockupCrystalFraction, 0.25, 0.90);
    const double meltingBandKelvin = rheology.liquidusTemperatureKelvin - rheology.solidusTemperatureKelvin;
    rheology.lockupTemperatureKelvin =
        meltingBandKelvin > 0.0
            ? (rheology.liquidusTemperatureKelvin - rheology.lockupCrystalFraction * meltingBandKelvin)
            : rheology.solidusTemperatureKelvin;
    rheology.fluidDensityKilogramsPerCubicMeter = std::max(rheology.fluidDensityKilogramsPerCubicMeter, 1.0);
    rheology.liquidViscosityPascalSeconds = std::max(std::exp(rheology.logLiquidViscosity), 1.0e-6);
    rheology.specificHeatJoulesPerKilogramKelvin = std::max(rheology.specificHeatJoulesPerKilogramKelvin, 100.0);
    rheology.latentHeatOfFusionJoulesPerKilogram = std::max(rheology.latentHeatOfFusionJoulesPerKilogram, 0.0);
    rheology.effectiveHeatCapacityJoulesPerKilogramKelvin =
        rheology.specificHeatJoulesPerKilogramKelvin +
        (meltingBandKelvin > 0.0 ? (rheology.latentHeatOfFusionJoulesPerKilogram / meltingBandKelvin) : 0.0);
    rheology.thermalEmissivity = std::clamp(rheology.thermalEmissivity, 0.1, 1.0);
}

void accumulateWeightedSurfaceFluidRheology(WeightedSurfaceFluidRheologyAccumulator& target,
                                            const SurfaceFluidRheologyParameters& source,
                                            double volumeWeight) noexcept {
    target.solidusTemperatureKelvin += volumeWeight * source.solidusTemperatureKelvin;
    target.liquidusTemperatureKelvin += volumeWeight * source.liquidusTemperatureKelvin;
    target.lockupCrystalFraction += volumeWeight * source.lockupCrystalFraction;
    target.fluidDensityKilogramsPerCubicMeter += volumeWeight * source.fluidDensityKilogramsPerCubicMeter;
    target.logLiquidViscosity += volumeWeight * source.logLiquidViscosity;
    target.specificHeatJoulesPerKilogramKelvin += volumeWeight * source.specificHeatJoulesPerKilogramKelvin;
    target.latentHeatOfFusionJoulesPerKilogram += volumeWeight * source.latentHeatOfFusionJoulesPerKilogram;
    target.thermalEmissivity += volumeWeight * source.thermalEmissivity;
}

void blendSurfaceFluidCellRheology(SurfaceFluidRheologyParameters& target, double retainedWeight,
                                   const WeightedSurfaceFluidRheologyAccumulator& incoming,
                                   double totalWeight) noexcept {
    if (!(totalWeight > 0.0)) {
        return;
    }
    const double inverseWeight = 1.0 / totalWeight;
    target.solidusTemperatureKelvin =
        (retainedWeight * target.solidusTemperatureKelvin + incoming.solidusTemperatureKelvin) * inverseWeight;
    target.liquidusTemperatureKelvin =
        (retainedWeight * target.liquidusTemperatureKelvin + incoming.liquidusTemperatureKelvin) * inverseWeight;
    target.lockupCrystalFraction =
        (retainedWeight * target.lockupCrystalFraction + incoming.lockupCrystalFraction) * inverseWeight;
    target.fluidDensityKilogramsPerCubicMeter =
        (retainedWeight * target.fluidDensityKilogramsPerCubicMeter + incoming.fluidDensityKilogramsPerCubicMeter) *
        inverseWeight;
    target.logLiquidViscosity =
        (retainedWeight * target.logLiquidViscosity + incoming.logLiquidViscosity) * inverseWeight;
    target.specificHeatJoulesPerKilogramKelvin =
        (retainedWeight * target.specificHeatJoulesPerKilogramKelvin + incoming.specificHeatJoulesPerKilogramKelvin) *
        inverseWeight;
    target.latentHeatOfFusionJoulesPerKilogram =
        (retainedWeight * target.latentHeatOfFusionJoulesPerKilogram + incoming.latentHeatOfFusionJoulesPerKilogram) *
        inverseWeight;
    target.thermalEmissivity = (retainedWeight * target.thermalEmissivity + incoming.thermalEmissivity) * inverseWeight;
    finalizeSurfaceFluidRheology(target);
}

void injectScheduledSurfaceFluidSource(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                       double radiusSquaredSquareMeters,
                                       const SurfaceFluidScheduledInjection& injection,
                                       SurfaceFluidTransportWorkspace& workspace,
                                       std::vector<std::uint32_t>& mobileCells, std::vector<std::uint32_t>& mobileStamp,
                                       std::uint32_t mobileStampValue) {
    if (injection.distribution == nullptr || !(injection.emergingFluidVolumeCubicMeters > 0.0)) {
        return;
    }
    const auto& distribution = *injection.distribution;
    const std::size_t activeSpeciesCount = workspace.speciesThicknessMeters.size();
    for (std::size_t slot = 0U; slot < distribution.sourceCells.size(); ++slot) {
        const std::uint32_t cellIndex = distribution.sourceCells[slot];
        const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        if (!(cellArea > 0.0)) {
            continue;
        }
        const double addedThickness =
            (injection.emergingFluidVolumeCubicMeters * distribution.sourceWeights[slot]) / cellArea;
        if (!(addedThickness > 0.0)) {
            continue;
        }
        const double existingThickness = workspace.thicknessMeters[cellIndex];
        const double combinedThickness = existingThickness + addedThickness;
        if (!(existingThickness > 0.0)) {
            workspace.temperatureKelvin[cellIndex] = injection.sourceTemperatureKelvin;
            workspace.sourceTemperatureKelvin[cellIndex] = injection.sourceTemperatureKelvin;
            workspace.cellRheology[cellIndex] = injection.rheology;
        } else {
            workspace.temperatureKelvin[cellIndex] = (existingThickness * workspace.temperatureKelvin[cellIndex] +
                                                      addedThickness * injection.sourceTemperatureKelvin) /
                                                     combinedThickness;
            workspace.sourceTemperatureKelvin[cellIndex] =
                (existingThickness * workspace.sourceTemperatureKelvin[cellIndex] +
                 addedThickness * injection.sourceTemperatureKelvin) /
                combinedThickness;
            WeightedSurfaceFluidRheologyAccumulator addedRheology{};
            accumulateWeightedSurfaceFluidRheology(addedRheology, injection.rheology, addedThickness);
            blendSurfaceFluidCellRheology(workspace.cellRheology[cellIndex], existingThickness, addedRheology,
                                          combinedThickness);
        }

        for (std::uint32_t speciesIndex = 0U; speciesIndex < injection.speciesCount; ++speciesIndex) {
            const std::uint32_t activeSlot = injection.activeSpeciesSlots[speciesIndex];
            if (activeSlot < activeSpeciesCount) {
                workspace.speciesThicknessMeters[activeSlot][cellIndex] +=
                    addedThickness * injection.speciesVolumeFractions[speciesIndex];
            }
        }
        double updatedThickness = 0.0;
        for (std::size_t activeSlot = 0U; activeSlot < activeSpeciesCount; ++activeSlot) {
            updatedThickness += workspace.speciesThicknessMeters[activeSlot][cellIndex];
        }
        workspace.thicknessMeters[cellIndex] = updatedThickness;

        if (workspace.activeStamp[cellIndex] != workspace.stampCounter) {
            workspace.activeStamp[cellIndex] = workspace.stampCounter;
            workspace.activeCells.push_back(cellIndex);
        }
        if (updatedThickness > 1.0e-6 &&
            workspace.temperatureKelvin[cellIndex] > workspace.cellRheology[cellIndex].lockupTemperatureKelvin &&
            mobileStamp[cellIndex] != mobileStampValue) {
            mobileStamp[cellIndex] = mobileStampValue;
            mobileCells.push_back(cellIndex);
        }
    }
}

} // namespace derivean::simulation::crustalSurface
