#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratified-continuum/fn/InternalStratifiedCompilationHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/schema/StratifiedCompilationColumnInput.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::stratifiedContinuum::detail {

inline void compileStratifiedColumnSpansFromInput(const StratifiedCompilationColumnInput& input,
                                                  double basalElevationMeters,
                                                  const glm::dvec3& planetFixedPositionMeters,
                                                  const StratifiedContinuumMaterialCatalog& catalog,
                                                  StratifiedColumnSpanBucket& columnBucketOut) {
    columnBucketOut.clear();
    const double topElevationMeters = std::max(input.surfaceElevationMeters, basalElevationMeters + 0.5);
    const double columnDepthMeters = topElevationMeters - basalElevationMeters;
    const double regolithThicknessMeters =
        input.regolithCoverThicknessMeters > minimumSpanThicknessMeters
            ? std::min(input.regolithCoverThicknessMeters, std::max(0.0, columnDepthMeters - 0.25))
            : 0.0;
    const double bedrockTopMeters = topElevationMeters - regolithThicknessMeters;
    const CarrierFluidPropertyRow& aqueousRow = resolveCarrierFluidRow(catalog, aqueousCarrierFluidRowIndex);
    const double fluidDensity = std::max(aqueousRow.fluidDensityKilogramsPerCubicMeter, 1.0);

    ConstituentMassFractionArray surfaceRegolithFractions = input.constituentMassFractions;
    double surfaceTemperatureKelvin = input.temperatureKelvin;
    PendingClippedSliverMass pendingBasalSliver{};

    if (input.hasAuthoritativeHorizonStack && input.horizonCount > 0U) {
        const std::uint32_t horizonCount = std::min<std::uint32_t>(
            input.horizonCount, static_cast<std::uint32_t>(maximumCompilationStratigraphicHorizons));
        for (std::uint32_t horizonIndex = 0U; horizonIndex < horizonCount; ++horizonIndex) {
            const StratifiedCompilationHorizonLayer& layer = input.horizons[horizonIndex];
            const double originalThickness = layer.topElevationMeters - layer.bottomElevationMeters;
            if (!(originalThickness > minimumSpanThicknessMeters)) {
                continue;
            }
            const double effectiveBottom = std::max(layer.bottomElevationMeters, basalElevationMeters);
            const double effectiveTop = std::min(layer.topElevationMeters, bedrockTopMeters);
            const double clippedThickness = effectiveTop - effectiveBottom;
            if (!(clippedThickness > 0.0)) {
                continue;
            }
            const double clipRatio = std::clamp(clippedThickness / originalThickness, 0.0, 1.0);
            std::array<double, solidConstituentEndMemberCount> clippedSolid{};
            for (std::size_t index = 0U; index < solidConstituentEndMemberCount; ++index) {
                clippedSolid[index] =
                    std::max(0.0, layer.constituentSolidMassKilogramsPerSquareMeter[index]) * clipRatio;
            }
            const double clippedFluidMass = std::max(0.0, layer.poreFluidMassKilogramsPerSquareMeter) * clipRatio;
            std::array<double, maximumReactiveSoluteSpeciesCount> clippedSolutes{};
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                clippedSolutes[speciesIndex] =
                    std::max(0.0, layer.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex]) * clipRatio;
            }

            const double headMeters = input.subsurfaceFluidTableHeadMeters;
            const bool splitAtFluidTable = std::isfinite(headMeters) && clippedFluidMass > 0.0 &&
                                           headMeters > effectiveBottom + 0.25 && headMeters < effectiveTop - 0.25;
            if (splitAtFluidTable) {
                const double lowerThickness = headMeters - effectiveBottom;
                const double lowerFraction = lowerThickness / clippedThickness;
                const double upperFraction = 1.0 - lowerFraction;
                std::array<double, solidConstituentEndMemberCount> lowerSolid{};
                std::array<double, solidConstituentEndMemberCount> upperSolid{};
                for (std::size_t index = 0U; index < solidConstituentEndMemberCount; ++index) {
                    lowerSolid[index] = clippedSolid[index] * lowerFraction;
                    upperSolid[index] = clippedSolid[index] * upperFraction;
                }
                const double lowerPoreCapacityMass = layer.porosityFraction * lowerThickness * fluidDensity;
                const double lowerFluidMass = std::min(clippedFluidMass, lowerPoreCapacityMass);
                const double upperFluidMass = std::max(0.0, clippedFluidMass - lowerFluidMass);
                const double lowerFluidShare = clippedFluidMass > 0.0 ? (lowerFluidMass / clippedFluidMass) : 0.0;
                std::array<double, maximumReactiveSoluteSpeciesCount> lowerSolutes{};
                std::array<double, maximumReactiveSoluteSpeciesCount> upperSolutes{};
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    lowerSolutes[speciesIndex] = clippedSolutes[speciesIndex] * lowerFluidShare;
                    upperSolutes[speciesIndex] =
                        std::max(0.0, clippedSolutes[speciesIndex] - lowerSolutes[speciesIndex]);
                }
                emitContinuousMixtureSpan(
                    effectiveBottom, headMeters, lowerSolid, layer.cementationFraction, layer.brittleDamageFraction,
                    layer.fabricCoherenceFraction, layer.temperatureKelvin, lowerFluidMass, lowerSolutes,
                    planetFixedPositionMeters, input, originalThickness, catalog, pendingBasalSliver, columnBucketOut);
                emitContinuousMixtureSpan(
                    headMeters, effectiveTop, upperSolid, layer.cementationFraction, layer.brittleDamageFraction,
                    layer.fabricCoherenceFraction, layer.temperatureKelvin, upperFluidMass, upperSolutes,
                    planetFixedPositionMeters, input, originalThickness, catalog, pendingBasalSliver, columnBucketOut);
            } else {
                emitContinuousMixtureSpan(
                    effectiveBottom, effectiveTop, clippedSolid, layer.cementationFraction, layer.brittleDamageFraction,
                    layer.fabricCoherenceFraction, layer.temperatureKelvin, clippedFluidMass, clippedSolutes,
                    planetFixedPositionMeters, input, originalThickness, catalog, pendingBasalSliver, columnBucketOut);
            }
            std::uint32_t unusedDominant = 0U;
            surfaceRegolithFractions = normalizeConstituentMassFractions(clippedSolid, 0U, unusedDominant);
            surfaceTemperatureKelvin = layer.temperatureKelvin;
        }
    }

    if (columnBucketOut.empty()) {
        std::uint32_t dominantRow = 0U;
        const ConstituentMassFractionArray fractions =
            normalizeConstituentMassFractions(input.constituentMassFractions, 0U, dominantRow);
        const SolidMatrixPropertyRow solidRow =
            evaluateEffectiveSolidMatrixRowForFractions(fractions, dominantRow, catalog);
        const double clampedPorosity = std::clamp(
            input.porosityFraction, std::max(solidRow.minimumPorosityFraction, minimumPhysicalPorosityFraction),
            maximumPhysicalPorosityFraction);
        const double bedrockThickness = std::max(bedrockTopMeters - basalElevationMeters, minimumSpanThicknessMeters);
        const double totalSolidMass =
            solidRow.solidGrainDensityKilogramsPerCubicMeter * (1.0 - clampedPorosity) * bedrockThickness;
        std::array<double, solidConstituentEndMemberCount> constituentMasses{};
        for (std::size_t index = 0U; index < solidConstituentEndMemberCount; ++index) {
            constituentMasses[index] = totalSolidMass * fractions[index];
        }
        const double midpointElevationMeters = 0.5 * (basalElevationMeters + bedrockTopMeters);
        double saturationFraction = std::clamp(input.seepageWetnessFraction, 0.0, 1.0);
        if (std::isfinite(input.subsurfaceFluidTableHeadMeters) &&
            input.subsurfaceFluidTableHeadMeters > basalElevationMeters - 500.0) {
            const double capillaryHeadMeters = input.subsurfaceFluidTableHeadMeters - midpointElevationMeters;
            const double effectiveSaturation =
                computeVanGenuchtenInverseEffectiveSaturation(capillaryHeadMeters, solidRow, aqueousRow);
            const double equilibriumSaturation =
                solidRow.residualSaturationFraction + (1.0 - solidRow.residualSaturationFraction) * effectiveSaturation;
            saturationFraction = std::clamp(std::max(saturationFraction, equilibriumSaturation), 0.0, 1.0);
        }
        const double fluidMass = clampedPorosity * bedrockThickness * saturationFraction * fluidDensity;
        emitContinuousMixtureSpan(basalElevationMeters, bedrockTopMeters, constituentMasses, input.cementationFraction,
                                  input.brittleDamageFraction, 0.70, input.temperatureKelvin, fluidMass,
                                  std::array<double, maximumReactiveSoluteSpeciesCount>{}, planetFixedPositionMeters,
                                  input, bedrockThickness, catalog, pendingBasalSliver, columnBucketOut);
        surfaceRegolithFractions = fractions;
    }

    if (regolithThicknessMeters > minimumSpanThicknessMeters) {
        std::uint32_t dominantRow = 0U;
        const ConstituentMassFractionArray fractions =
            normalizeConstituentMassFractions(surfaceRegolithFractions, 0U, dominantRow);
        const SolidMatrixPropertyRow solidRow =
            evaluateEffectiveSolidMatrixRowForFractions(fractions, dominantRow, catalog);
        const double regolithPorosity =
            std::clamp(defaultTalusPorosityFraction, solidRow.minimumPorosityFraction, maximumPhysicalPorosityFraction);
        const double regolithSolidMass =
            solidRow.solidGrainDensityKilogramsPerCubicMeter * (1.0 - regolithPorosity) * regolithThicknessMeters;
        std::array<double, solidConstituentEndMemberCount> regolithMasses{};
        for (std::size_t index = 0U; index < solidConstituentEndMemberCount; ++index) {
            regolithMasses[index] = regolithSolidMass * fractions[index];
        }
        const double regolithFluidMass = regolithPorosity * regolithThicknessMeters *
                                         std::clamp(input.seepageWetnessFraction, 0.0, 1.0) * fluidDensity;
        columnBucketOut.push_back(makeStratifiedColumnSpanFromMixture(
            bedrockTopMeters, topElevationMeters, regolithMasses, 0.05, 0.65, surfaceTemperatureKelvin,
            aqueousCarrierFluidRowIndex, regolithFluidMass, std::array<double, maximumReactiveSoluteSpeciesCount>{},
            1.0, 1.0, catalog));
    }
}

} // namespace derivean::engine::stratifiedContinuum::detail
