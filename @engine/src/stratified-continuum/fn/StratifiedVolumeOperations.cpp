#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::stratifiedContinuum {

namespace {

void mergeSpanIntoTarget(StratifiedColumnSpan& target, const StratifiedColumnSpan& source,
                         const StratifiedContinuumMaterialCatalog& catalog) noexcept {
    const double targetSolidVolume = target.solidMassKilogramsPerSquareMeter /
                                     std::max(target.effectiveSolidGrainDensityKilogramsPerCubicMeter, 1.0);
    const double sourceSolidVolume = source.solidMassKilogramsPerSquareMeter /
                                     std::max(source.effectiveSolidGrainDensityKilogramsPerCubicMeter, 1.0);
    const double combinedSolidMass = target.solidMassKilogramsPerSquareMeter + source.solidMassKilogramsPerSquareMeter;
    const double combinedSolidVolume = targetSolidVolume + sourceSolidVolume;
    const double sourceWeight =
        combinedSolidMass > 0.0 ? (source.solidMassKilogramsPerSquareMeter / combinedSolidMass) : 0.0;
    const double targetWeight = 1.0 - sourceWeight;

    target.bottomElevationMeters = std::min(target.bottomElevationMeters, source.bottomElevationMeters);
    target.topElevationMeters = std::max(target.topElevationMeters, source.topElevationMeters);
    if (source.solidMassKilogramsPerSquareMeter > target.solidMassKilogramsPerSquareMeter) {
        target.materialPropertyRowIndex = source.materialPropertyRowIndex;
    }
    target.solidMassKilogramsPerSquareMeter = combinedSolidMass;
    if (combinedSolidVolume > 1.0e-12) {
        target.effectiveSolidGrainDensityKilogramsPerCubicMeter = combinedSolidMass / combinedSolidVolume;
    }
    target.cementationFraction = targetWeight * target.cementationFraction + sourceWeight * source.cementationFraction;
    target.brittleDamageFraction =
        targetWeight * target.brittleDamageFraction + sourceWeight * source.brittleDamageFraction;
    target.temperatureKelvin = targetWeight * target.temperatureKelvin + sourceWeight * source.temperatureKelvin;
    target.compressiveStressMegapascals =
        targetWeight * target.compressiveStressMegapascals + sourceWeight * source.compressiveStressMegapascals;

    if (source.poreFluid.carrierFluidMassKilogramsPerSquareMeter >
        target.poreFluid.carrierFluidMassKilogramsPerSquareMeter) {
        target.poreFluid.carrierFluidPropertyRowIndex = source.poreFluid.carrierFluidPropertyRowIndex;
    }
    target.poreFluid.carrierFluidMassKilogramsPerSquareMeter +=
        source.poreFluid.carrierFluidMassKilogramsPerSquareMeter;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        target.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] +=
            source.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex];
    }
    synchronizeSpanDerivedState(target, catalog);
}

} // namespace

StratifiedColumnSpan makeStratifiedColumnSpan(
    double bottomElevationMeters, double topElevationMeters, std::uint32_t materialPropertyRowIndex,
    double initialPorosityFraction, double initialCementationFraction, double initialBrittleDamageFraction,
    double temperatureKelvin, std::uint32_t carrierFluidPropertyRowIndex, double initialSaturationFraction,
    const std::array<double, maximumReactiveSoluteSpeciesCount>& initialSoluteConcentrationsKilogramsPerCubicMeter,
    const StratifiedContinuumMaterialCatalog& catalog) noexcept {
    StratifiedColumnSpan span{};
    const SolidMatrixPropertyRow& solidRow = resolveSolidMaterialRow(catalog, materialPropertyRowIndex);
    const CarrierFluidPropertyRow& fluidRow = resolveCarrierFluidRow(catalog, carrierFluidPropertyRowIndex);
    const double thicknessMeters = std::max(topElevationMeters - bottomElevationMeters, minimumSpanThicknessMeters);
    const double clampedPorosity =
        std::clamp(initialPorosityFraction, solidRow.minimumPorosityFraction, maximumPhysicalPorosityFraction);
    const double clampedSaturation = std::clamp(initialSaturationFraction, 0.0, 1.0);

    span.bottomElevationMeters = bottomElevationMeters;
    span.topElevationMeters = bottomElevationMeters + thicknessMeters;
    span.materialPropertyRowIndex = materialPropertyRowIndex;
    span.effectiveSolidGrainDensityKilogramsPerCubicMeter = solidRow.solidGrainDensityKilogramsPerCubicMeter;
    span.solidMassKilogramsPerSquareMeter =
        solidRow.solidGrainDensityKilogramsPerCubicMeter * (1.0 - clampedPorosity) * thicknessMeters;
    span.porosityFraction = clampedPorosity;
    span.cementationFraction = std::clamp(initialCementationFraction, 0.0, 1.0);
    span.brittleDamageFraction = std::clamp(initialBrittleDamageFraction, 0.0, 1.0);
    span.temperatureKelvin = std::max(temperatureKelvin, minimumTemperatureKelvin);

    span.poreFluid.carrierFluidPropertyRowIndex = carrierFluidPropertyRowIndex;
    const double fluidVolumeDepthMeters = clampedPorosity * thicknessMeters * clampedSaturation;
    span.poreFluid.carrierFluidMassKilogramsPerSquareMeter =
        fluidVolumeDepthMeters * fluidRow.fluidDensityKilogramsPerCubicMeter;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        const double concentration = std::max(0.0, initialSoluteConcentrationsKilogramsPerCubicMeter[speciesIndex]);
        span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] =
            concentration * fluidVolumeDepthMeters;
    }
    synchronizeSpanDerivedState(span, catalog);
    return span;
}

void synchronizeSpanDerivedState(StratifiedColumnSpan& span,
                                 const StratifiedContinuumMaterialCatalog& catalog) noexcept {
    const SolidMatrixPropertyRow& solidRow = resolveSolidMaterialRow(catalog, span.materialPropertyRowIndex);
    const CarrierFluidPropertyRow& fluidRow =
        resolveCarrierFluidRow(catalog, span.poreFluid.carrierFluidPropertyRowIndex);
    const double thicknessMeters =
        std::max(span.topElevationMeters - span.bottomElevationMeters, minimumSpanThicknessMeters);
    const double solidDensity = std::max(span.effectiveSolidGrainDensityKilogramsPerCubicMeter, 1.0);
    const double solidVolumeDepthMeters = std::max(0.0, span.solidMassKilogramsPerSquareMeter) / solidDensity;

    span.porosityFraction =
        std::clamp(1.0 - (solidVolumeDepthMeters / thicknessMeters), minimumPhysicalPorosityFraction, 1.0);
    span.cementationFraction = std::clamp(span.cementationFraction, 0.0, 1.0);
    span.brittleDamageFraction = std::clamp(span.brittleDamageFraction, 0.0, 1.0);
    span.temperatureKelvin = std::max(span.temperatureKelvin, minimumTemperatureKelvin);

    const double poreVolumeDepthMeters =
        std::max(span.porosityFraction * thicknessMeters, minimumFluidVolumeDepthMeters);
    const double fluidVolumeDepthMeters = std::max(0.0, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter) /
                                          std::max(fluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);
    span.poreFluid.saturationFraction = std::clamp(fluidVolumeDepthMeters / poreVolumeDepthMeters, 0.0, 1.0);

    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        const double soluteMass =
            std::max(0.0, span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex]);
        span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] = soluteMass;
        span.poreFluid.soluteConcentrationKilogramsPerCubicMeter[speciesIndex] =
            fluidVolumeDepthMeters > minimumFluidVolumeDepthMeters ? (soluteMass / fluidVolumeDepthMeters) : 0.0;
    }

    span.poreFluid.wetDarkeningReflectanceFactor = computeLeknerDorfWetDarkeningFactor(
        fluidRow.refractiveIndex, solidRow.dryDiffuseReflectance, span.poreFluid.saturationFraction);
    span.effectiveTensileStrengthMegapascals =
        computeEffectiveTensileStrengthMegapascals(solidRow, span.cementationFraction, span.brittleDamageFraction);
}

void canonicalizeColumnSpans(
    std::vector<StratifiedColumnSpan>& columnSpans, const StratifiedContinuumMaterialCatalog& catalog,
    double& drainedSolidMassPerAreaKilogramsPerSquareMeterInOut,
    double& drainedCarrierFluidMassPerAreaKilogramsPerSquareMeterInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSoluteMassPerAreaKilogramsPerSquareMeterInOut) {
    std::stable_sort(columnSpans.begin(), columnSpans.end(),
                     [](const StratifiedColumnSpan& leftSpan, const StratifiedColumnSpan& rightSpan) noexcept {
                         return leftSpan.bottomElevationMeters < rightSpan.bottomElevationMeters;
                     });

    std::vector<StratifiedColumnSpan> cleanedSpans;
    cleanedSpans.reserve(columnSpans.size());
    for (StratifiedColumnSpan& span : columnSpans) {
        const double thicknessMeters = span.topElevationMeters - span.bottomElevationMeters;
        if (thicknessMeters <= minimumSpanThicknessMeters ||
            span.solidMassKilogramsPerSquareMeter <= minimumSolidMassKilogramsPerSquareMeter) {
            if (!cleanedSpans.empty() &&
                std::abs(span.bottomElevationMeters - cleanedSpans.back().topElevationMeters) <=
                    verticalContactToleranceMeters * 10.0) {
                cleanedSpans.back().solidMassKilogramsPerSquareMeter +=
                    std::max(0.0, span.solidMassKilogramsPerSquareMeter);
                cleanedSpans.back().poreFluid.carrierFluidMassKilogramsPerSquareMeter +=
                    std::max(0.0, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter);
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    cleanedSpans.back().poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] +=
                        std::max(0.0, span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex]);
                }
                synchronizeSpanDerivedState(cleanedSpans.back(), catalog);
            } else {
                drainedSolidMassPerAreaKilogramsPerSquareMeterInOut +=
                    std::max(0.0, span.solidMassKilogramsPerSquareMeter);
                drainedCarrierFluidMassPerAreaKilogramsPerSquareMeterInOut +=
                    std::max(0.0, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter);
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    drainedSoluteMassPerAreaKilogramsPerSquareMeterInOut[speciesIndex] +=
                        std::max(0.0, span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex]);
                }
            }
            continue;
        }
        if (!cleanedSpans.empty()) {
            StratifiedColumnSpan& previousSpan = cleanedSpans.back();
            const bool touchesPrevious =
                span.bottomElevationMeters <= previousSpan.topElevationMeters + verticalContactToleranceMeters;
            if (touchesPrevious &&
                (thicknessMeters < sliverMergeThicknessMeters ||
                 (previousSpan.topElevationMeters - previousSpan.bottomElevationMeters) < sliverMergeThicknessMeters)) {
                mergeSpanIntoTarget(previousSpan, span, catalog);
                continue;
            }
            if (span.bottomElevationMeters < previousSpan.topElevationMeters) {
                span.bottomElevationMeters = previousSpan.topElevationMeters;
                if (span.topElevationMeters <= span.bottomElevationMeters + minimumSpanThicknessMeters) {
                    mergeSpanIntoTarget(previousSpan, span, catalog);
                    continue;
                }
            }
        }
        synchronizeSpanDerivedState(span, catalog);
        cleanedSpans.push_back(span);
    }
    columnSpans = std::move(cleanedSpans);
}

StratifiedMatterVolume buildStratifiedVolumeFromColumnSpans(
    std::uint32_t columnCountEast, std::uint32_t columnCountNorth, double columnSpacingMeters, double originEastMeters,
    double originNorthMeters, double basalElevationMeters,
    std::vector<std::vector<StratifiedColumnSpan>> perColumnSpans, const StratifiedContinuumMaterialCatalog& catalog,
    core::WorkQueue* workQueue) {
    const std::size_t columnCount =
        static_cast<std::size_t>(columnCountEast) * static_cast<std::size_t>(columnCountNorth);
    perColumnSpans.resize(columnCount);

    std::vector<double> columnDrainedSolid(columnCount, 0.0);
    std::vector<double> columnDrainedFluid(columnCount, 0.0);
    std::vector<std::array<double, maximumReactiveSoluteSpeciesCount>> columnDrainedSolute(columnCount);
    detail::runDeterministicIndexBatch(columnCount, workQueue, [&](std::size_t columnIndex) {
        canonicalizeColumnSpans(perColumnSpans[columnIndex], catalog, columnDrainedSolid[columnIndex],
                                columnDrainedFluid[columnIndex], columnDrainedSolute[columnIndex]);
    });

    StratifiedMatterVolume volume{};
    volume.columnCountEast = columnCountEast;
    volume.columnCountNorth = columnCountNorth;
    volume.columnSpacingMeters = std::max(columnSpacingMeters, 1.0e-3);
    volume.originEastMeters = originEastMeters;
    volume.originNorthMeters = originNorthMeters;
    volume.basalElevationMeters = basalElevationMeters;
    detail::packCanonicalColumnSpansIntoVolume(perColumnSpans, volume);
    return volume;
}

std::span<const StratifiedColumnSpan> getColumnSpans(const StratifiedMatterVolume& volume, std::uint32_t eastIndex,
                                                     std::uint32_t northIndex) noexcept {
    if (eastIndex >= volume.columnCountEast || northIndex >= volume.columnCountNorth) {
        return {};
    }
    const std::size_t columnIndex =
        static_cast<std::size_t>(northIndex) * static_cast<std::size_t>(volume.columnCountEast) +
        static_cast<std::size_t>(eastIndex);
    if (columnIndex + 1U >= volume.columnSpanOffsets.size()) {
        return {};
    }
    const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
    const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
    if (endOffset > volume.spans.size() || beginOffset > endOffset) {
        return {};
    }
    return std::span<const StratifiedColumnSpan>(volume.spans.data() + beginOffset, endOffset - beginOffset);
}

} // namespace derivean::engine::stratifiedContinuum
