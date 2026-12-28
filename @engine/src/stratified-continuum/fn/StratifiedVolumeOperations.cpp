#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::stratifiedContinuum {

namespace {

template <typename ColumnContainer>
[[nodiscard]] StratifiedMatterVolume buildStratifiedVolumeFromContainer(
    std::uint32_t columnCountEast, std::uint32_t columnCountNorth, double columnSpacingMeters, double originEastMeters,
    double originNorthMeters, double basalElevationMeters, ColumnContainer& perColumnSpans,
    const StratifiedContinuumMaterialCatalog& catalog, core::WorkQueue* workQueue) {
    const std::size_t columnCount =
        static_cast<std::size_t>(columnCountEast) * static_cast<std::size_t>(columnCountNorth);
    detail::runDeterministicIndexBatch(columnCount, workQueue, [&](std::size_t columnIndex) {
        double drainedSolid = 0.0;
        double drainedFluid = 0.0;
        std::array<double, maximumReactiveSoluteSpeciesCount> drainedSolute{};
        canonicalizeColumnSpans(perColumnSpans[columnIndex], catalog, drainedSolid, drainedFluid, drainedSolute);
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
    span.carrierFluidPropertyRowIndex = carrierFluidPropertyRowIndex;
    span.effectiveSolidGrainDensityKilogramsPerCubicMeter =
        static_cast<float>(solidRow.solidGrainDensityKilogramsPerCubicMeter);
    span.solidMassKilogramsPerSquareMeter =
        solidRow.solidGrainDensityKilogramsPerCubicMeter * (1.0 - clampedPorosity) * thicknessMeters;
    span.porosityFraction = static_cast<float>(clampedPorosity);
    span.cementationFraction = static_cast<float>(std::clamp(initialCementationFraction, 0.0, 1.0));
    span.brittleDamageFraction = static_cast<float>(std::clamp(initialBrittleDamageFraction, 0.0, 1.0));
    span.temperatureKelvin = static_cast<float>(std::max(temperatureKelvin, minimumTemperatureKelvin));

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
    const CarrierFluidPropertyRow& fluidRow = resolveCarrierFluidRow(catalog, span.carrierFluidPropertyRowIndex);
    const double thicknessMeters =
        std::max(span.topElevationMeters - span.bottomElevationMeters, minimumSpanThicknessMeters);
    const double solidDensity =
        std::max(static_cast<double>(span.effectiveSolidGrainDensityKilogramsPerCubicMeter), 1.0);
    const double solidVolumeDepthMeters = std::max(0.0, span.solidMassKilogramsPerSquareMeter) / solidDensity;

    const double clampedPorosity =
        std::clamp(1.0 - (solidVolumeDepthMeters / thicknessMeters), minimumPhysicalPorosityFraction, 1.0);
    const double clampedCementation = std::clamp(static_cast<double>(span.cementationFraction), 0.0, 1.0);
    const double clampedDamage = std::clamp(static_cast<double>(span.brittleDamageFraction), 0.0, 1.0);
    const double clampedTemperature = std::max(static_cast<double>(span.temperatureKelvin), minimumTemperatureKelvin);

    span.porosityFraction = static_cast<float>(clampedPorosity);
    span.cementationFraction = static_cast<float>(clampedCementation);
    span.brittleDamageFraction = static_cast<float>(clampedDamage);
    span.temperatureKelvin = static_cast<float>(clampedTemperature);

    const double poreVolumeDepthMeters = std::max(clampedPorosity * thicknessMeters, minimumFluidVolumeDepthMeters);
    const double fluidVolumeDepthMeters = std::max(0.0, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter) /
                                          std::max(fluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);
    const double clampedSaturation = std::clamp(fluidVolumeDepthMeters / poreVolumeDepthMeters, 0.0, 1.0);
    span.poreFluid.saturationFraction = static_cast<float>(clampedSaturation);

    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        const double soluteMass =
            std::max(0.0, span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex]);
        span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] = soluteMass;
        span.poreFluid.soluteConcentrationKilogramsPerCubicMeter[speciesIndex] =
            fluidVolumeDepthMeters > minimumFluidVolumeDepthMeters
                ? static_cast<float>(soluteMass / fluidVolumeDepthMeters)
                : 0.0f;
    }

    span.poreFluid.wetDarkeningReflectanceFactor = static_cast<float>(computeLeknerDorfWetDarkeningFactor(
        fluidRow.refractiveIndex, solidRow.dryDiffuseReflectance, clampedSaturation));
    span.effectiveTensileStrengthMegapascals =
        static_cast<float>(computeEffectiveTensileStrengthMegapascals(solidRow, clampedCementation, clampedDamage));
}

StratifiedMatterVolume buildStratifiedVolumeFromColumnSpans(
    std::uint32_t columnCountEast, std::uint32_t columnCountNorth, double columnSpacingMeters, double originEastMeters,
    double originNorthMeters, double basalElevationMeters,
    std::vector<std::vector<StratifiedColumnSpan>> perColumnSpans, const StratifiedContinuumMaterialCatalog& catalog,
    core::WorkQueue* workQueue) {
    const std::size_t columnCount =
        static_cast<std::size_t>(columnCountEast) * static_cast<std::size_t>(columnCountNorth);
    perColumnSpans.resize(columnCount);
    return buildStratifiedVolumeFromContainer(columnCountEast, columnCountNorth, columnSpacingMeters, originEastMeters,
                                              originNorthMeters, basalElevationMeters, perColumnSpans, catalog,
                                              workQueue);
}

StratifiedMatterVolume buildStratifiedVolumeFromColumnArena(
    std::uint32_t columnCountEast, std::uint32_t columnCountNorth, double columnSpacingMeters, double originEastMeters,
    double originNorthMeters, double basalElevationMeters, StratifiedColumnSpanArena& perColumnSpans,
    const StratifiedContinuumMaterialCatalog& /*catalog*/, core::WorkQueue* /*workQueue*/) {
    StratifiedMatterVolume volume{};
    volume.columnCountEast = columnCountEast;
    volume.columnCountNorth = columnCountNorth;
    volume.columnSpacingMeters = std::max(columnSpacingMeters, 1.0e-3);
    volume.originEastMeters = originEastMeters;
    volume.originNorthMeters = originNorthMeters;
    volume.basalElevationMeters = basalElevationMeters;
    detail::packChunkedColumnSpansIntoVolume(perColumnSpans, volume);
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
