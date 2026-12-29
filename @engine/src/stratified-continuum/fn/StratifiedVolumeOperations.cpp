#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/schema/StratifiedContinuumStepWorkspace.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::engine::stratifiedContinuum {

namespace {

template <typename ColumnContainer>
[[nodiscard]] StratifiedMatterVolume buildStratifiedVolumeFromContainer(
    std::uint32_t columnCountEast, std::uint32_t columnCountNorth, double columnSpacingMeters, double originEastMeters,
    double originNorthMeters, double basalElevationMeters, ColumnContainer& perColumnSpans,
    const StratifiedContinuumMaterialCatalog& catalog, core::WorkQueue* workQueue,
    StratifiedVolumeBoundaryFluxes* drainedFluxesOut) {
    const std::size_t columnCount =
        static_cast<std::size_t>(columnCountEast) * static_cast<std::size_t>(columnCountNorth);
    const double safeSpacingMeters = std::max(columnSpacingMeters, 1.0e-3);
    const double cellAreaSquareMeters = safeSpacingMeters * safeSpacingMeters;
    const std::size_t chunkCount = detail::computeFluxReductionChunkCount(columnCount);
    std::vector<StratifiedVolumeBoundaryFluxes> chunkDrainedFluxes(chunkCount);

    detail::runDeterministicIndexBatch(chunkCount, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t beginColumn = chunkIndex * detail::deterministicFluxReductionChunkColumns;
        const std::size_t endColumn =
            std::min(columnCount, beginColumn + detail::deterministicFluxReductionChunkColumns);
        world::CompensatedSum chunkSolidSum{};
        world::CompensatedSum chunkFluidSum{};
        std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> chunkSoluteSums{};
        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            double drainedSolid = 0.0;
            double drainedFluid = 0.0;
            std::array<double, maximumReactiveSoluteSpeciesCount> drainedSolute{};
            canonicalizeColumnSpans(perColumnSpans[columnIndex], catalog, drainedSolid, drainedFluid, drainedSolute);
            world::accumulate(chunkSolidSum, drainedSolid * cellAreaSquareMeters);
            world::accumulate(chunkFluidSum, drainedFluid * cellAreaSquareMeters);
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                world::accumulate(chunkSoluteSums[speciesIndex], drainedSolute[speciesIndex] * cellAreaSquareMeters);
            }
        }
        chunkDrainedFluxes[chunkIndex].weatheredExportSolidMassKilograms = world::combined(chunkSolidSum);
        chunkDrainedFluxes[chunkIndex].seepageOutflowCarrierFluidMassKilograms = world::combined(chunkFluidSum);
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            chunkDrainedFluxes[chunkIndex].seepageOutflowSoluteMassKilograms[speciesIndex] =
                world::combined(chunkSoluteSums[speciesIndex]);
        }
    });

    StratifiedVolumeBoundaryFluxes totalDrainedFluxes{};
    detail::reduceColumnBoundaryFluxes(chunkDrainedFluxes, totalDrainedFluxes);
    if (drainedFluxesOut != nullptr) {
        *drainedFluxesOut = totalDrainedFluxes;
    }

    StratifiedMatterVolume volume{};
    volume.columnCountEast = columnCountEast;
    volume.columnCountNorth = columnCountNorth;
    volume.columnSpacingMeters = safeSpacingMeters;
    volume.originEastMeters = originEastMeters;
    volume.originNorthMeters = originNorthMeters;
    volume.basalElevationMeters = basalElevationMeters;
    volume.cumulativeBoundaryFluxes = totalDrainedFluxes;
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
    span.constituentSolidMassFractions = makePureConstituentMassFractions(materialPropertyRowIndex);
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

StratifiedColumnSpan makeStratifiedColumnSpanFromMixture(
    double bottomElevationMeters, double topElevationMeters,
    const std::array<double, solidConstituentEndMemberCount>& constituentSolidMassKilogramsPerSquareMeter,
    double initialCementationFraction, double initialBrittleDamageFraction, double temperatureKelvin,
    std::uint32_t carrierFluidPropertyRowIndex, double carrierFluidMassKilogramsPerSquareMeter,
    const std::array<double, maximumReactiveSoluteSpeciesCount>& dissolvedSoluteMassKilogramsPerSquareMeter,
    double fracturePermeabilityScale, double reactiveSurfaceAreaScale,
    const StratifiedContinuumMaterialCatalog& catalog) noexcept {
    StratifiedColumnSpan span{};
    const double thicknessMeters = std::max(topElevationMeters - bottomElevationMeters, minimumSpanThicknessMeters);
    double totalSolidMass = 0.0;
    for (const double mass : constituentSolidMassKilogramsPerSquareMeter) {
        totalSolidMass += (std::isfinite(mass) && mass > 0.0) ? mass : 0.0;
    }
    std::uint32_t dominantRowIndex = 0U;
    span.constituentSolidMassFractions =
        normalizeConstituentMassFractions(constituentSolidMassKilogramsPerSquareMeter, 0U, dominantRowIndex);
    span.materialPropertyRowIndex = dominantRowIndex;
    const SolidMatrixPropertyRow solidRow = evaluateEffectiveSolidMatrixRow(span, catalog);

    span.bottomElevationMeters = bottomElevationMeters;
    span.topElevationMeters = bottomElevationMeters + thicknessMeters;
    span.carrierFluidPropertyRowIndex = carrierFluidPropertyRowIndex;
    span.effectiveSolidGrainDensityKilogramsPerCubicMeter =
        static_cast<float>(solidRow.solidGrainDensityKilogramsPerCubicMeter);
    span.solidMassKilogramsPerSquareMeter = totalSolidMass;
    span.cementationFraction = static_cast<float>(std::clamp(initialCementationFraction, 0.0, 1.0));
    span.brittleDamageFraction = static_cast<float>(std::clamp(initialBrittleDamageFraction, 0.0, 1.0));
    span.temperatureKelvin = static_cast<float>(std::max(temperatureKelvin, minimumTemperatureKelvin));
    span.fracturePermeabilityScale = static_cast<float>(std::max(1.0, fracturePermeabilityScale));
    span.reactiveSurfaceAreaScale = static_cast<float>(std::max(1.0, reactiveSurfaceAreaScale));
    span.poreFluid.carrierFluidMassKilogramsPerSquareMeter =
        (std::isfinite(carrierFluidMassKilogramsPerSquareMeter) && carrierFluidMassKilogramsPerSquareMeter > 0.0)
            ? carrierFluidMassKilogramsPerSquareMeter
            : 0.0;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        const double soluteMass = dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex];
        span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] =
            (std::isfinite(soluteMass) && soluteMass > 0.0) ? soluteMass : 0.0;
    }
    synchronizeSpanDerivedState(span, catalog);
    return span;
}

void synchronizeSpanDerivedState(StratifiedColumnSpan& span,
                                 const StratifiedContinuumMaterialCatalog& catalog) noexcept {
    SolidMatrixPropertyRow blendedSolidScratch{};
    const SolidMatrixPropertyRow& solidRow = resolveEffectiveSolidMatrixRow(span, catalog, blendedSolidScratch);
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
    span.porosityFraction = static_cast<float>(clampedPorosity);
    span.cementationFraction = static_cast<float>(clampedCementation);
    span.brittleDamageFraction = static_cast<float>(clampedDamage);
    span.temperatureKelvin =
        static_cast<float>(std::max(static_cast<double>(span.temperatureKelvin), minimumTemperatureKelvin));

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
    core::WorkQueue* workQueue, StratifiedVolumeBoundaryFluxes* drainedFluxesOut) {
    perColumnSpans.resize(static_cast<std::size_t>(columnCountEast) * static_cast<std::size_t>(columnCountNorth));
    return buildStratifiedVolumeFromContainer(columnCountEast, columnCountNorth, columnSpacingMeters, originEastMeters,
                                              originNorthMeters, basalElevationMeters, perColumnSpans, catalog,
                                              workQueue, drainedFluxesOut);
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
    return (endOffset <= volume.spans.size() && beginOffset <= endOffset)
               ? std::span<const StratifiedColumnSpan>(volume.spans.data() + beginOffset, endOffset - beginOffset)
               : std::span<const StratifiedColumnSpan>{};
}

} // namespace derivean::engine::stratifiedContinuum
