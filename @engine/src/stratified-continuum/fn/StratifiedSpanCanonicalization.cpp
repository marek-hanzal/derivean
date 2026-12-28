#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>

namespace derivean::engine::stratifiedContinuum {

namespace {

void mergeSpanIntoTarget(StratifiedColumnSpan& target, const StratifiedColumnSpan& source,
                         double maximumAllowedTopElevationMeters, const StratifiedContinuumMaterialCatalog& catalog,
                         double& drainedSolidPerAreaInOut, double& drainedFluidPerAreaInOut,
                         std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSolutePerAreaInOut) noexcept {
    const double targetSolidMass = target.solidMassKilogramsPerSquareMeter;
    const double sourceSolidMass = source.solidMassKilogramsPerSquareMeter;
    const double targetSolidVolume =
        targetSolidMass / std::max(static_cast<double>(target.effectiveSolidGrainDensityKilogramsPerCubicMeter), 1.0);
    const double sourceSolidVolume =
        sourceSolidMass / std::max(static_cast<double>(source.effectiveSolidGrainDensityKilogramsPerCubicMeter), 1.0);

    target.bottomElevationMeters = std::min(target.bottomElevationMeters, source.bottomElevationMeters);
    const double ceilingTopMeters = std::isfinite(maximumAllowedTopElevationMeters)
                                        ? std::max(target.topElevationMeters, maximumAllowedTopElevationMeters)
                                        : std::numeric_limits<double>::infinity();
    const double mergedTopMeters =
        std::min(std::max(target.topElevationMeters, source.topElevationMeters), ceilingTopMeters);
    const std::uint32_t candidateMaterialRowIndex =
        sourceSolidMass > targetSolidMass ? source.materialPropertyRowIndex : target.materialPropertyRowIndex;
    const SolidMatrixPropertyRow& candidateSolidRow = resolveSolidMaterialRow(catalog, candidateMaterialRowIndex);
    const double candidateMinimumPorosity =
        std::max(candidateSolidRow.minimumPorosityFraction, minimumPhysicalPorosityFraction);
    const double minimumRequiredThickness =
        (targetSolidVolume + sourceSolidVolume) / std::max(1.0 - candidateMinimumPorosity, 1.0e-3);
    const double desiredTopMeters = std::max(mergedTopMeters, target.bottomElevationMeters + minimumRequiredThickness);
    target.topElevationMeters = std::min(desiredTopMeters, ceilingTopMeters);

    const double finalThicknessMeters =
        std::max(target.topElevationMeters - target.bottomElevationMeters, minimumSpanThicknessMeters);
    const auto computeAcceptedFractionForRow = [&](std::uint32_t materialRowIndex) noexcept {
        const SolidMatrixPropertyRow& solidRow = resolveSolidMaterialRow(catalog, materialRowIndex);
        const double minimumPorosity = std::max(solidRow.minimumPorosityFraction, minimumPhysicalPorosityFraction);
        const double maximumSolidVolume = finalThicknessMeters * (1.0 - minimumPorosity);
        return sourceSolidVolume > 0.0
                   ? std::clamp((maximumSolidVolume - targetSolidVolume) / sourceSolidVolume, 0.0, 1.0)
                   : 1.0;
    };
    double acceptedFraction = computeAcceptedFractionForRow(target.materialPropertyRowIndex);
    std::uint32_t winningMaterialRowIndex = target.materialPropertyRowIndex;
    if (sourceSolidMass > targetSolidMass) {
        const double sourceRowAcceptedFraction = computeAcceptedFractionForRow(source.materialPropertyRowIndex);
        if (sourceSolidMass * sourceRowAcceptedFraction > targetSolidMass) {
            acceptedFraction = sourceRowAcceptedFraction;
            winningMaterialRowIndex = source.materialPropertyRowIndex;
        }
    }

    const double rejectedFraction = 1.0 - acceptedFraction;
    if (rejectedFraction > 0.0) {
        drainedSolidPerAreaInOut += std::max(0.0, sourceSolidMass) * rejectedFraction;
        drainedFluidPerAreaInOut +=
            std::max(0.0, source.poreFluid.carrierFluidMassKilogramsPerSquareMeter) * rejectedFraction;
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            drainedSolutePerAreaInOut[speciesIndex] +=
                std::max(0.0, source.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex]) *
                rejectedFraction;
        }
    }

    const double acceptedSourceSolidMass = sourceSolidMass * acceptedFraction;
    const double acceptedSourceSolidVolume = sourceSolidVolume * acceptedFraction;
    const double combinedSolidMass = targetSolidMass + acceptedSourceSolidMass;
    const double combinedSolidVolume = targetSolidVolume + acceptedSourceSolidVolume;
    const double sourceWeight = combinedSolidMass > 0.0 ? (acceptedSourceSolidMass / combinedSolidMass) : 0.0;
    const double targetWeight = 1.0 - sourceWeight;

    target.materialPropertyRowIndex = winningMaterialRowIndex;
    target.solidMassKilogramsPerSquareMeter = combinedSolidMass;
    if (combinedSolidVolume > 1.0e-12) {
        target.effectiveSolidGrainDensityKilogramsPerCubicMeter =
            static_cast<float>(combinedSolidMass / combinedSolidVolume);
    }
    target.cementationFraction = static_cast<float>(targetWeight * static_cast<double>(target.cementationFraction) +
                                                    sourceWeight * static_cast<double>(source.cementationFraction));
    target.brittleDamageFraction = static_cast<float>(targetWeight * static_cast<double>(target.brittleDamageFraction) +
                                                      sourceWeight * static_cast<double>(source.brittleDamageFraction));
    target.temperatureKelvin = static_cast<float>(targetWeight * static_cast<double>(target.temperatureKelvin) +
                                                  sourceWeight * static_cast<double>(source.temperatureKelvin));
    target.compressiveStressMegapascals =
        static_cast<float>(targetWeight * static_cast<double>(target.compressiveStressMegapascals) +
                           sourceWeight * static_cast<double>(source.compressiveStressMegapascals));

    std::array<double, maximumReactiveSoluteSpeciesCount> acceptedSourceSolutes{};
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        acceptedSourceSolutes[speciesIndex] =
            std::max(0.0, source.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex]) * acceptedFraction;
    }
    detail::mergeIncomingPoreFluidIntoSpan(
        target, source.carrierFluidPropertyRowIndex,
        std::max(0.0, source.poreFluid.carrierFluidMassKilogramsPerSquareMeter) * acceptedFraction,
        acceptedSourceSolutes, catalog, drainedFluidPerAreaInOut, drainedSolutePerAreaInOut);
    synchronizeSpanDerivedState(target, catalog);
    detail::expelExcessFluidFromReducedPoreSpace(target, catalog, finalThicknessMeters, drainedFluidPerAreaInOut,
                                                 drainedSolutePerAreaInOut);
    synchronizeSpanDerivedState(target, catalog);
}

template <typename ColumnSpanBuffer>
void canonicalizeColumnSpansInPlace(
    ColumnSpanBuffer& columnSpans, const StratifiedContinuumMaterialCatalog& catalog,
    double& drainedSolidMassPerAreaKilogramsPerSquareMeterInOut,
    double& drainedCarrierFluidMassPerAreaKilogramsPerSquareMeterInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSoluteMassPerAreaKilogramsPerSquareMeterInOut) {
    const std::size_t inputCount = columnSpans.size();
    if (inputCount > 1U) {
        if (inputCount <= 16U) {
            // Stable in-place insertion sort avoids heap allocation from std::stable_sort on typical 1-4 span columns.
            for (std::size_t sortIndex = 1U; sortIndex < inputCount; ++sortIndex) {
                StratifiedColumnSpan keySpan = columnSpans[sortIndex];
                std::size_t insertIndex = sortIndex;
                while (insertIndex > 0U &&
                       keySpan.bottomElevationMeters < columnSpans[insertIndex - 1U].bottomElevationMeters) {
                    columnSpans[insertIndex] = columnSpans[insertIndex - 1U];
                    --insertIndex;
                }
                if (insertIndex != sortIndex) {
                    columnSpans[insertIndex] = keySpan;
                }
            }
        } else {
            std::stable_sort(columnSpans.begin(), columnSpans.end(),
                             [](const StratifiedColumnSpan& leftSpan, const StratifiedColumnSpan& rightSpan) noexcept {
                                 return leftSpan.bottomElevationMeters < rightSpan.bottomElevationMeters;
                             });
        }
    }

    std::size_t writeCount = 0U;
    for (std::size_t spanIndex = 0U; spanIndex < inputCount; ++spanIndex) {
        StratifiedColumnSpan span = columnSpans[spanIndex];
        const double nextSpanBottomElevationMeters = (spanIndex + 1U < inputCount)
                                                         ? columnSpans[spanIndex + 1U].bottomElevationMeters
                                                         : std::numeric_limits<double>::infinity();
        const double thicknessMeters = span.topElevationMeters - span.bottomElevationMeters;
        if (thicknessMeters <= minimumSpanThicknessMeters ||
            span.solidMassKilogramsPerSquareMeter <= minimumSolidMassKilogramsPerSquareMeter) {
            if (writeCount > 0U &&
                std::abs(span.bottomElevationMeters - columnSpans[writeCount - 1U].topElevationMeters) <=
                    verticalContactToleranceMeters * 10.0) {
                mergeSpanIntoTarget(columnSpans[writeCount - 1U], span, nextSpanBottomElevationMeters, catalog,
                                    drainedSolidMassPerAreaKilogramsPerSquareMeterInOut,
                                    drainedCarrierFluidMassPerAreaKilogramsPerSquareMeterInOut,
                                    drainedSoluteMassPerAreaKilogramsPerSquareMeterInOut);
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
        if (writeCount > 0U) {
            StratifiedColumnSpan& previousSpan = columnSpans[writeCount - 1U];
            const bool touchesPrevious =
                span.bottomElevationMeters <= previousSpan.topElevationMeters + verticalContactToleranceMeters;
            if (touchesPrevious &&
                (thicknessMeters < sliverMergeThicknessMeters ||
                 (previousSpan.topElevationMeters - previousSpan.bottomElevationMeters) < sliverMergeThicknessMeters)) {
                mergeSpanIntoTarget(previousSpan, span, nextSpanBottomElevationMeters, catalog,
                                    drainedSolidMassPerAreaKilogramsPerSquareMeterInOut,
                                    drainedCarrierFluidMassPerAreaKilogramsPerSquareMeterInOut,
                                    drainedSoluteMassPerAreaKilogramsPerSquareMeterInOut);
                continue;
            }
            if (span.bottomElevationMeters < previousSpan.topElevationMeters) {
                span.bottomElevationMeters = previousSpan.topElevationMeters;
                if (span.topElevationMeters <= span.bottomElevationMeters + minimumSpanThicknessMeters) {
                    mergeSpanIntoTarget(previousSpan, span, nextSpanBottomElevationMeters, catalog,
                                        drainedSolidMassPerAreaKilogramsPerSquareMeterInOut,
                                        drainedCarrierFluidMassPerAreaKilogramsPerSquareMeterInOut,
                                        drainedSoluteMassPerAreaKilogramsPerSquareMeterInOut);
                    continue;
                }
                const double shrunkThickness = span.topElevationMeters - span.bottomElevationMeters;
                const SolidMatrixPropertyRow& spanSolidRow =
                    resolveSolidMaterialRow(catalog, span.materialPropertyRowIndex);
                const double minimumPorosity =
                    std::max(spanSolidRow.minimumPorosityFraction, minimumPhysicalPorosityFraction);
                const double maximumSolidMass =
                    shrunkThickness * (1.0 - minimumPorosity) *
                    std::max(static_cast<double>(span.effectiveSolidGrainDensityKilogramsPerCubicMeter), 1.0);
                if (span.solidMassKilogramsPerSquareMeter > maximumSolidMass) {
                    drainedSolidMassPerAreaKilogramsPerSquareMeterInOut +=
                        span.solidMassKilogramsPerSquareMeter - maximumSolidMass;
                    span.solidMassKilogramsPerSquareMeter = maximumSolidMass;
                }
                synchronizeSpanDerivedState(span, catalog);
                detail::expelExcessFluidFromReducedPoreSpace(span, catalog, shrunkThickness,
                                                             drainedCarrierFluidMassPerAreaKilogramsPerSquareMeterInOut,
                                                             drainedSoluteMassPerAreaKilogramsPerSquareMeterInOut);
            }
        }
        synchronizeSpanDerivedState(span, catalog);
        columnSpans[writeCount++] = span;
    }
    columnSpans.resize(writeCount);
}

} // namespace

void canonicalizeColumnSpans(
    std::vector<StratifiedColumnSpan>& columnSpans, const StratifiedContinuumMaterialCatalog& catalog,
    double& drainedSolidMassPerAreaKilogramsPerSquareMeterInOut,
    double& drainedCarrierFluidMassPerAreaKilogramsPerSquareMeterInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSoluteMassPerAreaKilogramsPerSquareMeterInOut) {
    canonicalizeColumnSpansInPlace(columnSpans, catalog, drainedSolidMassPerAreaKilogramsPerSquareMeterInOut,
                                   drainedCarrierFluidMassPerAreaKilogramsPerSquareMeterInOut,
                                   drainedSoluteMassPerAreaKilogramsPerSquareMeterInOut);
}

void canonicalizeColumnSpans(
    StratifiedColumnSpanBucket& columnSpans, const StratifiedContinuumMaterialCatalog& catalog,
    double& drainedSolidMassPerAreaKilogramsPerSquareMeterInOut,
    double& drainedCarrierFluidMassPerAreaKilogramsPerSquareMeterInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSoluteMassPerAreaKilogramsPerSquareMeterInOut) {
    canonicalizeColumnSpansInPlace(columnSpans, catalog, drainedSolidMassPerAreaKilogramsPerSquareMeterInOut,
                                   drainedCarrierFluidMassPerAreaKilogramsPerSquareMeterInOut,
                                   drainedSoluteMassPerAreaKilogramsPerSquareMeterInOut);
}

} // namespace derivean::engine::stratifiedContinuum
