#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::engine::stratifiedContinuum {

namespace {

void mergeSpanIntoTarget(StratifiedColumnSpan& target, const StratifiedColumnSpan& source,
                         const StratifiedContinuumMaterialCatalog& catalog, double& drainedFluidPerAreaInOut,
                         std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSolutePerAreaInOut) noexcept {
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
    const double minimumRequiredThickness =
        combinedSolidVolume / std::max(1.0 - minimumPhysicalPorosityFraction, 1.0e-3);
    if (target.topElevationMeters - target.bottomElevationMeters < minimumRequiredThickness) {
        target.topElevationMeters = target.bottomElevationMeters + minimumRequiredThickness;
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
    const double mergedThickness =
        std::max(target.topElevationMeters - target.bottomElevationMeters, minimumSpanThicknessMeters);
    synchronizeSpanDerivedState(target, catalog);
    detail::expelExcessFluidFromReducedPoreSpace(target, catalog, mergedThickness, drainedFluidPerAreaInOut,
                                                 drainedSolutePerAreaInOut);
    synchronizeSpanDerivedState(target, catalog);
}

} // namespace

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
                mergeSpanIntoTarget(cleanedSpans.back(), span, catalog,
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
        if (!cleanedSpans.empty()) {
            StratifiedColumnSpan& previousSpan = cleanedSpans.back();
            const bool touchesPrevious =
                span.bottomElevationMeters <= previousSpan.topElevationMeters + verticalContactToleranceMeters;
            if (touchesPrevious &&
                (thicknessMeters < sliverMergeThicknessMeters ||
                 (previousSpan.topElevationMeters - previousSpan.bottomElevationMeters) < sliverMergeThicknessMeters)) {
                mergeSpanIntoTarget(previousSpan, span, catalog,
                                    drainedCarrierFluidMassPerAreaKilogramsPerSquareMeterInOut,
                                    drainedSoluteMassPerAreaKilogramsPerSquareMeterInOut);
                continue;
            }
            if (span.bottomElevationMeters < previousSpan.topElevationMeters) {
                span.bottomElevationMeters = previousSpan.topElevationMeters;
                if (span.topElevationMeters <= span.bottomElevationMeters + minimumSpanThicknessMeters) {
                    mergeSpanIntoTarget(previousSpan, span, catalog,
                                        drainedCarrierFluidMassPerAreaKilogramsPerSquareMeterInOut,
                                        drainedSoluteMassPerAreaKilogramsPerSquareMeterInOut);
                    continue;
                }
                const double shrunkThickness = span.topElevationMeters - span.bottomElevationMeters;
                synchronizeSpanDerivedState(span, catalog);
                detail::expelExcessFluidFromReducedPoreSpace(span, catalog, shrunkThickness,
                                                             drainedCarrierFluidMassPerAreaKilogramsPerSquareMeterInOut,
                                                             drainedSoluteMassPerAreaKilogramsPerSquareMeterInOut);
            }
        }
        synchronizeSpanDerivedState(span, catalog);
        cleanedSpans.push_back(span);
    }
    columnSpans = std::move(cleanedSpans);
}

} // namespace derivean::engine::stratifiedContinuum
