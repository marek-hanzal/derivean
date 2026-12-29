#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/InternalSlopeInstabilityRoutingHelpers.hpp"
#include "stratified-daytime-coupling/fn/PorePressureSlopeInstability.hpp"
#include "stratified-daytime-coupling/schema/SlopeInstabilityParameters.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

struct ColumnSlopeInstabilityResult {
    double minimumFactorOfSafety = std::numeric_limits<double>::infinity();
    std::pair<std::uint32_t, std::uint32_t> failingLocalRange{0U, 0U};
    LandslideRoutedParcel parcel{};
};

[[nodiscard]] inline ColumnSlopeInstabilityResult evaluateColumnSlopeInstability(
    std::size_t columnIndex, const stratifiedContinuum::StratifiedMatterVolume& volume,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
    const SlopeInstabilityParameters& parameters, const CoseismicLoadingForcing* coseismicForcing, bool hasSeismic,
    double rawSeismicHorizontal, double rawSeismicVertical, double gravity) noexcept {
    using namespace stratifiedContinuum;
    ColumnSlopeInstabilityResult result{};
    const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
    const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
    const std::size_t localCount = endOffset - beginOffset;
    if (localCount < 2U) {
        return result;
    }

    const auto eastIndex = static_cast<std::uint32_t>(columnIndex % volume.columnCountEast);
    const auto northIndex = static_cast<std::uint32_t>(columnIndex / volume.columnCountEast);
    const double attenuation =
        hasSeismic ? computeCoseismicSpatialAttenuation(volume, eastIndex, northIndex, *coseismicForcing) : 0.0;
    const double seismicHorizontal = rawSeismicHorizontal * attenuation;
    const double seismicVertical = rawSeismicVertical * attenuation;

    std::size_t failingLocalStart = localCount;
    std::size_t failingLocalEnd = localCount;
    double failingStackTopMeters = volume.basalElevationMeters;
    double failingRunoutFriction = 0.35;
    for (std::size_t localIndex = 1U; localIndex < localCount; ++localIndex) {
        const StratifiedColumnSpan& basalSpan = volume.spans[beginOffset + localIndex];
        const StratifiedColumnSpan& underlyingSpan = volume.spans[beginOffset + localIndex - 1U];
        if (basalSpan.bottomElevationMeters > underlyingSpan.topElevationMeters + verticalContactToleranceMeters) {
            continue;
        }
        std::size_t stackEndLocal = localIndex + 1U;
        double stackArealMass =
            stratifiedContinuum::detail::computeSpanTotalArealMassKilogramsPerSquareMeter(basalSpan);
        while (stackEndLocal < localCount &&
               volume.spans[beginOffset + stackEndLocal].bottomElevationMeters <=
                   volume.spans[beginOffset + stackEndLocal - 1U].topElevationMeters + verticalContactToleranceMeters) {
            stackArealMass += stratifiedContinuum::detail::computeSpanTotalArealMassKilogramsPerSquareMeter(
                volume.spans[beginOffset + stackEndLocal]);
            ++stackEndLocal;
        }
        const double stackTopMeters = volume.spans[beginOffset + stackEndLocal - 1U].topElevationMeters;
        const double slopeTangent =
            computeBasalSlipSlopeTangent(volume, columnIndex, underlyingSpan.materialPropertyRowIndex,
                                         basalSpan.bottomElevationMeters, stackTopMeters);
        if (slopeTangent < parameters.minimumSlipDipTangent) {
            continue;
        }
        const double slopeAngleRadians = std::atan(slopeTangent);
        const double verticalThickness =
            std::max(stackTopMeters - basalSpan.bottomElevationMeters, minimumSpanThicknessMeters);
        const double bulkDensity = stackArealMass / verticalThickness;
        const auto solidRow = evaluateEffectiveSolidMatrixRow(basalSpan, catalog);
        const auto& fluidRow = resolveCarrierFluidRow(catalog, basalSpan.carrierFluidPropertyRowIndex);
        const double basalDamage = static_cast<double>(basalSpan.brittleDamageFraction);
        const double basalSaturation = static_cast<double>(basalSpan.poreFluid.saturationFraction);
        const double effectiveCohesionPascals =
            std::clamp(static_cast<double>(basalSpan.cementationFraction), 0.0, 1.0) *
            (1.0 - std::clamp(basalDamage, 0.0, 1.0)) * std::max(0.0, solidRow.cementedTensileStrengthMegapascals) *
            std::max(0.1, solidRow.shearToTensileStrengthRatio) * pascalsPerMegapascal *
            std::max(0.0, parameters.beddingCohesionCouplingFactor);
        const double frictionTangent = computeDataDrivenInternalFrictionTangent(
            solidRow, basalDamage, parameters.internalFrictionAngleOverrideRadians);
        const double factorOfSafety = computeIversonSlopeFactorOfSafety(
            effectiveCohesionPascals, bulkDensity, fluidRow.fluidDensityKilogramsPerCubicMeter, basalSaturation,
            gravity, verticalThickness * std::cos(slopeAngleRadians), slopeAngleRadians, frictionTangent,
            seismicVertical * std::cos(slopeAngleRadians) + seismicHorizontal * std::sin(slopeAngleRadians),
            seismicHorizontal * std::cos(slopeAngleRadians));
        result.minimumFactorOfSafety = std::min(result.minimumFactorOfSafety, factorOfSafety);
        if (factorOfSafety < 1.0) {
            failingLocalStart = localIndex;
            failingLocalEnd = stackEndLocal;
            failingStackTopMeters = stackTopMeters;
            const double buoyancyRelief = std::clamp(
                0.85 * basalSaturation * (fluidRow.fluidDensityKilogramsPerCubicMeter / std::max(bulkDensity, 1.0)),
                0.0, 0.85);
            failingRunoutFriction =
                std::max(0.08, kineticRunoutFrictionRatio * (1.0 - buoyancyRelief) * frictionTangent);
            break;
        }
    }
    if (failingLocalStart >= localCount) {
        return result;
    }
    result.parcel.active = true;
    for (std::size_t localIndex = failingLocalStart; localIndex < failingLocalEnd; ++localIndex) {
        const StratifiedColumnSpan& detachedSpan = volume.spans[beginOffset + localIndex];
        accumulateMultiFluidDetachedMatter(result.parcel.deposit, detachedSpan,
                                           detachedSpan.solidMassKilogramsPerSquareMeter,
                                           detachedSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter,
                                           detachedSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter);
    }
    result.failingLocalRange = {static_cast<std::uint32_t>(failingLocalStart),
                                static_cast<std::uint32_t>(failingLocalEnd)};
    routeDetachedParcelDownslope(columnIndex, failingStackTopMeters, volume, failingRunoutFriction,
                                 parameters.maximumRunoutSteps, result.parcel);
    return result;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
