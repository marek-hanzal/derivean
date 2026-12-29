#pragma once

#include "brittle-discontinuity/fn/EvaluateJointCleavageTensor.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/schema/StratifiedCompilationColumnInput.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::stratifiedContinuum::detail {

struct PendingClippedSliverMass {
    bool active = false;
    double bottomElevationMeters = 0.0;
    double topElevationMeters = 0.0;
    std::array<double, solidConstituentEndMemberCount> constituentSolidMasses{};
    double fluidMass = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> soluteMasses{};
};

[[nodiscard]] inline StratifiedCompilationColumnInput interpolateCompilationColumnInput(
    const std::vector<StratifiedCompilationColumnInput>& anchors, std::uint32_t anchorCountEast,
    std::uint32_t anchorCountNorth, double continuousAnchorEast, double continuousAnchorNorth) noexcept {
    const auto eastZero = std::min<std::uint32_t>(
        static_cast<std::uint32_t>(std::floor(std::max(0.0, continuousAnchorEast))), anchorCountEast - 2U);
    const auto northZero = std::min<std::uint32_t>(
        static_cast<std::uint32_t>(std::floor(std::max(0.0, continuousAnchorNorth))), anchorCountNorth - 2U);
    const double fractionEast = std::clamp(continuousAnchorEast - static_cast<double>(eastZero), 0.0, 1.0);
    const double fractionNorth = std::clamp(continuousAnchorNorth - static_cast<double>(northZero), 0.0, 1.0);
    const double weightZeroZero = (1.0 - fractionEast) * (1.0 - fractionNorth);
    const double weightOneZero = fractionEast * (1.0 - fractionNorth);
    const double weightZeroOne = (1.0 - fractionEast) * fractionNorth;
    const double weightOneOne = fractionEast * fractionNorth;
    const auto& corner00 = anchors[static_cast<std::size_t>(northZero) * anchorCountEast + eastZero];
    const auto& corner10 = anchors[static_cast<std::size_t>(northZero) * anchorCountEast + eastZero + 1U];
    const auto& corner01 = anchors[static_cast<std::size_t>(northZero + 1U) * anchorCountEast + eastZero];
    const auto& corner11 = anchors[static_cast<std::size_t>(northZero + 1U) * anchorCountEast + eastZero + 1U];
    const auto blend = [&](double value00, double value10, double value01, double value11) noexcept {
        return weightZeroZero * value00 + weightOneZero * value10 + weightZeroOne * value01 + weightOneOne * value11;
    };
    StratifiedCompilationColumnInput output = corner00;
    output.surfaceElevationMeters = blend(corner00.surfaceElevationMeters, corner10.surfaceElevationMeters,
                                          corner01.surfaceElevationMeters, corner11.surfaceElevationMeters);
    output.macroSlopeMagnitude = blend(corner00.macroSlopeMagnitude, corner10.macroSlopeMagnitude,
                                       corner01.macroSlopeMagnitude, corner11.macroSlopeMagnitude);
    output.temperatureKelvin = blend(corner00.temperatureKelvin, corner10.temperatureKelvin, corner01.temperatureKelvin,
                                     corner11.temperatureKelvin);
    for (std::size_t index = 0U; index < output.constituentMassFractions.size(); ++index) {
        output.constituentMassFractions[index] =
            blend(corner00.constituentMassFractions[index], corner10.constituentMassFractions[index],
                  corner01.constituentMassFractions[index], corner11.constituentMassFractions[index]);
    }
    output.porosityFraction = blend(corner00.porosityFraction, corner10.porosityFraction, corner01.porosityFraction,
                                    corner11.porosityFraction);
    output.cementationFraction = blend(corner00.cementationFraction, corner10.cementationFraction,
                                       corner01.cementationFraction, corner11.cementationFraction);
    output.brittleDamageFraction = blend(corner00.brittleDamageFraction, corner10.brittleDamageFraction,
                                         corner01.brittleDamageFraction, corner11.brittleDamageFraction);
    output.competenceFraction = blend(corner00.competenceFraction, corner10.competenceFraction,
                                      corner01.competenceFraction, corner11.competenceFraction);
    output.regolithCoverThicknessMeters =
        blend(corner00.regolithCoverThicknessMeters, corner10.regolithCoverThicknessMeters,
              corner01.regolithCoverThicknessMeters, corner11.regolithCoverThicknessMeters);
    output.subsurfaceFluidTableHeadMeters =
        blend(corner00.subsurfaceFluidTableHeadMeters, corner10.subsurfaceFluidTableHeadMeters,
              corner01.subsurfaceFluidTableHeadMeters, corner11.subsurfaceFluidTableHeadMeters);
    output.subsurfaceSaturatedThicknessMeters =
        blend(corner00.subsurfaceSaturatedThicknessMeters, corner10.subsurfaceSaturatedThicknessMeters,
              corner01.subsurfaceSaturatedThicknessMeters, corner11.subsurfaceSaturatedThicknessMeters);
    output.seepageDischargeCubicMetersPerSecond =
        blend(corner00.seepageDischargeCubicMetersPerSecond, corner10.seepageDischargeCubicMetersPerSecond,
              corner01.seepageDischargeCubicMetersPerSecond, corner11.seepageDischargeCubicMetersPerSecond);
    output.seepageWetnessFraction = blend(corner00.seepageWetnessFraction, corner10.seepageWetnessFraction,
                                          corner01.seepageWetnessFraction, corner11.seepageWetnessFraction);
    output.signedHorizontalConvergencePerSecond =
        blend(corner00.signedHorizontalConvergencePerSecond, corner10.signedHorizontalConvergencePerSecond,
              corner01.signedHorizontalConvergencePerSecond, corner11.signedHorizontalConvergencePerSecond);
    output.hasActiveOutcropSeepage = corner00.hasActiveOutcropSeepage || corner10.hasActiveOutcropSeepage ||
                                     corner01.hasActiveOutcropSeepage || corner11.hasActiveOutcropSeepage;
    output.submergedUnderStandingLiquid =
        corner00.submergedUnderStandingLiquid && corner10.submergedUnderStandingLiquid &&
        corner01.submergedUnderStandingLiquid && corner11.submergedUnderStandingLiquid;
    output.moltenSurfaceActive = corner00.moltenSurfaceActive || corner10.moltenSurfaceActive ||
                                 corner01.moltenSurfaceActive || corner11.moltenSurfaceActive;
    output.mesoscaleApplied = corner00.mesoscaleApplied || corner10.mesoscaleApplied || corner01.mesoscaleApplied ||
                              corner11.mesoscaleApplied;
    output.horizonCount = 0U;
    output.hasAuthoritativeHorizonStack = false;
    return output;
}

// Smooth, continuous C^0 raised-cosine joint-corridor susceptibility in [0, 1] evaluated directly from the
// Ladeira & Price (1981) JointCleavageTensor. Modulates fracture damage, fracture hydraulic permeability, and
// reactive specific surface area without creating any initial voids or discrete thresholds.
[[nodiscard]] inline double evaluateContinuousJointSusceptibility(const glm::dvec3& planetFixedPositionMeters,
                                                                  const StratifiedCompilationColumnInput& input,
                                                                  double bedThicknessMeters, double competenceFraction,
                                                                  double brittleDamageFraction,
                                                                  double fabricCoherenceFraction) noexcept {
    const brittleDiscontinuity::JointCleavageTensor jointTensor = brittleDiscontinuity::evaluateJointCleavageTensor(
        std::max(bedThicknessMeters, 0.25), std::clamp(competenceFraction, 0.05, 1.0),
        std::clamp(brittleDamageFraction, 0.0, 1.0), std::clamp(fabricCoherenceFraction, 0.0, 1.0),
        input.beddingNormalUnit, input.strikeUnit, input.signedHorizontalConvergencePerSecond, 0.0);
    const double primaryPeriod = std::max(jointTensor.primaryJointSpacingMeters, 1.5);
    const double secondaryPeriod = std::max(jointTensor.secondaryJointSpacingMeters, 2.0);
    const double primaryCosine =
        0.5 * (1.0 + std::cos(2.0 * std::numbers::pi *
                              glm::dot(planetFixedPositionMeters, jointTensor.primaryJointNormalUnit) / primaryPeriod));
    const double secondaryCosine =
        0.5 *
        (1.0 + std::cos(2.0 * std::numbers::pi *
                        glm::dot(planetFixedPositionMeters, jointTensor.secondaryJointNormalUnit) / secondaryPeriod));
    const double primaryPeak = primaryCosine * primaryCosine * primaryCosine * primaryCosine;
    const double secondaryPeak = secondaryCosine * secondaryCosine * secondaryCosine * secondaryCosine;
    return std::clamp(std::max(primaryPeak, 0.85 * secondaryPeak), 0.0, 1.0);
}

inline void foldMassIntoSpanBounds(StratifiedColumnSpan& targetSpan, double newBottomElevationMeters,
                                   double newTopElevationMeters,
                                   const std::array<double, solidConstituentEndMemberCount>& addedSolidMasses,
                                   double addedFluidMass,
                                   const std::array<double, maximumReactiveSoluteSpeciesCount>& addedSoluteMasses,
                                   const StratifiedContinuumMaterialCatalog& catalog) noexcept {
    const double existingSolidMass = std::max(0.0, targetSpan.solidMassKilogramsPerSquareMeter);
    std::array<double, solidConstituentEndMemberCount> combinedSolid{};
    double totalSolidMass = 0.0;
    for (std::size_t index = 0U; index < solidConstituentEndMemberCount; ++index) {
        combinedSolid[index] = existingSolidMass * targetSpan.constituentSolidMassFractions[index] +
                               std::max(0.0, addedSolidMasses[index]);
        totalSolidMass += combinedSolid[index];
    }
    std::uint32_t dominantRowIndex = targetSpan.materialPropertyRowIndex;
    targetSpan.constituentSolidMassFractions =
        normalizeConstituentMassFractions(combinedSolid, targetSpan.materialPropertyRowIndex, dominantRowIndex);
    targetSpan.materialPropertyRowIndex = dominantRowIndex;
    const SolidMatrixPropertyRow blendedRow = evaluateEffectiveSolidMatrixRow(targetSpan, catalog);
    targetSpan.bottomElevationMeters = newBottomElevationMeters;
    targetSpan.topElevationMeters = newTopElevationMeters;
    targetSpan.solidMassKilogramsPerSquareMeter = totalSolidMass;
    targetSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter =
        static_cast<float>(blendedRow.solidGrainDensityKilogramsPerCubicMeter);
    targetSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter += std::max(0.0, addedFluidMass);
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        targetSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] +=
            std::max(0.0, addedSoluteMasses[speciesIndex]);
    }
    synchronizeSpanDerivedState(targetSpan, catalog);
}

inline void emitContinuousMixtureSpan(
    double bottomElevationMeters, double topElevationMeters,
    const std::array<double, solidConstituentEndMemberCount>& constituentSolidMasses, double cementationFraction,
    double baseBrittleDamageFraction, double fabricCoherenceFraction, double temperatureKelvin,
    double fluidMassKilogramsPerSquareMeter,
    const std::array<double, maximumReactiveSoluteSpeciesCount>& soluteMassesKilogramsPerSquareMeter,
    const glm::dvec3& planetFixedPositionMeters, const StratifiedCompilationColumnInput& input,
    double fullBedThicknessMeters, const StratifiedContinuumMaterialCatalog& catalog,
    PendingClippedSliverMass& pendingBasalSliverInOut, StratifiedColumnSpanBucket& columnBucketOut) {
    const double thicknessMeters = topElevationMeters - bottomElevationMeters;
    if (!(thicknessMeters > 0.0)) {
        return;
    }
    if (thicknessMeters <= sliverMergeThicknessMeters) {
        if (!columnBucketOut.empty()) {
            foldMassIntoSpanBounds(columnBucketOut.back(), columnBucketOut.back().bottomElevationMeters,
                                   topElevationMeters, constituentSolidMasses, fluidMassKilogramsPerSquareMeter,
                                   soluteMassesKilogramsPerSquareMeter, catalog);
            return;
        }
        if (!pendingBasalSliverInOut.active) {
            pendingBasalSliverInOut.active = true;
            pendingBasalSliverInOut.bottomElevationMeters = bottomElevationMeters;
        }
        pendingBasalSliverInOut.topElevationMeters = topElevationMeters;
        for (std::size_t index = 0U; index < solidConstituentEndMemberCount; ++index) {
            pendingBasalSliverInOut.constituentSolidMasses[index] += std::max(0.0, constituentSolidMasses[index]);
        }
        pendingBasalSliverInOut.fluidMass += std::max(0.0, fluidMassKilogramsPerSquareMeter);
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            pendingBasalSliverInOut.soluteMasses[speciesIndex] +=
                std::max(0.0, soluteMassesKilogramsPerSquareMeter[speciesIndex]);
        }
        return;
    }

    const double clampedBaseDamage = std::clamp(baseBrittleDamageFraction, 0.0, 1.0);
    const double jointSusceptibility =
        evaluateContinuousJointSusceptibility(planetFixedPositionMeters, input, fullBedThicknessMeters,
                                              input.competenceFraction, clampedBaseDamage, fabricCoherenceFraction);
    const double modulatedDamage =
        std::clamp(clampedBaseDamage + 0.25 * jointSusceptibility * (0.20 + 0.80 * clampedBaseDamage), 0.0, 1.0);
    const double fracturePermeabilityScale = 1.0 + 3.0 * jointSusceptibility * (0.10 + 0.90 * modulatedDamage);
    const double reactiveSurfaceAreaScale = 1.0 + 2.0 * jointSusceptibility * (0.10 + 0.90 * modulatedDamage);
    StratifiedColumnSpan span = makeStratifiedColumnSpanFromMixture(
        bottomElevationMeters, topElevationMeters, constituentSolidMasses, cementationFraction, modulatedDamage,
        temperatureKelvin, aqueousCarrierFluidRowIndex, fluidMassKilogramsPerSquareMeter,
        soluteMassesKilogramsPerSquareMeter, fracturePermeabilityScale, reactiveSurfaceAreaScale, catalog);
    if (pendingBasalSliverInOut.active) {
        foldMassIntoSpanBounds(span, pendingBasalSliverInOut.bottomElevationMeters, topElevationMeters,
                               pendingBasalSliverInOut.constituentSolidMasses, pendingBasalSliverInOut.fluidMass,
                               pendingBasalSliverInOut.soluteMasses, catalog);
        pendingBasalSliverInOut = PendingClippedSliverMass{};
    }
    columnBucketOut.push_back(span);
}

} // namespace derivean::engine::stratifiedContinuum::detail
