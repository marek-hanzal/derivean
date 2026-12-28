#pragma once

#include "brittle-discontinuity/fn/EvaluateJointCleavageTensor.hpp"
#include "stratified-continuum/fn/BuildDefaultStratifiedCatalog.hpp"
#include "stratified-continuum/schema/StratifiedCompilationColumnInput.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::stratifiedContinuum::detail {

[[nodiscard]] inline std::uint32_t selectPrimarySolidRowIndex(const StratifiedCompilationColumnInput& input) noexcept {
    const double solubleShare = input.constituentMassFractions[4U] + input.constituentMassFractions[5U];
    const double coarseClasticShare = input.constituentMassFractions[2U];
    const double fineClasticShare = input.constituentMassFractions[3U];
    const double ironShare = input.constituentMassFractions[6U];
    if (solubleShare > 0.35) {
        return solubleCrystallineSolidRowIndex;
    }
    if (ironShare > 0.14 && input.cementationFraction > 0.55) {
        return ferruginousCementedCapSolidRowIndex;
    }
    if (fineClasticShare > 0.40 && fineClasticShare > coarseClasticShare) {
        return lowPermeabilitySealSolidRowIndex;
    }
    if (coarseClasticShare > 0.22) {
        return permeableGranularSolidRowIndex;
    }
    return fracturedCrystallineSolidRowIndex;
}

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
    output.hasActiveOutcropSeepage = corner00.hasActiveOutcropSeepage || corner10.hasActiveOutcropSeepage ||
                                     corner01.hasActiveOutcropSeepage || corner11.hasActiveOutcropSeepage;
    output.submergedUnderStandingLiquid =
        corner00.submergedUnderStandingLiquid && corner10.submergedUnderStandingLiquid &&
        corner01.submergedUnderStandingLiquid && corner11.submergedUnderStandingLiquid;
    output.moltenSurfaceActive = corner00.moltenSurfaceActive || corner10.moltenSurfaceActive ||
                                 corner01.moltenSurfaceActive || corner11.moltenSurfaceActive;
    output.mesoscaleApplied = corner00.mesoscaleApplied || corner10.mesoscaleApplied || corner01.mesoscaleApplied ||
                              corner11.mesoscaleApplied;
    return output;
}

[[nodiscard]] inline double evaluateJointCorridorProximity(const glm::dvec3& planetFixedPositionMeters,
                                                           const StratifiedCompilationColumnInput& input,
                                                           double bedThicknessMeters) noexcept {
    const brittleDiscontinuity::JointCleavageTensor jointTensor = brittleDiscontinuity::evaluateJointCleavageTensor(
        bedThicknessMeters, input.competenceFraction, input.brittleDamageFraction, 0.70, input.beddingNormalUnit,
        input.strikeUnit, input.signedHorizontalConvergencePerSecond, 0.0);
    const double primaryPeriod = std::max(jointTensor.primaryJointSpacingMeters, 1.5);
    const double secondaryPeriod = std::max(jointTensor.secondaryJointSpacingMeters, 2.0);
    const double primaryPhase = std::abs(std::sin(
        std::numbers::pi * glm::dot(planetFixedPositionMeters, jointTensor.primaryJointNormalUnit) / primaryPeriod));
    const double secondaryPhase =
        std::abs(std::sin(std::numbers::pi * glm::dot(planetFixedPositionMeters, jointTensor.secondaryJointNormalUnit) /
                          secondaryPeriod));
    const double primaryCleft = std::clamp(1.0 - primaryPhase / 0.28, 0.0, 1.0);
    const double secondaryCleft = std::clamp(1.0 - secondaryPhase / 0.24, 0.0, 1.0);
    return std::max(primaryCleft, 0.85 * secondaryCleft);
}

} // namespace derivean::engine::stratifiedContinuum::detail
