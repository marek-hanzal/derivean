#pragma once

#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "brittle-discontinuity/schema/TectonicStrainRegimeInput.hpp"
#include "regional-landscape/fn/MesoscaleTileBlendSet.hpp"

#include <algorithm>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::regionalLandscape::detail {

[[nodiscard]] inline double interpolateBridgeBilinear(double zeroZero, double oneZero, double zeroOne, double oneOne,
                                                      double fractionU, double fractionV) noexcept {
    const double lowerEdge = zeroZero + fractionU * (oneZero - zeroZero);
    const double upperEdge = zeroOne + fractionU * (oneOne - zeroOne);
    return lowerEdge + fractionV * (upperEdge - lowerEdge);
}

// Bilinearly interpolates a continuous Lagrangian TectonicStrainRegimeInput across 4 coarse bridge corners,
// maintaining unit-sphere normalization and 180-degree nematic strike alignment across corners.
[[nodiscard]] inline brittleDiscontinuity::TectonicStrainRegimeInput interpolateBridgeRegimeBilinear(
    const brittleDiscontinuity::TectonicStrainRegimeInput& regimeZeroZero,
    const brittleDiscontinuity::TectonicStrainRegimeInput& regimeOneZero,
    const brittleDiscontinuity::TectonicStrainRegimeInput& regimeZeroOne,
    const brittleDiscontinuity::TectonicStrainRegimeInput& regimeOneOne, double fractionU, double fractionV) noexcept {
    const double weightZeroZero = (1.0 - fractionU) * (1.0 - fractionV);
    const double weightOneZero = fractionU * (1.0 - fractionV);
    const double weightZeroOne = (1.0 - fractionU) * fractionV;
    const double weightOneOne = fractionU * fractionV;

    const glm::dvec3 originBlended = weightZeroZero * regimeZeroZero.crustMaterialOriginDirection +
                                     weightOneZero * regimeOneZero.crustMaterialOriginDirection +
                                     weightZeroOne * regimeZeroOne.crustMaterialOriginDirection +
                                     weightOneOne * regimeOneOne.crustMaterialOriginDirection;
    const glm::dvec3 normalizedOrigin =
        brittleDiscontinuity::normalizeDirectionOrFallback(originBlended, regimeZeroZero.crustMaterialOriginDirection);

    const glm::dvec3 referenceStrike = regimeZeroZero.principalStrikeUnitDirection;
    const auto alignNematicStrike = [&](const glm::dvec3& strike) noexcept -> glm::dvec3 {
        return glm::dot(strike, referenceStrike) < 0.0 ? -strike : strike;
    };
    const glm::dvec3 blendedStrike = weightZeroZero * referenceStrike +
                                     weightOneZero * alignNematicStrike(regimeOneZero.principalStrikeUnitDirection) +
                                     weightZeroOne * alignNematicStrike(regimeZeroOne.principalStrikeUnitDirection) +
                                     weightOneOne * alignNematicStrike(regimeOneOne.principalStrikeUnitDirection);

    brittleDiscontinuity::TectonicStrainRegimeInput result = regimeZeroZero;
    result.crustMaterialOriginDirection = normalizedOrigin;
    result.principalStrikeUnitDirection =
        brittleDiscontinuity::normalizeDirectionOrFallback(blendedStrike, referenceStrike);
    result.strikeCoherenceFraction = interpolateBridgeBilinear(
        regimeZeroZero.strikeCoherenceFraction, regimeOneZero.strikeCoherenceFraction,
        regimeZeroOne.strikeCoherenceFraction, regimeOneOne.strikeCoherenceFraction, fractionU, fractionV);
    result.signedHorizontalConvergencePerSecond = interpolateBridgeBilinear(
        regimeZeroZero.signedHorizontalConvergencePerSecond, regimeOneZero.signedHorizontalConvergencePerSecond,
        regimeZeroOne.signedHorizontalConvergencePerSecond, regimeOneOne.signedHorizontalConvergencePerSecond,
        fractionU, fractionV);
    result.shearStrainRatePerSecond = interpolateBridgeBilinear(
        regimeZeroZero.shearStrainRatePerSecond, regimeOneZero.shearStrainRatePerSecond,
        regimeZeroOne.shearStrainRatePerSecond, regimeOneOne.shearStrainRatePerSecond, fractionU, fractionV);
    result.brittleDamageFraction = interpolateBridgeBilinear(
        regimeZeroZero.brittleDamageFraction, regimeOneZero.brittleDamageFraction, regimeZeroOne.brittleDamageFraction,
        regimeOneOne.brittleDamageFraction, fractionU, fractionV);
    result.crustalThicknessMeters = interpolateBridgeBilinear(
        regimeZeroZero.crustalThicknessMeters, regimeOneZero.crustalThicknessMeters,
        regimeZeroOne.crustalThicknessMeters, regimeOneOne.crustalThicknessMeters, fractionU, fractionV);
    result.meltIntrusionPotentialFraction = interpolateBridgeBilinear(
        regimeZeroZero.meltIntrusionPotentialFraction, regimeOneZero.meltIntrusionPotentialFraction,
        regimeZeroOne.meltIntrusionPotentialFraction, regimeOneOne.meltIntrusionPotentialFraction, fractionU,
        fractionV);
    result.referenceDatumElevationMeters = 0.0;
    return result;
}

[[nodiscard]] inline double computeMesoscalePerimeterInflowDischarge(
    std::uint32_t rowIndex, std::uint32_t columnIndex, double drainageAreaSquareMeters, double regionalCellArea,
    double precipitationRateMetersPerSecond, double widthTransferRatio, double gradientEast, double gradientNorth,
    const glm::dvec3& geographicEastUnit, const glm::dvec3& geographicNorthUnit, const glm::dvec3& tileAxisU,
    const glm::dvec3& tileAxisV) noexcept {
    const bool isInnerPerimeter = rowIndex > 0U && rowIndex + 1U < mesoscaleTileGridSide && columnIndex > 0U &&
                                  columnIndex + 1U < mesoscaleTileGridSide &&
                                  (rowIndex == 1U || rowIndex + 2U == mesoscaleTileGridSide || columnIndex == 1U ||
                                   columnIndex + 2U == mesoscaleTileGridSide);
    if (!isInnerPerimeter || !(precipitationRateMetersPerSecond > 0.0) ||
        !(drainageAreaSquareMeters > 2.0 * regionalCellArea)) {
        return 0.0;
    }
    const glm::dvec3 downhillDirection = -(gradientEast * geographicEastUnit + gradientNorth * geographicNorthUnit);
    const double downhillLength = glm::length(downhillDirection);
    if (!(downhillLength > 1.0e-7)) {
        return 0.0;
    }
    glm::dvec3 inwardNormal{0.0, 0.0, 0.0};
    if (columnIndex == 1U) {
        inwardNormal += tileAxisU;
    } else if (columnIndex + 2U == mesoscaleTileGridSide) {
        inwardNormal -= tileAxisU;
    }
    if (rowIndex == 1U) {
        inwardNormal += tileAxisV;
    } else if (rowIndex + 2U == mesoscaleTileGridSide) {
        inwardNormal -= tileAxisV;
    }
    const double inwardLength = glm::length(inwardNormal);
    const double alignment =
        inwardLength > 0.0 ? glm::dot(downhillDirection / downhillLength, inwardNormal / inwardLength) : 0.0;
    return alignment > 0.15
               ? std::min(alignment * drainageAreaSquareMeters * precipitationRateMetersPerSecond * widthTransferRatio,
                          250.0)
               : 0.0;
}

} // namespace derivean::engine::regionalLandscape::detail
