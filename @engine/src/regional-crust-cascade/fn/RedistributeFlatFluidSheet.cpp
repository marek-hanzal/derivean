#include "regional-crust-cascade/fn/RedistributeSurfaceFluidEdifices.hpp"

#include "regional-crust-cascade/fn/RegionalVoronoiNeighborhoodHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

void redistributeFlatFluidSheetToConduitEdifice(std::uint32_t sideCells, std::span<const float> cellSpacingMetersU,
                                                std::span<const float> cellSpacingMetersV,
                                                std::span<const float> cellAreaSquareMeters,
                                                std::span<const float> rockDamage,
                                                std::span<const float> fluidViscosityPascalSeconds,
                                                std::vector<float>& elevationMetersInOut,
                                                std::vector<float>& emplacedFluidThicknessMetersInOut) {
    const std::size_t cellCount = static_cast<std::size_t>(sideCells) * sideCells;
    if (sideCells < 5U || elevationMetersInOut.size() != cellCount ||
        emplacedFluidThicknessMetersInOut.size() != cellCount || cellAreaSquareMeters.size() != cellCount) {
        return;
    }

    double totalVolumeCubicMeters = 0.0;
    double weightedColumnSum = 0.0;
    double weightedRowSum = 0.0;
    double permeabilityWeightSum = 0.0;
    double weightedLogViscositySum = 0.0;
    double meanSpacingU = 0.0;
    double meanSpacingV = 0.0;
    for (std::uint32_t row = 0U; row < sideCells; ++row) {
        for (std::uint32_t column = 0U; column < sideCells; ++column) {
            const std::size_t cellIndex = static_cast<std::size_t>(row) * sideCells + column;
            const double fluidMeters = std::max(static_cast<double>(emplacedFluidThicknessMetersInOut[cellIndex]), 0.0);
            const double area = std::max(static_cast<double>(cellAreaSquareMeters[cellIndex]), 1.0);
            const double volume = fluidMeters * area;
            totalVolumeCubicMeters += volume;
            if (volume > 0.0) {
                const double damage = cellIndex < rockDamage.size()
                                          ? std::clamp(static_cast<double>(rockDamage[cellIndex]), 0.0, 1.0)
                                          : 0.0;
                const double permeability = volume * (0.25 + 4.0 * damage * damage);
                weightedColumnSum += permeability * static_cast<double>(column);
                weightedRowSum += permeability * static_cast<double>(row);
                permeabilityWeightSum += permeability;
                const double viscosity =
                    cellIndex < fluidViscosityPascalSeconds.size()
                        ? std::max(static_cast<double>(fluidViscosityPascalSeconds[cellIndex]), 1.0e-3)
                        : 100.0;
                weightedLogViscositySum += volume * std::log(viscosity);
            }
            meanSpacingU += static_cast<double>(cellSpacingMetersU[cellIndex]);
            meanSpacingV += static_cast<double>(cellSpacingMetersV[cellIndex]);
        }
    }
    if (!(totalVolumeCubicMeters > 1.0) || !(permeabilityWeightSum > 0.0)) {
        return;
    }

    meanSpacingU /= static_cast<double>(cellCount);
    meanSpacingV /= static_cast<double>(cellCount);
    const double centerColumn = weightedColumnSum / permeabilityWeightSum;
    const double centerRow = weightedRowSum / permeabilityWeightSum;
    const double meanViscosity = std::exp(weightedLogViscositySum / totalVolumeCubicMeters);
    const double targetSlope = computeTargetEdificeSlopeFromViscosity(meanViscosity);
    const double maximumRadiusMeters = 0.42 * static_cast<double>(sideCells) * std::min(meanSpacingU, meanSpacingV);
    const double minimumRadiusMeters = 4.0 * std::max(meanSpacingU, meanSpacingV);
    const double edificeRadiusMeters =
        std::clamp(std::cbrt(totalVolumeCubicMeters / (std::numbers::pi * 0.24 * targetSlope)), minimumRadiusMeters,
                   std::max(minimumRadiusMeters, maximumRadiusMeters));
    const double preliminaryPeakMeters =
        totalVolumeCubicMeters / (std::numbers::pi * 0.24 * edificeRadiusMeters * edificeRadiusMeters);
    const double summitCollapseFraction = 0.34 * (preliminaryPeakMeters / (preliminaryPeakMeters + 240.0));
    const double inverseRadiusSquared = 1.0 / (edificeRadiusMeters * edificeRadiusMeters);

    std::vector<double> rawKernel(cellCount, 0.0);
    double discreteVolumeIntegral = 0.0;
    for (std::uint32_t row = 0U; row < sideCells; ++row) {
        for (std::uint32_t column = 0U; column < sideCells; ++column) {
            const std::size_t cellIndex = static_cast<std::size_t>(row) * sideCells + column;
            const double offsetU = (static_cast<double>(column) - centerColumn) * meanSpacingU;
            const double offsetV = (static_cast<double>(row) - centerRow) * meanSpacingV;
            const double normalizedRadiusSquared = (offsetU * offsetU + offsetV * offsetV) * inverseRadiusSquared;
            const double kernelValue =
                evaluateCompactEdificeRadialKernel(normalizedRadiusSquared, summitCollapseFraction);
            rawKernel[cellIndex] = kernelValue;
            discreteVolumeIntegral += kernelValue * static_cast<double>(cellAreaSquareMeters[cellIndex]);
        }
    }
    if (!(discreteVolumeIntegral > 0.0)) {
        return;
    }

    const double heightScaleMeters = totalVolumeCubicMeters / discreteVolumeIntegral;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double oldFluid = static_cast<double>(emplacedFluidThicknessMetersInOut[cellIndex]);
        const double newFluid = heightScaleMeters * rawKernel[cellIndex];
        elevationMetersInOut[cellIndex] += static_cast<float>(newFluid - oldFluid);
        emplacedFluidThicknessMetersInOut[cellIndex] = static_cast<float>(newFluid);
    }
}

} // namespace derivean::engine::regionalCrustCascade
