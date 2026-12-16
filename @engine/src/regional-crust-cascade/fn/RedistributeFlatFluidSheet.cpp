#include "regional-crust-cascade/fn/RedistributeSurfaceFluidEdifices.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

void redistributeFlatFluidSheetToConduitEdifice(std::uint32_t sideCells, std::span<const float> cellSpacingMetersU,
                                                std::span<const float> cellSpacingMetersV,
                                                std::span<const float> cellAreaSquareMeters,
                                                std::span<const float> rockDamage,
                                                std::span<const float> fluidViscosityPascalSeconds,
                                                std::vector<float>& elevationMetersInOut,
                                                std::vector<float>& emplacedFluidThicknessMetersInOut) {
    static_cast<void>(cellSpacingMetersU);
    static_cast<void>(cellSpacingMetersV);

    const std::size_t cellCount = static_cast<std::size_t>(sideCells) * sideCells;
    if (sideCells < 5U || elevationMetersInOut.size() != cellCount ||
        emplacedFluidThicknessMetersInOut.size() != cellCount || cellAreaSquareMeters.size() != cellCount) {
        return;
    }

    double totalVolumeCubicMeters = 0.0;
    double weightedLogViscositySum = 0.0;
    double minimumDamage = 1.0;
    double maximumDamage = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double fluidMeters = std::max(static_cast<double>(emplacedFluidThicknessMetersInOut[cellIndex]), 0.0);
        const double area = std::max(static_cast<double>(cellAreaSquareMeters[cellIndex]), 1.0);
        const double volume = fluidMeters * area;
        totalVolumeCubicMeters += volume;
        if (volume > 0.0) {
            const double viscosity = cellIndex < fluidViscosityPascalSeconds.size()
                                         ? std::max(static_cast<double>(fluidViscosityPascalSeconds[cellIndex]), 1.0e-3)
                                         : 100.0;
            weightedLogViscositySum += volume * std::log(viscosity);
        }
        if (cellIndex < rockDamage.size()) {
            const double damage = std::clamp(static_cast<double>(rockDamage[cellIndex]), 0.0, 1.0);
            minimumDamage = std::min(minimumDamage, damage);
            maximumDamage = std::max(maximumDamage, damage);
        }
    }
    if (!(totalVolumeCubicMeters > 1.0) || !(maximumDamage > minimumDamage + 1.0e-4)) {
        return;
    }

    // Focus conserved volume strictly into the actual fractured high-damage conduit cells (zero analytical radial
    // pillow shape), with viscous mobility controlling initial fracture-vent localization prior to gravity-current
    // flow.
    const double meanViscosity = std::exp(weightedLogViscositySum / totalVolumeCubicMeters);
    const double logViscosityFraction = std::clamp((std::log10(std::max(meanViscosity, 1.0e-3)) - 2.0) / 4.0, 0.0, 1.0);
    const double fractureFocusExponent = 1.8 + 2.4 * logViscosityFraction;
    const double damageSpan = maximumDamage - minimumDamage;
    std::vector<double> conduitWeights(cellCount, 0.0);
    double discreteVolumeIntegral = 0.0;
    for (std::uint32_t row = 1U; row + 1U < sideCells; ++row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
        for (std::uint32_t column = 1U; column + 1U < sideCells; ++column) {
            const std::size_t cellIndex = rowOffset + column;
            const double damage =
                cellIndex < rockDamage.size() ? std::clamp(static_cast<double>(rockDamage[cellIndex]), 0.0, 1.0) : 0.0;
            const double excessFraction = std::clamp((damage - minimumDamage) / damageSpan, 0.0, 1.0);
            const double weight = excessFraction > 0.0 ? std::pow(excessFraction, fractureFocusExponent) : 0.0;
            conduitWeights[cellIndex] = weight;
            discreteVolumeIntegral += weight * std::max(static_cast<double>(cellAreaSquareMeters[cellIndex]), 1.0);
        }
    }
    if (!(discreteVolumeIntegral > 0.0)) {
        return;
    }

    const double heightScaleMeters = totalVolumeCubicMeters / discreteVolumeIntegral;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double oldFluid = static_cast<double>(emplacedFluidThicknessMetersInOut[cellIndex]);
        const double newFluid = heightScaleMeters * conduitWeights[cellIndex];
        elevationMetersInOut[cellIndex] += static_cast<float>(newFluid - oldFluid);
        emplacedFluidThicknessMetersInOut[cellIndex] = static_cast<float>(newFluid);
    }
}

} // namespace derivean::engine::regionalCrustCascade
