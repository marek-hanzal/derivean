#pragma once

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "column-mantle/fn/ScreenedHelmholtzSolver.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnMantle {

// Strictly zero-sum upper-mantle thermal transport combining:
// 1. O(1) monotone CFL-substepped upwind horizontal advection (-v_h . grad_s T) in the convecting upper channel,
// 2. Exact combined-rate semigroup vertical Rayleigh-Benard CMB overturning (Farnetani 1997; Lay et al. 2008) and
//    quadratic continental thermal blanketing (Gurnis 1988; Coltice et al. 2007; Lenardic et al. 2011) with channel
//    fraction f inside the exponential (zero overshoot, exact dt semigroup),
// 3. Unconditionally stable implicit backward-Euler lateral Prandtl eddy diffusion via ScreenedHelmholtzSolver
//    (1 - f * kappa_eff * dt * nabla_s^2) T'^{n+1} = T'^n, eliminating explicit diffusion substep clipping at any dt.
// Preserves exact global mantle internal energy to machine precision and exact zero flux on symmetric Seed 0.
inline void transportMantleThermalEnergy(planetColumns::PlanetColumns& columns,
                                         std::span<const core::Vector3Double> mantleVelocity3d,
                                         double meanMantleTemperature, double mantleDepthMeters,
                                         double convectionDepthMeters, double stokesVelocityFactor,
                                         double durationSeconds, ColumnMantleStepSummary& summary) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const double mantleSpecificHeat = planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    const double upperChannelEnergyFraction = std::clamp(convectionDepthMeters / mantleDepthMeters, 0.05, 1.0);

    const double adiabatExponent =
        std::clamp(planetColumns::mantleAdiabatCompressionReductionFactor *
                       planetColumns::mantleThermalExpansionCoefficientPerKelvin *
                       std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.0) * mantleDepthMeters /
                       mantleSpecificHeat,
                   0.0, 2.5);
    const double lowerMantleAdiabatTemperature = meanMantleTemperature * std::exp(adiabatExponent);
    const double superadiabaticCmbJumpKelvin =
        std::max(0.0, columns.core.temperatureKelvin - lowerMantleAdiabatTemperature);
    const double plumeExcessKelvin = coreBoundaryPlumeExcessFraction * superadiabaticCmbJumpKelvin;
    const double lateralDiffusivitySquareMetersPerSecond =
        molecularMantleThermalDiffusivitySquareMetersPerSecond +
        eddyThermalDiffusivityMixingFactor * stokesVelocityFactor * plumeExcessKelvin;

    std::vector<double> edgeNormalVelocityMetersPerSecond(edgeCount, 0.0);
    std::vector<double> cellInflowRatePerSecond(cellCount, 0.0);
    std::vector<double> cellHorizontalDivergencePerSecond(cellCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t first = edge.firstCellIndex;
        const std::uint32_t second = edge.secondCellIndex;
        const double velocityFromFirst = core::computeDotProduct(mantleVelocity3d[first], edge.outwardTangentFromFirst);
        const double velocityFromSecond =
            core::computeDotProduct(mantleVelocity3d[second], edge.outwardTangentFromSecond);
        const double normalVelocity = 0.5 * (velocityFromFirst - velocityFromSecond);
        edgeNormalVelocityMetersPerSecond[edgeIndex] = normalVelocity;

        const double edgeFlux = normalVelocity * edge.edgeLengthMeters;
        cellHorizontalDivergencePerSecond[first] += edgeFlux;
        cellHorizontalDivergencePerSecond[second] -= edgeFlux;

        if (std::abs(normalVelocity) > 0.0) {
            const std::uint32_t downwind = normalVelocity >= 0.0 ? second : first;
            cellInflowRatePerSecond[downwind] += (std::abs(normalVelocity) * edge.edgeLengthMeters) /
                                                 std::max(grid.cellAreasSquareMeters[downwind], 1.0);
        }
    }

    double maximumAdvectiveInflowRatePerSecond = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        cellHorizontalDivergencePerSecond[cellIndex] /= std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        maximumAdvectiveInflowRatePerSecond =
            std::max(maximumAdvectiveInflowRatePerSecond, cellInflowRatePerSecond[cellIndex]);
    }

    const double rawSubsteps =
        std::ceil((maximumAdvectiveInflowRatePerSecond * durationSeconds) / mantleAdvectionCflNumber);
    const std::uint32_t substepCount =
        static_cast<std::uint32_t>(std::clamp(rawSubsteps, 1.0, static_cast<double>(maximumMantleAdvectionSubsteps)));
    summary.advectionSubsteps = substepCount;
    const double substepDuration = durationSeconds / static_cast<double>(substepCount);

    std::vector<double> temperatureDeltaKelvin(cellCount, 0.0);
    std::vector<double> cellIncomingWeight(cellCount, 0.0);

    // 1. Substepped O(1) monotone horizontal upwind advection + exact combined-rate vertical overturning/blanketing.
    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        std::fill(temperatureDeltaKelvin.begin(), temperatureDeltaKelvin.end(), 0.0);
        std::fill(cellIncomingWeight.begin(), cellIncomingWeight.end(), 0.0);

        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const double normalVelocity = edgeNormalVelocityMetersPerSecond[edgeIndex];
            if (!(std::abs(normalVelocity) > 0.0)) {
                continue;
            }
            const auto& edge = grid.edges[edgeIndex];
            const std::uint32_t upwind = normalVelocity >= 0.0 ? edge.firstCellIndex : edge.secondCellIndex;
            const std::uint32_t downwind = normalVelocity >= 0.0 ? edge.secondCellIndex : edge.firstCellIndex;
            const double weight =
                upperChannelEnergyFraction * (std::abs(normalVelocity) * edge.edgeLengthMeters * substepDuration /
                                              std::max(grid.cellAreasSquareMeters[downwind], 1.0));
            cellIncomingWeight[downwind] += weight;
            temperatureDeltaKelvin[downwind] +=
                weight * (columns.mantleTemperatureKelvin[upwind] - columns.mantleTemperatureKelvin[downwind]);
        }

        world::CompensatedSum rawEnergyDeltaSum{};
        world::CompensatedSum totalMantleMassSum{};
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double inflowScale =
                cellIncomingWeight[cellIndex] > 0.90 ? (0.90 / cellIncomingWeight[cellIndex]) : 1.0;
            double deltaTemperature = temperatureDeltaKelvin[cellIndex] * inflowScale;
            const double currentTemperature = columns.mantleTemperatureKelvin[cellIndex] + deltaTemperature;

            if (plumeExcessKelvin > 0.0) {
                const double divergence = cellHorizontalDivergencePerSecond[cellIndex];
                const double felsicThickness = columns.felsicThicknessMeters[cellIndex];
                const double felsicRatio = felsicThickness / continentalBlanketingHalfThicknessMeters;
                const double blanketingFactor = (felsicRatio * felsicRatio) / (1.0 + felsicRatio * felsicRatio);

                double overturnRate = 0.0;
                double overturnTarget = meanMantleTemperature;
                if (divergence > 0.0) {
                    overturnRate = divergence;
                    overturnTarget = meanMantleTemperature + plumeExcessKelvin;
                } else if (divergence < 0.0) {
                    overturnRate = std::abs(divergence) * (1.0 - blanketingFactor);
                    overturnTarget = meanMantleTemperature - plumeExcessKelvin;
                }
                const double blanketingRate = blanketingFactor / continentalThermalBlanketingTimescaleSeconds;
                const double combinedRate = overturnRate + blanketingRate;
                if (combinedRate > 0.0) {
                    const double effectiveTarget =
                        (overturnRate * overturnTarget + blanketingRate * (meanMantleTemperature + plumeExcessKelvin)) /
                        combinedRate;
                    // Exact semigroup with upperChannelEnergyFraction inside the exponential: zero overshoot at any dt.
                    const double relaxationFraction =
                        1.0 - std::exp(-upperChannelEnergyFraction * combinedRate * substepDuration);
                    deltaTemperature += relaxationFraction * (effectiveTarget - currentTemperature);
                }
            }

            temperatureDeltaKelvin[cellIndex] = deltaTemperature;
            const double mantleMass = columns.mantleMassKilograms[cellIndex];
            world::accumulate(totalMantleMassSum, mantleMass);
            world::accumulate(rawEnergyDeltaSum, mantleMass * mantleSpecificHeat * deltaTemperature);
        }

        const double totalMantleMass = std::max(world::combined(totalMantleMassSum), 1.0);
        const double meanTemperatureCorrection =
            world::combined(rawEnergyDeltaSum) / (totalMantleMass * mantleSpecificHeat);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double energyChange = columns.mantleMassKilograms[cellIndex] * mantleSpecificHeat *
                                        (temperatureDeltaKelvin[cellIndex] - meanTemperatureCorrection);
            columns.mantleInternalEnergyJoules[cellIndex] += energyChange;
            columns.mantleTemperatureKelvin[cellIndex] =
                columns.mantleInternalEnergyJoules[cellIndex] /
                std::max(columns.mantleMassKilograms[cellIndex] * mantleSpecificHeat, 1.0);
        }
    }

    // 2. Unconditionally stable implicit backward-Euler lateral eddy diffusion via ScreenedHelmholtzSolver:
    //      (1 - l_diff^2 * nabla_s^2) T'^{n+1} = T'^n,   l_diff = sqrt(f * kappa_eff * dt)
    const double diffusionLengthSquared =
        upperChannelEnergyFraction * lateralDiffusivitySquareMetersPerSecond * durationSeconds;
    if (diffusionLengthSquared > 1.0) {
        std::vector<double> temperatureAnomaly(cellCount, 0.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            temperatureAnomaly[cellIndex] = columns.mantleTemperatureKelvin[cellIndex] - meanMantleTemperature;
        }
        std::vector<double> diffusedAnomaly;
        static_cast<void>(
            solveScreenedHelmholtzScalar(grid, std::sqrt(diffusionLengthSquared), temperatureAnomaly, diffusedAnomaly));

        world::CompensatedSum diffusedEnergyDeltaSum{};
        world::CompensatedSum totalMantleMassSum{};
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double deltaTemperature = diffusedAnomaly[cellIndex] - temperatureAnomaly[cellIndex];
            temperatureDeltaKelvin[cellIndex] = deltaTemperature;
            const double mantleMass = columns.mantleMassKilograms[cellIndex];
            world::accumulate(totalMantleMassSum, mantleMass);
            world::accumulate(diffusedEnergyDeltaSum, mantleMass * mantleSpecificHeat * deltaTemperature);
        }
        const double totalMantleMass = std::max(world::combined(totalMantleMassSum), 1.0);
        const double meanTemperatureCorrection =
            world::combined(diffusedEnergyDeltaSum) / (totalMantleMass * mantleSpecificHeat);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double energyChange = columns.mantleMassKilograms[cellIndex] * mantleSpecificHeat *
                                        (temperatureDeltaKelvin[cellIndex] - meanTemperatureCorrection);
            columns.mantleInternalEnergyJoules[cellIndex] += energyChange;
            columns.mantleTemperatureKelvin[cellIndex] =
                columns.mantleInternalEnergyJoules[cellIndex] /
                std::max(columns.mantleMassKilograms[cellIndex] * mantleSpecificHeat, 1.0);
        }
    }
}

} // namespace derivean::simulation::columnMantle
