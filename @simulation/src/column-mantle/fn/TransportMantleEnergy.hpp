#pragma once

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-mantle/fn/EvolveColumnMantle.hpp"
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

// Strictly zero-sum CFL-substepped finite-volume lateral mantle heat advection, Prandtl mixing-length eddy diffusion,
// CMB-driven vertical Rayleigh-Benard overturning (Boussinesq continuity dw/dz = -div_h v_m; Farnetani 1997; Lay et
// al. 2008), and continental thermal blanketing (Gurnis 1988; Coltice et al. 2007; Lenardic et al. 2011) driving
// spontaneous supercontinent breakup (Wilson cycles). Preserves exact global mantle internal energy to machine
// precision and exact zero flux on symmetric Seed 0.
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

    // Precompute CMB superadiabatic plume excess temperature Delta T_plume and self-regulated mixing-length eddy
    // diffusivity kappa_eff = kappa_mol + alpha_eddy * C_stokes * Delta T_plume (constant Ra_eff ~ 5.5 across Gyr).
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
    double maximumOutflowRatePerSecond = 0.0;
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double velocityFromFirst =
            core::computeDotProduct(mantleVelocity3d[edge.firstCellIndex], edge.outwardTangentFromFirst);
        const double velocityFromSecond =
            core::computeDotProduct(mantleVelocity3d[edge.secondCellIndex], edge.outwardTangentFromSecond);
        const double normalVelocity = 0.5 * (velocityFromFirst - velocityFromSecond);
        edgeNormalVelocityMetersPerSecond[edgeIndex] = normalVelocity;

        const double minimumArea =
            std::min(grid.cellAreasSquareMeters[edge.firstCellIndex], grid.cellAreasSquareMeters[edge.secondCellIndex]);
        const double advectiveRate = (std::abs(normalVelocity) * edge.edgeLengthMeters) / std::max(minimumArea, 1.0);
        const double diffusiveRate = (lateralDiffusivitySquareMetersPerSecond * edge.edgeLengthMeters) /
                                     std::max(minimumArea * edge.centerDistanceMeters, 1.0);
        maximumOutflowRatePerSecond = std::max(maximumOutflowRatePerSecond, 6.0 * (advectiveRate + diffusiveRate));
    }

    const double rawSubsteps = std::ceil((maximumOutflowRatePerSecond * durationSeconds) / mantleAdvectionCflNumber);
    const std::uint32_t substepCount =
        static_cast<std::uint32_t>(std::clamp(rawSubsteps, 1.0, static_cast<double>(maximumMantleAdvectionSubsteps)));
    summary.advectionSubsteps = substepCount;
    const double substepDuration = durationSeconds / static_cast<double>(substepCount);

    std::vector<double> cellHorizontalDivergencePerSecond(cellCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double edgeFlux = edgeNormalVelocityMetersPerSecond[edgeIndex] * edge.edgeLengthMeters;
        cellHorizontalDivergencePerSecond[edge.firstCellIndex] += edgeFlux;
        cellHorizontalDivergencePerSecond[edge.secondCellIndex] -= edgeFlux;
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        cellHorizontalDivergencePerSecond[cellIndex] /= std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
    }

    std::vector<double> energyDeltaJoules(cellCount, 0.0);
    std::vector<double> verticalOverturnDeltaJoules(cellCount, 0.0);

    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        std::fill(energyDeltaJoules.begin(), energyDeltaJoules.end(), 0.0);
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const std::uint32_t first = edge.firstCellIndex;
            const std::uint32_t second = edge.secondCellIndex;
            const double normalVelocity = edgeNormalVelocityMetersPerSecond[edgeIndex];

            const double meanArea = 0.5 * (grid.cellAreasSquareMeters[first] + grid.cellAreasSquareMeters[second]);
            const double meanMass = 0.5 * (columns.mantleMassKilograms[first] + columns.mantleMassKilograms[second]);
            const double channelMassPerArea = (meanMass * upperChannelEnergyFraction) / std::max(meanArea, 1.0);

            const double advectiveVolumeFraction = std::min(
                0.25, (std::abs(normalVelocity) * edge.edgeLengthMeters * substepDuration) / std::max(meanArea, 1.0));
            const double upwindTemperature = normalVelocity >= 0.0 ? columns.mantleTemperatureKelvin[first]
                                                                   : columns.mantleTemperatureKelvin[second];
            const double downwindTemperature = normalVelocity >= 0.0 ? columns.mantleTemperatureKelvin[second]
                                                                     : columns.mantleTemperatureKelvin[first];
            const double signedSign = normalVelocity >= 0.0 ? 1.0 : -1.0;

            const double advectiveEnergyJoules =
                signedSign * (advectiveVolumeFraction * meanMass * upperChannelEnergyFraction * mantleSpecificHeat) *
                (upwindTemperature - downwindTemperature);
            const double diffusiveEnergyJoules =
                (lateralDiffusivitySquareMetersPerSecond * channelMassPerArea * mantleSpecificHeat *
                 edge.edgeLengthMeters * substepDuration / std::max(edge.centerDistanceMeters, 1.0)) *
                (columns.mantleTemperatureKelvin[first] - columns.mantleTemperatureKelvin[second]);

            const double maximumSafeTransfer =
                0.15 * std::min(columns.mantleMassKilograms[first], columns.mantleMassKilograms[second]) *
                mantleSpecificHeat *
                std::abs(columns.mantleTemperatureKelvin[first] - columns.mantleTemperatureKelvin[second]);
            const double totalFluxFirstToSecond =
                std::clamp(advectiveEnergyJoules + diffusiveEnergyJoules, -maximumSafeTransfer, maximumSafeTransfer);

            energyDeltaJoules[first] -= totalFluxFirstToSecond;
            energyDeltaJoules[second] += totalFluxFirstToSecond;
        }

        if (plumeExcessKelvin > 0.0) {
            world::CompensatedSum rawVerticalEnergySum{};
            world::CompensatedSum totalMantleMassSum{};
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const double divergence = cellHorizontalDivergencePerSecond[cellIndex];
                const double mantleMass = columns.mantleMassKilograms[cellIndex];
                const double upperChannelCapacity = mantleMass * upperChannelEnergyFraction * mantleSpecificHeat;
                const double currentTemperature = columns.mantleTemperatureKelvin[cellIndex];
                world::accumulate(totalMantleMassSum, mantleMass);

                // Smooth continental thermal blanketing factor b_i in [0, 1) (Gurnis 1988; Coltice et al. 2007):
                // oceans (b_i = 0) permit cold slab downwelling; insulating continents attenuate cold downwelling
                // beneath themselves and accumulate heat toward +Delta T_plume over ~150 Myr, triggering breakup.
                const double felsicThickness = columns.felsicThicknessMeters[cellIndex];
                const double felsicRatio = felsicThickness / continentalBlanketingHalfThicknessMeters;
                const double blanketingFactor = (felsicRatio * felsicRatio) / (1.0 + felsicRatio * felsicRatio);

                double rawDelta = 0.0;
                if (divergence > 0.0) {
                    const double turnoverFraction = 1.0 - std::exp(-divergence * substepDuration);
                    rawDelta += upperChannelCapacity * turnoverFraction *
                                ((meanMantleTemperature + plumeExcessKelvin) - currentTemperature);
                } else if (divergence < 0.0) {
                    const double oceanicDownwellingRate = std::abs(divergence) * (1.0 - blanketingFactor);
                    const double turnoverFraction = 1.0 - std::exp(-oceanicDownwellingRate * substepDuration);
                    rawDelta += upperChannelCapacity * turnoverFraction *
                                ((meanMantleTemperature - plumeExcessKelvin) - currentTemperature);
                }

                if (blanketingFactor > 0.0) {
                    const double blanketingFraction = 1.0 - std::exp(-(blanketingFactor * substepDuration) /
                                                                     continentalThermalBlanketingTimescaleSeconds);
                    rawDelta += upperChannelCapacity * blanketingFraction *
                                ((meanMantleTemperature + plumeExcessKelvin) - currentTemperature);
                }

                verticalOverturnDeltaJoules[cellIndex] = rawDelta;
                world::accumulate(rawVerticalEnergySum, rawDelta);
            }
            const double totalMantleMass = std::max(world::combined(totalMantleMassSum), 1.0);
            const double meanSpecificCorrection = world::combined(rawVerticalEnergySum) / totalMantleMass;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                energyDeltaJoules[cellIndex] += verticalOverturnDeltaJoules[cellIndex] -
                                                meanSpecificCorrection * columns.mantleMassKilograms[cellIndex];
            }
        }

        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            columns.mantleInternalEnergyJoules[cellIndex] += energyDeltaJoules[cellIndex];
            columns.mantleTemperatureKelvin[cellIndex] =
                columns.mantleInternalEnergyJoules[cellIndex] /
                std::max(columns.mantleMassKilograms[cellIndex] * mantleSpecificHeat, 1.0);
        }
    }
}

} // namespace derivean::simulation::columnMantle
