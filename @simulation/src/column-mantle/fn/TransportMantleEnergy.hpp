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

// Strictly zero-sum upper-mantle thermal transport: O(1) upwind advection with Hager & O'Connell (1981) Couette plate
// entrainment (v_m + 0.35*v_plate), exact combined-rate semigroup overturning (bottom-up 0.5*div(v_m), Dalton et al.
// 2014; top-down slab cooling & ridge upwelling, Tackley 2000; continental blanketing, Gurnis 1988; Coltice et al.
// 2007), and implicit backward-Euler lateral eddy diffusion via ScreenedHelmholtzSolver (exact energy conservation).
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

    std::vector<core::Vector3Double> plateVelocity3d(cellCount, core::Vector3Double{});
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        plateVelocity3d[cellIndex] = core::addVectors(
            core::scaleVector(grid.cellEastTangents[cellIndex], columns.plateVelocityEastMetersPerSecond[cellIndex]),
            core::scaleVector(grid.cellNorthTangents[cellIndex], columns.plateVelocityNorthMetersPerSecond[cellIndex]));
    }

    std::vector<double> edgeAdvectionNormalVelocityMetersPerSecond(edgeCount, 0.0);
    std::vector<double> cellInflowRatePerSecond(cellCount, 0.0);
    std::vector<double> cellMantleDivergencePerSecond(cellCount, 0.0);
    std::vector<double> cellPlateDivergencePerSecond(cellCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t first = edge.firstCellIndex;
        const std::uint32_t second = edge.secondCellIndex;

        const double mantleFromFirst = core::computeDotProduct(mantleVelocity3d[first], edge.outwardTangentFromFirst);
        const double mantleFromSecond =
            core::computeDotProduct(mantleVelocity3d[second], edge.outwardTangentFromSecond);
        const double mantleNormalVelocity = 0.5 * (mantleFromFirst - mantleFromSecond);
        const double mantleEdgeFlux = mantleNormalVelocity * edge.edgeLengthMeters;
        cellMantleDivergencePerSecond[first] += mantleEdgeFlux;
        cellMantleDivergencePerSecond[second] -= mantleEdgeFlux;

        const double plateFromFirst = core::computeDotProduct(plateVelocity3d[first], edge.outwardTangentFromFirst);
        const double plateFromSecond = core::computeDotProduct(plateVelocity3d[second], edge.outwardTangentFromSecond);
        const double plateNormalVelocity = 0.5 * (plateFromFirst - plateFromSecond);
        const double plateEdgeFlux = plateNormalVelocity * edge.edgeLengthMeters;
        cellPlateDivergencePerSecond[first] += plateEdgeFlux;
        cellPlateDivergencePerSecond[second] -= plateEdgeFlux;

        // Upper-channel horizontal advection velocity includes Couette entrainment by moving surface plates.
        const double advectNormalVelocity =
            mantleNormalVelocity + upperChannelCouettePlateEntrainmentFraction * plateNormalVelocity;
        edgeAdvectionNormalVelocityMetersPerSecond[edgeIndex] = advectNormalVelocity;

        if (std::abs(advectNormalVelocity) > 0.0) {
            const std::uint32_t downwind = advectNormalVelocity >= 0.0 ? second : first;
            cellInflowRatePerSecond[downwind] += (std::abs(advectNormalVelocity) * edge.edgeLengthMeters) /
                                                 std::max(grid.cellAreasSquareMeters[downwind], 1.0);
        }
    }

    double maximumAdvectiveInflowRatePerSecond = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double inverseArea = 1.0 / std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        cellMantleDivergencePerSecond[cellIndex] *= inverseArea;
        cellPlateDivergencePerSecond[cellIndex] *= inverseArea;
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

    // 1. Substepped O(1) monotone horizontal upwind advection + combined bottom-up & top-down vertical overturning.
    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        std::fill(temperatureDeltaKelvin.begin(), temperatureDeltaKelvin.end(), 0.0);
        std::fill(cellIncomingWeight.begin(), cellIncomingWeight.end(), 0.0);

        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const double normalVelocity = edgeAdvectionNormalVelocityMetersPerSecond[edgeIndex];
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
                const double mantleDivergence = cellMantleDivergencePerSecond[cellIndex];
                const double plateDivergence = cellPlateDivergencePerSecond[cellIndex];
                const double felsicThickness = columns.felsicThicknessMeters[cellIndex];
                const double felsicRatio = felsicThickness / continentalBlanketingHalfThicknessMeters;
                const double blanketingFactor = (felsicRatio * felsicRatio) / (1.0 + felsicRatio * felsicRatio);

                // Bottom-up CMB buoyancy overturning with exact 0.5 incompressible vertical continuity w/D =
                // 0.5*div(v).
                double warmRate = blanketingFactor / continentalThermalBlanketingTimescaleSeconds;
                double coolRate = 0.0;
                if (mantleDivergence > 0.0) {
                    warmRate += 0.5 * mantleDivergence;
                } else if (mantleDivergence < 0.0) {
                    coolRate += 0.5 * std::abs(mantleDivergence) * (1.0 - blanketingFactor);
                }

                // Top-down plate-tectonic thermal forcing (Tackley 2000; Hager & O'Connell 1981):
                // - Convergent negatively buoyant oceanic trenches inject cold slabs (mean contrast ~0.5*(T_m - T_s))
                //   into the convecting upper mantle, carving linear cold downwelling sheets.
                // - Divergent ridges/rifts draw passive warm asthenosphere upward along linear spreading axes.
                const double lithosphereChannelRatio = std::clamp(
                    columns.lithosphereThicknessMeters[cellIndex] / std::max(convectionDepthMeters, 1000.0), 0.01, 0.5);
                if (plateDivergence < 0.0) {
                    const double slabLoad = columns.slabPullLoadKilogramsPerSquareMeter[cellIndex];
                    if (slabLoad > 0.0) {
                        const double slabSubductionWeight = slabLoad / (slabLoad + 1.0e6);
                        const double slabMeanDeficitKelvin =
                            0.5 * std::max(0.0, currentTemperature - columns.surfaceTemperatureKelvin[cellIndex]);
                        const double thermalContrastRatio =
                            std::clamp(slabMeanDeficitKelvin / std::max(plumeExcessKelvin, 10.0), 0.5, 6.0);
                        coolRate += std::abs(plateDivergence) * lithosphereChannelRatio * slabSubductionWeight *
                                    thermalContrastRatio * (1.0 - blanketingFactor);
                    }
                } else if (plateDivergence > 0.0) {
                    warmRate += 2.0 * plateDivergence * lithosphereChannelRatio;
                }

                const double combinedRate = warmRate + coolRate;
                if (combinedRate > 0.0) {
                    const double effectiveTarget =
                        meanMantleTemperature + plumeExcessKelvin * ((warmRate - coolRate) / combinedRate);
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
