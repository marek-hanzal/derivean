#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnTectonics {

// Pure Archimedes negative buoyancy load of a lithospheric column relative to underlying asthenosphere [kg/m^2]
// (Cloos 1993; Turcotte & Schubert 2014 Ch. 6):
//   B_slab = max(0, 0.5*rho_m*alpha_V*(T_m - T_s)*H_L - (rho_m - rho_b)*H_b - (rho_m - rho_f)*H_f - dRho_k*H_k)
// Young hot oceanic crust and buoyant felsic continents naturally yield 0 (never subduct); cold mature oceanic
// lithosphere yields positive negative-buoyancy load (> 0 kg/m^2) driving subduction slab pull.
[[nodiscard]] inline double computeColumnNegativeBuoyancyKilogramsPerSquareMeter(
    const planetColumns::PlanetColumns& columns, std::uint32_t columnIndex) noexcept {
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double alpha = planetColumns::mantleThermalExpansionCoefficientPerKelvin;
    const double coolingContrast =
        std::max(0.0, columns.mantleTemperatureKelvin[columnIndex] - columns.surfaceTemperatureKelvin[columnIndex]);
    const double thermalExcessLoad =
        0.5 * mantleDensity * alpha * coolingContrast * columns.lithosphereThicknessMeters[columnIndex];
    const double basaltBuoyancy = (mantleDensity - planetColumns::referenceBasaltDensityKilogramsPerCubicMeter) *
                                  columns.basaltThicknessMeters[columnIndex];
    const double felsicBuoyancy = (mantleDensity - planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) *
                                  columns.felsicThicknessMeters[columnIndex];
    const double keelBuoyancy = planetColumns::cratonicKeelDensityDeficitKilogramsPerCubicMeter *
                                columns.cratonicKeelThicknessMeters[columnIndex];
    return std::max(0.0, thermalExcessLoad - basaltBuoyancy - felsicBuoyancy - keelBuoyancy);
}

// Compute trench-directed slab-pull body force b_slab [N] on each negatively buoyant column bordering a damaged
// subduction boundary (smoothly weighted by edgeDamage^2 and positive buoyancy contrast across the boundary).
inline void computeSlabPullForces(planetColumns::PlanetColumns& columns,
                                  std::vector<core::Vector3Double>& outSlabPullForcesNewtons,
                                  double& outMaximumSlabPullLoad) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    outSlabPullForcesNewtons.assign(cellCount, core::Vector3Double{});
    outMaximumSlabPullLoad = 0.0;

    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;
    const double mantleDepth = std::max(1000.0, columns.parameters.referenceRadiusMeters - columns.core.radiusMeters);
    const double effectiveSlabLength = std::min(referenceSubductedSlabLengthMeters, 0.20 * mantleDepth);

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double load = computeColumnNegativeBuoyancyKilogramsPerSquareMeter(columns, cellIndex);
        columns.slabPullLoadKilogramsPerSquareMeter[cellIndex] = load;
        outMaximumSlabPullLoad = std::max(outMaximumSlabPullLoad, load);
    }

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double loadSelf = columns.slabPullLoadKilogramsPerSquareMeter[cellIndex];
        if (!(loadSelf > 1.0)) {
            columns.slabPullDirectionEast[cellIndex] = 0.0;
            columns.slabPullDirectionNorth[cellIndex] = 0.0;
            continue;
        }

        core::Vector3Double pullForce{};
        const double elevationSelf = columns.elevationMeters[cellIndex];
        const core::Vector3Double mantleVelocitySelf = core::addVectors(
            core::scaleVector(grid.cellEastTangents[cellIndex], columns.mantleVelocityEastMetersPerSecond[cellIndex]),
            core::scaleVector(grid.cellNorthTangents[cellIndex],
                              columns.mantleVelocityNorthMetersPerSecond[cellIndex]));
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const double damage = columns.edgeDamage[edgeIndex];
            if (!(damage > 1.0e-3)) {
                continue;
            }
            const auto& edge = grid.edges[edgeIndex];
            const bool isFirst = (edge.firstCellIndex == cellIndex);
            const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
            const auto& tangent = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;

            // Dense oceanic lithosphere subducts beneath a less dense/higher overriding plate or into an active
            // mantle-downwelling convergence zone (breaks all-oceanic symmetry cleanly while staying 0 on Seed 0).
            const double buoyancyAdvantage =
                std::max(0.0, loadSelf - columns.slabPullLoadKilogramsPerSquareMeter[neighborIndex]);
            const double elevationAdvantage = std::max(0.0, columns.elevationMeters[neighborIndex] - elevationSelf);
            const double mantleTowardTrench = std::max(0.0, core::computeDotProduct(mantleVelocitySelf, tangent));
            const double overridingFactor =
                std::clamp(buoyancyAdvantage / std::max(loadSelf, 1.0) +
                               elevationAdvantage / oceanicBathymetryContrastScaleMeters +
                               mantleTowardTrench / mantleConvergenceSymmetryVelocityMetersPerSecond,
                           0.0, 1.0);
            const double weight = (damage * damage) * overridingFactor;
            if (weight > 0.0) {
                // Exact slab-pull force [N] = efficiency * weight * B_slab [kg/m^2] * g [m/s^2] * L_slab [m] * L_e [m].
                const double slabForceNewtons = slabPullTransmissionEfficiency * weight * loadSelf * gravity *
                                                effectiveSlabLength * edge.edgeLengthMeters;
                pullForce = core::addVectors(pullForce, core::scaleVector(tangent, slabForceNewtons));
            }
        }

        const auto& normal = grid.cellDirections[cellIndex];
        pullForce =
            core::subtractVectors(pullForce, core::scaleVector(normal, core::computeDotProduct(pullForce, normal)));
        outSlabPullForcesNewtons[cellIndex] = pullForce;

        const double pullMagnitude = core::computeVectorLength(pullForce);
        if (pullMagnitude > 1.0e-6) {
            const core::Vector3Double unitPull = core::scaleVector(pullForce, 1.0 / pullMagnitude);
            columns.slabPullDirectionEast[cellIndex] =
                core::computeDotProduct(unitPull, grid.cellEastTangents[cellIndex]);
            columns.slabPullDirectionNorth[cellIndex] =
                core::computeDotProduct(unitPull, grid.cellNorthTangents[cellIndex]);
        } else {
            columns.slabPullDirectionEast[cellIndex] = 0.0;
            columns.slabPullDirectionNorth[cellIndex] = 0.0;
        }
    }
}

} // namespace derivean::simulation::columnTectonics
