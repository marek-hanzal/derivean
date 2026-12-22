#include "column-mantle/fn/EvolveColumnMantle.hpp"

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-mantle/fn/EvaluatePoloidalMantleFlow.hpp"
#include "column-mantle/fn/TransportMantleEnergy.hpp"
#include "column-mantle/schema/MantleEvolutionScratch.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnMantle {

std::expected<ColumnMantleStepSummary, std::string> evolveColumnMantle(planetColumns::PlanetColumns& columns,
                                                                       const time::PhysicalInterval& interval,
                                                                       std::stop_token cancellation,
                                                                       core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column mantle evolution requires initialized PlanetColumns");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column mantle evolution requires a positive step duration");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Column mantle evolution cancelled");
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    if (columns.mantleMassKilograms.size() != cellCount || columns.mantleInternalEnergyJoules.size() != cellCount) {
        return std::unexpected("Column mantle evolution requires mantle mass and internal energy per column");
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double mantleMassKilograms = columns.mantleMassKilograms[cellIndex];
        const double mantleInternalEnergyJoules = columns.mantleInternalEnergyJoules[cellIndex];
        if (!std::isfinite(mantleMassKilograms) || mantleMassKilograms < 0.0) {
            return std::unexpected("Column mantle evolution requires finite non-negative mantle mass");
        }
        if (!std::isfinite(mantleInternalEnergyJoules) || mantleInternalEnergyJoules < 0.0) {
            return std::unexpected("Column mantle evolution requires finite non-negative mantle internal energy");
        }
    }
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);

    thread_local MantleEvolutionScratch evolutionScratch{};
    auto& chunkWeightedTemperature = evolutionScratch.chunkWeightedTemperature;
    auto& chunkSolidAngle = evolutionScratch.chunkSolidAngle;
    auto& temperatureAnomalyKelvin = evolutionScratch.temperatureAnomalyKelvin;
    auto& mantleVelocityVectors = evolutionScratch.mantleVelocityVectors;
    auto& chunkMaximumVelocity = evolutionScratch.chunkMaximumVelocity;
    auto& chunkMaximumTraction = evolutionScratch.chunkMaximumTraction;

    // 1. Compute solid-angle-weighted mean mantle temperature and zero-mean thermal buoyancy anomaly.
    const double meanMantleTemperature = detail::computeMantleTemperatureMeanAndAnomaly(
        columns, chunkSize, chunkCount, chunkWeightedTemperature, chunkSolidAngle, temperatureAnomalyKelvin, workQueue);

    // 2. Solve screened Helmholtz buoyancy potential Phi_m at whole-mantle convection wavelength l_conv =
    //    0.60 * D_mantle.
    const double mantleDepthMeters =
        std::max(1000.0, columns.parameters.referenceRadiusMeters - columns.core.radiusMeters);
    const double convectionDepthMeters = std::min(referenceUpperMantleConvectionDepthMeters,
                                                  maximumMantleDepthFractionForUpperChannel * mantleDepthMeters);
    const double smoothingLengthMeters = wholeMantleSmoothingDepthRatio * mantleDepthMeters;

    const bool hasWarmStartPotential = (columns.mantleBuoyancyPotentialKelvin.size() == cellCount);
    if (!hasWarmStartPotential) {
        columns.mantleBuoyancyPotentialKelvin.assign(cellCount, 0.0);
    }
    auto& smoothedPotentialKelvin = columns.mantleBuoyancyPotentialKelvin;

    ColumnMantleStepSummary summary{};
    summary.helmholtzIterations =
        sphericalMultigrid::solveScreenedHelmholtzScalar(grid, smoothingLengthMeters, temperatureAnomalyKelvin,
                                                         smoothedPotentialKelvin, hasWarmStartPotential, workQueue);
    if (cancellation.stop_requested()) {
        return std::unexpected("Column mantle evolution cancelled");
    }

    // 3. Evaluate closed-cell no-slip-lid (1/96) Ra^(2/3) poloidal mantle velocity v_m = -C_vel * grad_s(Phi_m).
    const double stokesVelocityFactor =
        detail::computeStokesVelocityFactor(columns, meanMantleTemperature, convectionDepthMeters);

    mantleVelocityVectors.resize(cellCount);
    detail::evaluatePoloidalMantleVelocityAndTraction(columns, *compactGeometry, smoothedPotentialKelvin,
                                                      stokesVelocityFactor, &mantleVelocityVectors,
                                                      chunkMaximumVelocity, chunkMaximumTraction, nullptr, workQueue);

    // 4. Strictly conservative lateral mantle energy advection, vertical overturning, and mass-weighted diffusion.
    transportMantleThermalEnergy(columns, mantleVelocityVectors, mantleDepthMeters, convectionDepthMeters,
                                 stokesVelocityFactor, durationSeconds, summary, workQueue);

    // 5. Refresh poloidal mantle velocity and basal traction from post-transport T_m using recomputed mean T_m.
    const double postTransportMeanMantleTemperature = detail::computeMantleTemperatureMeanAndAnomaly(
        columns, chunkSize, chunkCount, chunkWeightedTemperature, chunkSolidAngle, temperatureAnomalyKelvin, workQueue);
    const double postTransportStokesVelocityFactor =
        detail::computeStokesVelocityFactor(columns, postTransportMeanMantleTemperature, convectionDepthMeters);
    static_cast<void>(sphericalMultigrid::solveScreenedHelmholtzScalar(
        grid, smoothingLengthMeters, temperatureAnomalyKelvin, smoothedPotentialKelvin, true, workQueue));
    detail::evaluatePoloidalMantleVelocityAndTraction(columns, *compactGeometry, smoothedPotentialKelvin,
                                                      postTransportStokesVelocityFactor, nullptr, chunkMaximumVelocity,
                                                      chunkMaximumTraction, &summary, workQueue);
    return summary;
}

} // namespace derivean::simulation::columnMantle
