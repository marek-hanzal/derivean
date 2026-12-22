// Cohesive parallel upper-mantle convection evolution entry point (274 lines): computes solid-angle-weighted thermal
// anomalies, solves screened Helmholtz buoyancy potential, evaluates 1/96 no-slip-lid Ra^(2/3) poloidal velocity and
// Couette basal traction, and orchestrates strictly conservative mantle energy transport with post-transport refresh.
#include "column-mantle/fn/EvolveColumnMantle.hpp"

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-mantle/fn/TransportMantleEnergy.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnMantle {
namespace {

struct MantleEvolutionScratch {
    std::vector<double> chunkWeightedTemperature;
    std::vector<double> chunkSolidAngle;
    std::vector<double> temperatureAnomalyKelvin;
    std::vector<core::Vector3Double> mantleVelocity3d;
    std::vector<double> chunkMaximumVelocity;
    std::vector<double> chunkMaximumTraction;
};

[[nodiscard]] double computeMantleTemperatureMeanAndAnomaly(const planetColumns::PlanetColumns& columns,
                                                            std::size_t chunkSize, std::size_t chunkCount,
                                                            std::vector<double>& chunkWeightedTemperature,
                                                            std::vector<double>& chunkSolidAngle,
                                                            std::vector<double>& temperatureAnomalyKelvin,
                                                            core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    chunkWeightedTemperature.resize(chunkCount);
    chunkSolidAngle.resize(chunkCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localTemperature{};
            world::CompensatedSum localSolidAngle{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
                world::accumulate(localTemperature, solidAngle * columns.mantleTemperatureKelvin[cellIndex]);
                world::accumulate(localSolidAngle, solidAngle);
            }
            chunkWeightedTemperature[chunkIndex] = world::combined(localTemperature);
            chunkSolidAngle[chunkIndex] = world::combined(localSolidAngle);
        });
    const double totalSolidAngle = std::max(planetColumns::sumDeterministicChunkTotals(chunkSolidAngle), 1.0e-12);
    const double meanMantleTemperature =
        planetColumns::sumDeterministicChunkTotals(chunkWeightedTemperature) / totalSolidAngle;

    temperatureAnomalyKelvin.resize(cellCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                temperatureAnomalyKelvin[cellIndex] =
                    columns.mantleTemperatureKelvin[cellIndex] - meanMantleTemperature;
            }
        });
    return meanMantleTemperature;
}

// Boundary-layer Ra^(2/3) convective channel velocity factor (Turcotte & Schubert 2014 Ch. 6 Eq. 6.369) paired with
// exact no-slip-lid / free-slip-base 1/96 overturning channel geometry: equals linear Stokes scaling at the 1600 K
// reference viscosity (3.5e20 Pa*s) while scaling as eta^(-2/3) across hot Archean mantle softening.
[[nodiscard]] double computeStokesVelocityFactor(const planetColumns::PlanetColumns& columns,
                                                 double meanMantleTemperatureKelvin,
                                                 double convectionDepthMeters) noexcept {
    const double effectiveChannelViscosityPascalSeconds =
        computeEffectiveChannelViscosityPascalSeconds(meanMantleTemperatureKelvin);
    const double surfaceGravityMetersPerSecondSquared =
        std::max(0.0, columns.parameters.surfaceGravityMetersPerSecondSquared);
    return (planetColumns::referenceMantleDensityKilogramsPerCubicMeter * surfaceGravityMetersPerSecondSquared *
            planetColumns::mantleThermalExpansionCoefficientPerKelvin * convectionDepthMeters * convectionDepthMeters *
            convectionDepthMeters) /
           (stokesChannelFlowGeometricFactor * effectiveChannelViscosityPascalSeconds);
}

void evaluatePoloidalMantleVelocityAndTraction(
    planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    std::span<const double> smoothedPotentialKelvin, double stokesVelocityFactor,
    std::vector<core::Vector3Double>* outMantleVelocity3d, std::vector<double>& chunkMaximumVelocity,
    std::vector<double>& chunkMaximumTraction, ColumnMantleStepSummary* summaryOut, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    const bool computeTractionAndSummary = (summaryOut != nullptr);
    if (computeTractionAndSummary) {
        chunkMaximumVelocity.assign(chunkCount, 0.0);
        chunkMaximumTraction.assign(chunkCount, 0.0);
    }

    const std::uint32_t* incidentNeighbors = compactGeometry.cellIncidentNeighbors.data();
    const core::Vector3Double* halfLengthTangents = compactGeometry.cellGradientHalfLengthTangents.data();
    const double* inverseAreas = grid.cellInverseAreasPerSquareMeter.data();
    const bool hasInverseAreas = grid.cellInverseAreasPerSquareMeter.size() == cellCount;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumVelocity = 0.0;
            double localMaximumTraction = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double inverseArea = hasInverseAreas
                                               ? inverseAreas[cellIndex]
                                               : (1.0 / std::max(grid.cellAreasSquareMeters[cellIndex], 1.0));
                const double potentialSelf = smoothedPotentialKelvin[cellIndex];
                const std::size_t baseSlot = cellIndex * 6U;
                core::Vector3Double gradient{};
                for (std::uint8_t slot = 0U; slot < 6U; ++slot) {
                    const double deltaPotential =
                        smoothedPotentialKelvin[incidentNeighbors[baseSlot + slot]] - potentialSelf;
                    const auto& halfTangent = halfLengthTangents[baseSlot + slot];
                    gradient.coordinateX += halfTangent.coordinateX * deltaPotential;
                    gradient.coordinateY += halfTangent.coordinateY * deltaPotential;
                    gradient.coordinateZ += halfTangent.coordinateZ * deltaPotential;
                }
                gradient = core::scaleVector(gradient, inverseArea);
                const auto& normal = grid.cellDirections[cellIndex];
                gradient = core::subtractVectors(gradient,
                                                 core::scaleVector(normal, core::computeDotProduct(gradient, normal)));

                // Hot plumes (higher Phi_m) diverge outward down the gradient (-grad Phi_m).
                const core::Vector3Double velocity = core::scaleVector(gradient, -stokesVelocityFactor);
                if (outMantleVelocity3d != nullptr) {
                    (*outMantleVelocity3d)[cellIndex] = velocity;
                }
                if (!computeTractionAndSummary) {
                    continue;
                }

                const double velocityEast = core::computeDotProduct(velocity, grid.cellEastTangents[cellIndex]);
                const double velocityNorth = core::computeDotProduct(velocity, grid.cellNorthTangents[cellIndex]);
                columns.mantleVelocityEastMetersPerSecond[cellIndex] = velocityEast;
                columns.mantleVelocityNorthMetersPerSecond[cellIndex] = velocityNorth;
                localMaximumVelocity = std::max(localMaximumVelocity,
                                                std::sqrt(velocityEast * velocityEast + velocityNorth * velocityNorth));

                const double localAsthenosphereViscosity =
                    computeAsthenosphereViscosityPascalSeconds(columns.mantleTemperatureKelvin[cellIndex]);
                const double tractionFactor = localAsthenosphereViscosity / asthenosphereChannelThicknessMeters;
                const double tractionEast =
                    tractionFactor * (velocityEast - columns.plateVelocityEastMetersPerSecond[cellIndex]);
                const double tractionNorth =
                    tractionFactor * (velocityNorth - columns.plateVelocityNorthMetersPerSecond[cellIndex]);
                columns.basalTractionEastPascals[cellIndex] = tractionEast;
                columns.basalTractionNorthPascals[cellIndex] = tractionNorth;
                localMaximumTraction = std::max(localMaximumTraction,
                                                std::sqrt(tractionEast * tractionEast + tractionNorth * tractionNorth));
            }
            if (computeTractionAndSummary) {
                chunkMaximumVelocity[chunkIndex] = localMaximumVelocity;
                chunkMaximumTraction[chunkIndex] = localMaximumTraction;
            }
        });

    if (computeTractionAndSummary) {
        summaryOut->maximumMantleVelocityMetersPerSecond = 0.0;
        summaryOut->maximumBasalTractionPascals = 0.0;
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            summaryOut->maximumMantleVelocityMetersPerSecond =
                std::max(summaryOut->maximumMantleVelocityMetersPerSecond, chunkMaximumVelocity[chunkIndex]);
            summaryOut->maximumBasalTractionPascals =
                std::max(summaryOut->maximumBasalTractionPascals, chunkMaximumTraction[chunkIndex]);
        }
    }
}

} // namespace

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
    auto& mantleVelocity3d = evolutionScratch.mantleVelocity3d;
    auto& chunkMaximumVelocity = evolutionScratch.chunkMaximumVelocity;
    auto& chunkMaximumTraction = evolutionScratch.chunkMaximumTraction;

    // 1. Compute solid-angle-weighted mean mantle temperature and zero-mean thermal buoyancy anomaly.
    const double meanMantleTemperature = computeMantleTemperatureMeanAndAnomaly(
        columns, chunkSize, chunkCount, chunkWeightedTemperature, chunkSolidAngle, temperatureAnomalyKelvin, workQueue);

    // 2. Solve screened Helmholtz buoyancy potential Phi_m at whole-mantle convection wavelength l_conv =
    // 0.60*D_mantle.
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
        computeStokesVelocityFactor(columns, meanMantleTemperature, convectionDepthMeters);

    mantleVelocity3d.resize(cellCount);
    evaluatePoloidalMantleVelocityAndTraction(columns, *compactGeometry, smoothedPotentialKelvin, stokesVelocityFactor,
                                              &mantleVelocity3d, chunkMaximumVelocity, chunkMaximumTraction, nullptr,
                                              workQueue);

    // 4. Strictly conservative lateral mantle energy advection, vertical overturning, and mass-weighted diffusion.
    transportMantleThermalEnergy(columns, mantleVelocity3d, mantleDepthMeters, convectionDepthMeters,
                                 stokesVelocityFactor, durationSeconds, summary, workQueue);

    // 5. Refresh poloidal mantle velocity and basal traction from post-transport T_m using recomputed mean T_m.
    const double postTransportMeanMantleTemperature = computeMantleTemperatureMeanAndAnomaly(
        columns, chunkSize, chunkCount, chunkWeightedTemperature, chunkSolidAngle, temperatureAnomalyKelvin, workQueue);
    const double postTransportStokesVelocityFactor =
        computeStokesVelocityFactor(columns, postTransportMeanMantleTemperature, convectionDepthMeters);
    static_cast<void>(sphericalMultigrid::solveScreenedHelmholtzScalar(
        grid, smoothingLengthMeters, temperatureAnomalyKelvin, smoothedPotentialKelvin, true, workQueue));
    evaluatePoloidalMantleVelocityAndTraction(columns, *compactGeometry, smoothedPotentialKelvin,
                                              postTransportStokesVelocityFactor, nullptr, chunkMaximumVelocity,
                                              chunkMaximumTraction, &summary, workQueue);
    return summary;
}

} // namespace derivean::simulation::columnMantle
