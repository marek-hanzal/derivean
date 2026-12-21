#include "column-mantle/fn/EvolveColumnMantle.hpp"

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-mantle/fn/ScreenedHelmholtzSolver.hpp"
#include "column-mantle/fn/TransportMantleEnergy.hpp"
#include "column-tectonics/fn/CompactTectonicsGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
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

void evaluatePoloidalMantleVelocityAndTraction(
    planetColumns::PlanetColumns& columns, const columnTectonics::CompactTectonicsGeometry& compactGeometry,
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
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    const auto compactGeometry = columnTectonics::acquireCompactTectonicsGeometry(grid);

    thread_local MantleEvolutionScratch evolutionScratch{};
    auto& chunkWeightedTemperature = evolutionScratch.chunkWeightedTemperature;
    auto& chunkSolidAngle = evolutionScratch.chunkSolidAngle;
    auto& temperatureAnomalyKelvin = evolutionScratch.temperatureAnomalyKelvin;
    auto& mantleVelocity3d = evolutionScratch.mantleVelocity3d;
    auto& chunkMaximumVelocity = evolutionScratch.chunkMaximumVelocity;
    auto& chunkMaximumTraction = evolutionScratch.chunkMaximumTraction;

    // 1. Compute solid-angle-weighted mean mantle temperature and zero-mean thermal buoyancy anomaly.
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

    // 2. Solve screened Helmholtz buoyancy potential Phi_m at whole-mantle convection wavelength l_conv =
    // 0.45*D_mantle.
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
        solveScreenedHelmholtzScalar(grid, smoothingLengthMeters, temperatureAnomalyKelvin, smoothedPotentialKelvin,
                                     hasWarmStartPotential, workQueue);
    if (cancellation.stop_requested()) {
        return std::unexpected("Column mantle evolution cancelled");
    }

    // 3. Evaluate closed-cell overturning poloidal mantle velocity v_m = -C_vel * grad_s(Phi_m) and basal traction.
    const double meanViscosityPascalSeconds = computeUpperMantleViscosityPascalSeconds(meanMantleTemperature);
    const double stokesVelocityFactor = (planetColumns::referenceMantleDensityKilogramsPerCubicMeter *
                                         columns.parameters.surfaceGravityMetersPerSecondSquared *
                                         planetColumns::mantleThermalExpansionCoefficientPerKelvin *
                                         convectionDepthMeters * convectionDepthMeters * convectionDepthMeters) /
                                        (stokesChannelFlowGeometricFactor * meanViscosityPascalSeconds);

    mantleVelocity3d.resize(cellCount);
    evaluatePoloidalMantleVelocityAndTraction(columns, *compactGeometry, smoothedPotentialKelvin, stokesVelocityFactor,
                                              &mantleVelocity3d, chunkMaximumVelocity, chunkMaximumTraction, nullptr,
                                              workQueue);

    // 4. Strictly zero-sum lateral mantle advection, implicit eddy diffusion, CMB overturning, and Wilson cycle.
    transportMantleThermalEnergy(columns, mantleVelocity3d, meanMantleTemperature, mantleDepthMeters,
                                 convectionDepthMeters, stokesVelocityFactor, durationSeconds, summary, workQueue);

    // 5. Refresh poloidal mantle velocity from post-transport T_m (warm-started from pre-transport Phi_m).
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                temperatureAnomalyKelvin[cellIndex] =
                    columns.mantleTemperatureKelvin[cellIndex] - meanMantleTemperature;
            }
        });
    static_cast<void>(solveScreenedHelmholtzScalar(grid, smoothingLengthMeters, temperatureAnomalyKelvin,
                                                   smoothedPotentialKelvin, true, workQueue));
    evaluatePoloidalMantleVelocityAndTraction(columns, *compactGeometry, smoothedPotentialKelvin, stokesVelocityFactor,
                                              nullptr, chunkMaximumVelocity, chunkMaximumTraction, &summary, workQueue);
    return summary;
}

} // namespace derivean::simulation::columnMantle
