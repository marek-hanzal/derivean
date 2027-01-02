#include "column-mantle/fn/EvolveColumnMantle.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-mantle/fn/EvaluatePoloidalMantleFlow.hpp"
#include "column-mantle/fn/TransportMantleEnergy.hpp"
#include "column-mantle/schema/MantleEvolutionScratch.hpp"
#include "planet-columns/fn/ColumnMechanicalEnergy.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnMantle {
namespace {

struct MantleValidationAndQuickScan {
    std::uint8_t invalidMass = 0U;
    std::uint8_t invalidEnergy = 0U;
    std::uint8_t hasInitializedVelocity = 0U;
    std::uint8_t hasMoltenSurface = 0U;
    double maximumVelocityMetersPerSecond = 0.0;
    double maximumBasalTractionPascals = 0.0;
};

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

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    constexpr double quasiStaticDayTimeThresholdSeconds = 10.0 * chronology::secondsPerJulianYear;
    const bool candidateDayTimeQuasiStatic = (durationSeconds <= quasiStaticDayTimeThresholdSeconds) &&
                                             (columns.mantleBuoyancyPotentialKelvin.size() == cellCount) &&
                                             (columns.mantleVelocityEastMetersPerSecond.size() == cellCount) &&
                                             (columns.mantleVelocityNorthMetersPerSecond.size() == cellCount) &&
                                             (columns.plateVelocityEastMetersPerSecond.size() == cellCount) &&
                                             (columns.plateVelocityNorthMetersPerSecond.size() == cellCount) &&
                                             (columns.surfaceLiquidFraction.size() == cellCount);

    // Parallel validation fused with Day-Time quasi-static eligibility and summary check (eliminates serial scan).
    planetColumns::DeterministicChunkBuffer<MantleValidationAndQuickScan> chunkScans(chunkCount);
    MantleValidationAndQuickScan* scanPointer = chunkScans.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            MantleValidationAndQuickScan local{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double mantleMassKilograms = columns.mantleMassKilograms[cellIndex];
                const double mantleInternalEnergyJoules = columns.mantleInternalEnergyJoules[cellIndex];
                if (!std::isfinite(mantleMassKilograms) || mantleMassKilograms < 0.0) {
                    local.invalidMass = 1U;
                    break;
                }
                if (!std::isfinite(mantleInternalEnergyJoules) || mantleInternalEnergyJoules < 0.0) {
                    local.invalidEnergy = 1U;
                    break;
                }
                if (candidateDayTimeQuasiStatic) {
                    if (columns.surfaceLiquidFraction[cellIndex] > 0.0) {
                        local.hasMoltenSurface = 1U;
                    }
                    const double velocityEast = columns.mantleVelocityEastMetersPerSecond[cellIndex];
                    const double velocityNorth = columns.mantleVelocityNorthMetersPerSecond[cellIndex];
                    if (velocityEast != 0.0 || velocityNorth != 0.0) {
                        local.hasInitializedVelocity = 1U;
                        const double speed = std::sqrt(velocityEast * velocityEast + velocityNorth * velocityNorth);
                        local.maximumVelocityMetersPerSecond = std::max(local.maximumVelocityMetersPerSecond, speed);
                        const double effectiveViscosity =
                            computeEffectiveChannelViscosityPascalSeconds(columns.mantleTemperatureKelvin[cellIndex]);
                        const double tractionFactor =
                            (asthenosphereViscosityRatio * effectiveViscosity) / asthenosphereChannelThicknessMeters;
                        const double tractionEast =
                            tractionFactor * (velocityEast - columns.plateVelocityEastMetersPerSecond[cellIndex]);
                        const double tractionNorth =
                            tractionFactor * (velocityNorth - columns.plateVelocityNorthMetersPerSecond[cellIndex]);
                        local.maximumBasalTractionPascals =
                            std::max(local.maximumBasalTractionPascals,
                                     std::sqrt(tractionEast * tractionEast + tractionNorth * tractionNorth));
                    }
                }
            }
            scanPointer[chunkIndex] = local;
        });

    bool hasInitializedVelocity = false;
    bool hasMoltenSurface = false;
    double quasiStaticMaxVelocity = 0.0;
    double quasiStaticMaxTraction = 0.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        if (scanPointer[chunkIndex].invalidMass != 0U) {
            return std::unexpected("Column mantle evolution requires finite non-negative mantle mass");
        }
        if (scanPointer[chunkIndex].invalidEnergy != 0U) {
            return std::unexpected("Column mantle evolution requires finite non-negative mantle internal energy");
        }
        hasInitializedVelocity = hasInitializedVelocity || (scanPointer[chunkIndex].hasInitializedVelocity != 0U);
        hasMoltenSurface = hasMoltenSurface || (scanPointer[chunkIndex].hasMoltenSurface != 0U);
        quasiStaticMaxVelocity =
            std::max(quasiStaticMaxVelocity, scanPointer[chunkIndex].maximumVelocityMetersPerSecond);
        quasiStaticMaxTraction = std::max(quasiStaticMaxTraction, scanPointer[chunkIndex].maximumBasalTractionPascals);
    }

    // On quasi-static Day-Time intervals (<= 10 yr) over a solid lid with initialized velocities, upper-mantle
    // convective displacement is < 0.3 m across >= 100 km cells (CFL < 1e-6); skip all 4 Helmholtz solves cleanly.
    if (candidateDayTimeQuasiStatic && hasInitializedVelocity && !hasMoltenSurface) {
        ColumnMantleStepSummary summary{};
        summary.maximumMantleVelocityMetersPerSecond = quasiStaticMaxVelocity;
        summary.maximumBasalTractionPascals = quasiStaticMaxTraction;
        return summary;
    }

    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    planetColumns::ColumnMechanicalEnergyCapture mechanicalCapture(columns, workQueue);

    thread_local scratchMemory::ManagedThreadLocalScratch<MantleEvolutionScratch> evolutionScratchHolder{};
    MantleEvolutionScratch& evolutionScratch = evolutionScratchHolder.get();
    scratchMemory::ScopedPooledWorkspace<MantleEvolutionScratch> pooledEvolutionScratch(evolutionScratch, cellCount);
    auto& chunkWeightedTemperature = evolutionScratch.chunkWeightedTemperature;
    auto& chunkSolidAngle = evolutionScratch.chunkSolidAngle;
    auto& temperatureAnomalyKelvin = evolutionScratch.temperatureAnomalyKelvin;
    auto& mantleVelocityVectors = evolutionScratch.mantleVelocityVectors;
    auto& chunkMaximumVelocity = evolutionScratch.chunkMaximumVelocity;
    auto& chunkMaximumTraction = evolutionScratch.chunkMaximumTraction;

    // 1. Compute solid-angle-weighted mean mantle temperature and zero-mean thermal buoyancy anomaly.
    const double meanMantleTemperature = detail::computeMantleTemperatureMeanAndAnomaly(
        columns, chunkSize, chunkCount, chunkWeightedTemperature, chunkSolidAngle, temperatureAnomalyKelvin, workQueue);

    // 2. Solve screened Helmholtz buoyancy potential Phi_m at channel-scale convection wavelength l_conv =
    //    wholeMantleSmoothingDepthRatio * D_mantle (0.34 * D_mantle).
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

    // 3. Evaluate closed-cell no-slip-lid (1/96) Ra^(2/3) poloidal mantle velocity v_m = -C_vel(T_m) * grad_s(Phi_m).
    const double referenceStokesVelocityFactor =
        detail::computeStokesVelocityFactor(columns, meanMantleTemperature, convectionDepthMeters);

    mantleVelocityVectors.resize(cellCount);
    detail::evaluatePoloidalMantleVelocityAndTraction(columns, *compactGeometry, smoothedPotentialKelvin,
                                                      convectionDepthMeters, &mantleVelocityVectors,
                                                      chunkMaximumVelocity, chunkMaximumTraction, nullptr, workQueue);

    // 4. Strictly conservative local lateral advection, 2-layer overturning, margin blanketing, and diffusion.
    transportMantleThermalEnergy(columns, mantleVelocityVectors, mantleDepthMeters, convectionDepthMeters,
                                 referenceStokesVelocityFactor, durationSeconds, summary, workQueue);

    // 5. Refresh poloidal mantle velocity and basal traction from post-transport T_m using recomputed mean T_m.
    static_cast<void>(detail::computeMantleTemperatureMeanAndAnomaly(columns, chunkSize, chunkCount,
                                                                     chunkWeightedTemperature, chunkSolidAngle,
                                                                     temperatureAnomalyKelvin, workQueue));
    static_cast<void>(sphericalMultigrid::solveScreenedHelmholtzScalar(
        grid, smoothingLengthMeters, temperatureAnomalyKelvin, smoothedPotentialKelvin, true, workQueue));
    detail::evaluatePoloidalMantleVelocityAndTraction(columns, *compactGeometry, smoothedPotentialKelvin,
                                                      convectionDepthMeters, nullptr, chunkMaximumVelocity,
                                                      chunkMaximumTraction, &summary, workQueue);
    planetColumns::reconcileColumnMechanicalEnergy(columns, mechanicalCapture, workQueue);
    return summary;
}

} // namespace derivean::simulation::columnMantle
