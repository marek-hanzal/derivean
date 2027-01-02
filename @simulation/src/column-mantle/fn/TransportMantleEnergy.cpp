#include "column-mantle/fn/TransportMantleEnergy.hpp"

#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-mantle/fn/MantleEnergyTransportSteps.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnMantle {
namespace {

[[nodiscard]] MantleAdvectionContext initializeMantleTransportContext(
    const planetColumns::PlanetColumns& columns, std::span<const core::Vector3Double> mantleVelocityVectors,
    double mantleDepthMeters, double convectionDepthMeters, double stokesVelocityFactor,
    MantleTransportWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const double mantleSpecificHeat = planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin;

    MantleAdvectionContext context{};
    context.upperChannelEnergyFraction = std::clamp(convectionDepthMeters / mantleDepthMeters, 0.05, 1.0);
    context.cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    context.edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    context.cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, context.cellChunkSize);

    workspace.chunkVelocitySquaredSums.resize(context.cellChunkCount);
    workspace.chunkSolidAngleSums.resize(context.cellChunkCount);
    workspace.chunkSurfaceTemperatureSums.resize(context.cellChunkCount);
    workspace.chunkMantleMassSums.resize(context.cellChunkCount);
    workspace.chunkMantleEnergySums.resize(context.cellChunkCount);
    workspace.chunkSurfaceAreaSums.resize(context.cellChunkCount);
    workspace.plateVelocityVectorsMetersPerSecond.resize(cellCount);
    workspace.specificEnthalpyJoulesPerKilogram.resize(cellCount);

    planetColumns::dispatchDeterministicChunks(
        cellCount, context.cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localVelocitySquared{};
            world::CompensatedSum localSolidAngle{};
            world::CompensatedSum localSurfaceTemperature{};
            world::CompensatedSum localMantleMass{};
            world::CompensatedSum localMantleEnergy{};
            world::CompensatedSum localSurfaceArea{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
                const auto& velocity = mantleVelocityVectors[cellIndex];
                world::accumulate(localVelocitySquared, solidAngle * core::computeDotProduct(velocity, velocity));
                world::accumulate(localSolidAngle, solidAngle);
                world::accumulate(localSurfaceTemperature, solidAngle * columns.surfaceTemperatureKelvin[cellIndex]);

                const double mantleMass = columns.mantleMassKilograms[cellIndex];
                const double mantleEnergy = columns.mantleInternalEnergyJoules[cellIndex];
                world::accumulate(localMantleMass, mantleMass);
                world::accumulate(localMantleEnergy, mantleEnergy);
                world::accumulate(localSurfaceArea, grid.cellAreasSquareMeters[cellIndex]);

                workspace.specificEnthalpyJoulesPerKilogram[cellIndex] =
                    mantleMass > 0.0 ? (mantleEnergy / mantleMass) : 0.0;
                workspace.plateVelocityVectorsMetersPerSecond[cellIndex] =
                    core::addVectors(core::scaleVector(grid.cellEastTangents[cellIndex],
                                                       columns.plateVelocityEastMetersPerSecond[cellIndex]),
                                     core::scaleVector(grid.cellNorthTangents[cellIndex],
                                                       columns.plateVelocityNorthMetersPerSecond[cellIndex]));
            }
            workspace.chunkVelocitySquaredSums[chunkIndex] = world::combined(localVelocitySquared);
            workspace.chunkSolidAngleSums[chunkIndex] = world::combined(localSolidAngle);
            workspace.chunkSurfaceTemperatureSums[chunkIndex] = world::combined(localSurfaceTemperature);
            workspace.chunkMantleMassSums[chunkIndex] = world::combined(localMantleMass);
            workspace.chunkMantleEnergySums[chunkIndex] = world::combined(localMantleEnergy);
            workspace.chunkSurfaceAreaSums[chunkIndex] = world::combined(localSurfaceArea);
        });

    const double totalSolidAngle =
        std::max(planetColumns::sumDeterministicChunkTotals(workspace.chunkSolidAngleSums), 1.0e-12);
    const double totalMantleMass = planetColumns::sumDeterministicChunkTotals(workspace.chunkMantleMassSums);
    const double totalMantleEnergy = planetColumns::sumDeterministicChunkTotals(workspace.chunkMantleEnergySums);
    const double totalSurfaceArea =
        std::max(planetColumns::sumDeterministicChunkTotals(workspace.chunkSurfaceAreaSums), 1.0);
    const double meanSpecificEnthalpyJoulesPerKilogram =
        totalMantleMass > 0.0 ? (totalMantleEnergy / totalMantleMass) : 0.0;
    const double enthalpyMeanMantleTemperatureKelvin =
        planetColumns::invertMantleSpecificEnthalpy(meanSpecificEnthalpyJoulesPerKilogram).temperatureKelvin;
    const double meanSurfaceTemperatureKelvin =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSurfaceTemperatureSums) / totalSolidAngle;

    // Separate CMB-driven bottom-up plume excess from internally heated convective thermal scale so slab cooling,
    // mantle downwelling, and Wilson-cycle continental blanketing remain active when coreSuperadiabaticJump <= 0
    // (dropping identically to 0 K on an isothermal planet with no core superheat).
    const double adiabatExponent =
        std::clamp(planetColumns::mantleAdiabatCompressionReductionFactor *
                       planetColumns::mantleThermalExpansionCoefficientPerKelvin *
                       std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.0) * mantleDepthMeters /
                       mantleSpecificHeat,
                   0.0, 2.5);
    const double lowerMantleAdiabatTemperature = enthalpyMeanMantleTemperatureKelvin * std::exp(adiabatExponent);
    const double superadiabaticCoreBoundaryJumpKelvin =
        std::max(0.0, columns.core.temperatureKelvin - lowerMantleAdiabatTemperature);
    const double bottomPlumeExcessKelvin = coreBoundaryPlumeExcessFraction * superadiabaticCoreBoundaryJumpKelvin;
    const double internalConvectionScaleKelvin =
        internalConvectionTemperatureScaleFraction *
        std::max(0.0, enthalpyMeanMantleTemperatureKelvin - meanSurfaceTemperatureKelvin);

    // True Prandtl mixing-length convective eddy diffusivity kappa_eddy = alpha_eddy * v_rms * D_conv (Tozer 1972;
    // Turcotte & Schubert 2014): maintains temperature-invariant convective Peclet number across hot Archean and
    // modern mantles without erasing Dalton et al. (2014) lateral thermal anomalies.
    const double rootMeanSquareMantleSpeedMetersPerSecond = std::sqrt(std::max(
        0.0, planetColumns::sumDeterministicChunkTotals(workspace.chunkVelocitySquaredSums) / totalSolidAngle));
    const double convectiveMixingDiffusivity =
        eddyThermalDiffusivityMixingFactor * rootMeanSquareMantleSpeedMetersPerSecond * convectionDepthMeters;
    const double effectiveConvectionExcessKelvin = std::max(bottomPlumeExcessKelvin, internalConvectionScaleKelvin);
    const double upwellingReturnExcessKelvin =
        std::max(bottomPlumeExcessKelvin, internalConvectionUpwellingReturnFraction * internalConvectionScaleKelvin);
    // Match linear-stability eddy diffusivity to the actual superadiabatic overturning amplitude so the convective
    // dispersion peak (l = 5..6) and short-wavelength cutoff (l >= 10) remain invariant across both bottom-heated and
    // internally heated regimes instead of collapsing to l = 2..3 during internally heated Archean/Proterozoic epochs.
    const double wholeMantleStabilityDiffusivity =
        wholeMantleLinearStabilityDiffusivityFactor * stokesVelocityFactor * upwellingReturnExcessKelvin;
    const double upwellingTargetEnthalpy = planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(
        enthalpyMeanMantleTemperatureKelvin + upwellingReturnExcessKelvin);
    const double downwellingTargetEnthalpy = planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(
        std::max(1.0, enthalpyMeanMantleTemperatureKelvin - effectiveConvectionExcessKelvin));
    const double downwellingSoftFloorEnthalpy = planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(
        std::max(1.0, enthalpyMeanMantleTemperatureKelvin - 0.55 * effectiveConvectionExcessKelvin));
    const double downwellingHardFloorEnthalpy = planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(
        std::max(1.0, enthalpyMeanMantleTemperatureKelvin - 1.15 * effectiveConvectionExcessKelvin));

    context.totalMantleMassKilograms = totalMantleMass;
    context.meanSpecificEnthalpyJoulesPerKilogram = meanSpecificEnthalpyJoulesPerKilogram;
    context.enthalpyMeanMantleTemperatureKelvin = enthalpyMeanMantleTemperatureKelvin;
    context.meanMantleMassPerSquareMeter = totalMantleMass / totalSurfaceArea;
    context.effectiveConvectionExcessKelvin = effectiveConvectionExcessKelvin;
    context.upwellingReturnExcessKelvin = upwellingReturnExcessKelvin;
    context.upwellingDeltaSpecificEnthalpyJoulesPerKilogram =
        std::max(0.0, upwellingTargetEnthalpy - meanSpecificEnthalpyJoulesPerKilogram);
    context.downwellingTargetSpecificEnthalpyJoulesPerKilogram = downwellingTargetEnthalpy;
    context.downwellingSoftFloorSpecificEnthalpyJoulesPerKilogram = downwellingSoftFloorEnthalpy;
    context.downwellingHardFloorSpecificEnthalpyJoulesPerKilogram = downwellingHardFloorEnthalpy;
    context.lateralDiffusivitySquareMetersPerSecond =
        molecularMantleThermalDiffusivitySquareMetersPerSecond +
        std::max(convectiveMixingDiffusivity, wholeMantleStabilityDiffusivity);
    return context;
}

} // namespace

void transportMantleThermalEnergy(planetColumns::PlanetColumns& columns,
                                  std::span<const core::Vector3Double> mantleVelocityVectors, double mantleDepthMeters,
                                  double convectionDepthMeters, double stokesVelocityFactor, double durationSeconds,
                                  ColumnMantleStepSummary& summary, core::WorkQueue* workQueue) {
    // Reusable heap capacity cache overwritten completely on every transportMantleThermalEnergy call (zero cross-run
    // physical state leakage; borrows pooled vectors across sequential subsystems to minimize peak RAM on L6/L7).
    thread_local scratchMemory::ManagedThreadLocalScratch<MantleTransportWorkspace> transportWorkspaceScratch{};
    MantleTransportWorkspace& transportWorkspace = transportWorkspaceScratch.get();
    scratchMemory::ScopedPooledWorkspace<MantleTransportWorkspace> pooledWorkspace(
        transportWorkspace, columns.columnCount(), columns.edgeCount());
    MantleAdvectionContext context =
        initializeMantleTransportContext(columns, mantleVelocityVectors, mantleDepthMeters, convectionDepthMeters,
                                         stokesVelocityFactor, transportWorkspace, workQueue);

    detail::computeMantleAdvectionAndOverturningMassFluxes(columns, mantleVelocityVectors, durationSeconds, context,
                                                           transportWorkspace, workQueue);
    summary.advectionSubsteps = context.substepCount;

    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    transportWorkspace.edgeEnergyFluxJoules.resize(edgeCount);

    bool modifiedMantleEnergy = false;
    // 1. Strictly local conservative boundary-layer exchange (continental margin blanketing & Killing-invariant
    //    convergent slab cooling) committed via exact antisymmetric screened-Helmholtz edge fluxes before advection
    //    so plate Couette entrainment carries slab-cooled mantle into convergent trenches with zero Robin-Hood drift.
    if (detail::applyLocalBoundaryLayerConservativeExchange(columns, context, convectionDepthMeters, durationSeconds,
                                                            transportWorkspace, workQueue)) {
        modifiedMantleEnergy = true;
    }

    // 2. Substepped strictly local antisymmetric upwind advection + 2-layer superadiabatic poloidal overturning:
    //    substep 0 runs full-planet (coarse-interior edges at durationSeconds, active edges at substepDuration);
    //    substeps 1..substepCount-1 restrict work strictly to active edges and fine+halo cells under active-set LTS.
    if (context.hasHorizontalAdvection) {
        detail::applyMantleAdvectionAndOverturningSubstep(columns, context, transportWorkspace, workQueue, false);
        if (!context.useActiveSetLocalTimeStepping || !transportWorkspace.activeAndHaloCellIndices.empty()) {
            for (std::uint32_t substep = 1U; substep < context.substepCount; ++substep) {
                detail::applyMantleAdvectionAndOverturningSubstep(columns, context, transportWorkspace, workQueue,
                                                                  context.useActiveSetLocalTimeStepping);
            }
        }
        modifiedMantleEnergy = true;
    }

    // 3. Strictly conservative mass-weighted implicit lateral eddy diffusion committed via exact antisymmetric fluxes.
    const bool ranConservativeDiffusion = detail::applyMantleConservativeLateralDiffusion(
        columns, context, durationSeconds, transportWorkspace, workQueue);
    if (ranConservativeDiffusion) {
        modifiedMantleEnergy = true;
    }

    if (modifiedMantleEnergy && !ranConservativeDiffusion) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, context.cellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double mantleMass = columns.mantleMassKilograms[cellIndex];
                    columns.mantleTemperatureKelvin[cellIndex] =
                        mantleMass > 0.0 ? planetColumns::invertMantleSpecificEnthalpy(
                                               columns.mantleInternalEnergyJoules[cellIndex] / mantleMass)
                                               .temperatureKelvin
                                         : 0.0;
                }
            });
    }
}

} // namespace derivean::simulation::columnMantle
