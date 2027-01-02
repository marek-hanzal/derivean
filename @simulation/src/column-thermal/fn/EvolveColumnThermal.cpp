#include "column-thermal/fn/EvolveColumnThermal.hpp"

#include "column-climate/fn/StepClimateCacheHelpers.hpp"
#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"
#include "planet-columns/fn/ColumnMechanicalEnergy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnThermal {

namespace {

void commitThermalClimateWarmStarts(const ThermalEvolutionContext& context, planetColumns::PlanetColumns& columns) {
    const std::uint32_t count = columns.columnCount();
    const columnClimate::PlanetaryOceanCirculationField& activeOceanField =
        context.activeOceanCirculationField != nullptr ? *context.activeOceanCirculationField
                                                       : context.oceanCirculationField;
    if (activeOceanField.hasActiveOceanCirculation &&
        activeOceanField.barotropicStreamfunctionCubicMetersPerSecond.size() == count) {
        columnClimate::commitFloatWarmStartVector(activeOceanField.barotropicStreamfunctionCubicMetersPerSecond,
                                                  columns.oceanStreamfunctionWarmStartCubicMetersPerSecond, false);
    }
    if (context.lateralClimateWorkspace.warmStartPotentialTemperatureKelvin.size() == count) {
        columnClimate::commitFloatWarmStartVector(context.lateralClimateWorkspace.warmStartPotentialTemperatureKelvin,
                                                  columns.climatePotentialTemperatureWarmStartKelvin, true);
    }
}

} // namespace

std::expected<void, std::string> evolveColumnThermal(planetColumns::PlanetColumns& columns,
                                                     const time::PhysicalInterval& interval,
                                                     std::stop_token cancellation, core::WorkQueue* workQueue,
                                                     columnClimate::StepClimateTransferCache* stepClimateCache) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column thermal evolution requires initialized PlanetColumns");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column thermal evolution requires a positive step duration");
    }

    const std::uint32_t count = columns.columnCount();
    const double beginSeconds = interval.beginSeconds.toDouble();
    planetColumns::ColumnMechanicalEnergyCapture mechanicalCapture(columns, workQueue);
    scratchMemory::ScopedPooledVector<double> latitudeFactorsScratch(count);
    auto& scratchLatitudeFactors = latitudeFactorsScratch.get();
    thread_local scratchMemory::ManagedThreadLocalScratch<ThermalEvolutionContext> contextScratch{};
    ThermalEvolutionContext& context = contextScratch.get();
    scratchMemory::ScopedPooledWorkspace<ThermalEvolutionContext> pooledContext(context, count);
    detail::prepareThermalColumnRadiativeInputsInto(columns, beginSeconds, durationSeconds, scratchLatitudeFactors,
                                                    context, workQueue, stepClimateCache);

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(count, chunkSize);
    planetColumns::DeterministicChunkBuffer<ColumnThermalTotals> chunkTotalsBuffer(chunkCount);
    const std::span<ColumnThermalTotals> chunkTotals = chunkTotalsBuffer.span();

    if (context.hasHotAtmosphericMagmaSkin && durationSeconds > detail::initialHotAtmosphericSkinSubstepSeconds) {
        // Above ~2000 K (or P_SiO > 100 Pa) with an active atmosphere, rapid radiative quench can collapse silicate
        // rock-vapor optical depth on a tens-of-seconds timescale. Start at 15 s and grow gently (1.35x) while
        // temperature or greenhouse blanketing is actively changing, accelerating cleanly (3.5x) when greenhouse
        // blanketing holds the cooling timescale steady across seconds-to-decades.
        double elapsedOffsetSeconds = 0.0;
        double candidateStepSeconds = detail::initialHotAtmosphericSkinSubstepSeconds;
        const double maximumStepSeconds = detail::maximumSolidThermalSubstepSeconds;
        double previousGreenhouseBlanketing = context.initialGreenhouseBlanketingFactor;
        std::uint32_t hotSubstepIndex = 0U;
        while (elapsedOffsetSeconds < durationSeconds) {
            const double remainingSeconds = durationSeconds - elapsedOffsetSeconds;
            const double substepDuration =
                (remainingSeconds <= candidateStepSeconds * 1.5 || candidateStepSeconds >= maximumStepSeconds)
                    ? std::min(remainingSeconds, maximumStepSeconds)
                    : candidateStepSeconds;
            const double previousMeanTemperature = context.currentMeanSurfaceTemperatureKelvin;
            const ThermalSubstepForcing substep =
                detail::buildSingleThermalSubstepForcing(beginSeconds + elapsedOffsetSeconds, substepDuration,
                                                         columns.parameters.presentSolarConstantWattsPerSquareMeter);
            const auto substepGreenhouse =
                detail::advanceThermalColumnSubstep(columns, context, substep, scratchLatitudeFactors, chunkSize,
                                                    chunkTotals, cancellation, workQueue, stepClimateCache);
            if (!substepGreenhouse) {
                return std::unexpected(substepGreenhouse.error());
            }
            elapsedOffsetSeconds += substepDuration;
            const double deltaTemperature =
                std::abs(context.currentMeanSurfaceTemperatureKelvin - previousMeanTemperature);
            const double relativeGreenhouseDelta = std::abs(*substepGreenhouse - previousGreenhouseBlanketing) /
                                                   std::max(previousGreenhouseBlanketing, 1.0);
            previousGreenhouseBlanketing = *substepGreenhouse;
            const bool quenchSettled =
                hotSubstepIndex >= 1U && deltaTemperature < 1.0 && relativeGreenhouseDelta < 1.0e-3;
            const double growthFactor = quenchSettled ? 3.5 : 1.35;
            candidateStepSeconds = std::min(maximumStepSeconds, substepDuration * growthFactor);
            ++hotSubstepIndex;
        }
        commitThermalClimateWarmStarts(context, columns);
        columns.elapsedSeconds = std::max(columns.elapsedSeconds, beginSeconds + durationSeconds);
        planetColumns::reconcileColumnMechanicalEnergy(columns, mechanicalCapture, workQueue);
        return {};
    }

    const std::vector<ThermalSubstepForcing> substeps = detail::buildThermalSubstepForcings(
        beginSeconds, durationSeconds, columns.parameters.presentSolarConstantWattsPerSquareMeter,
        context.needsThinLidResolution, context.hasActiveFluidLidMelt, context.initialGreenhouseBlanketingFactor);
    for (const auto& substep : substeps) {
        const auto executed =
            detail::advanceThermalColumnSubstep(columns, context, substep, scratchLatitudeFactors, chunkSize,
                                                chunkTotals, cancellation, workQueue, stepClimateCache);
        if (!executed) {
            return std::unexpected(executed.error());
        }
    }
    commitThermalClimateWarmStarts(context, columns);
    columns.elapsedSeconds = std::max(columns.elapsedSeconds, beginSeconds + durationSeconds);
    planetColumns::reconcileColumnMechanicalEnergy(columns, mechanicalCapture, workQueue);
    return {};
}

} // namespace derivean::simulation::columnThermal
