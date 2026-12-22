#include "column-thermal/fn/EvolveColumnThermal.hpp"

#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnThermal {

std::expected<void, std::string> evolveColumnThermal(planetColumns::PlanetColumns& columns,
                                                     const time::PhysicalInterval& interval,
                                                     std::stop_token cancellation, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column thermal evolution requires initialized PlanetColumns");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column thermal evolution requires a positive step duration");
    }

    const std::uint32_t count = columns.columnCount();
    const double beginSeconds = interval.beginSeconds.toDouble();
    thread_local std::vector<double> scratchLatitudeFactors;
    ThermalEvolutionContext context =
        detail::prepareThermalColumnRadiativeInputs(columns, beginSeconds, durationSeconds, scratchLatitudeFactors);

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(count, chunkSize);
    std::array<ColumnThermalTotals, planetColumns::deterministicStackChunkCapacity> stackChunkTotals{};
    std::vector<ColumnThermalTotals> heapChunkTotals;
    ColumnThermalTotals* chunkTotalsPointer = stackChunkTotals.data();
    if (chunkCount > planetColumns::deterministicStackChunkCapacity) {
        heapChunkTotals.resize(chunkCount);
        chunkTotalsPointer = heapChunkTotals.data();
    }
    const std::span<ColumnThermalTotals> chunkTotals{chunkTotalsPointer, chunkCount};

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
            const auto substepGreenhouse = detail::advanceThermalColumnSubstep(
                columns, context, substep, scratchLatitudeFactors, chunkSize, chunkTotals, cancellation, workQueue);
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
        return {};
    }

    const std::vector<ThermalSubstepForcing> substeps = detail::buildThermalSubstepForcings(
        beginSeconds, durationSeconds, columns.parameters.presentSolarConstantWattsPerSquareMeter,
        context.needsThinLidResolution, context.hasActiveFluidLidMelt, context.initialGreenhouseBlanketingFactor);
    for (const auto& substep : substeps) {
        const auto executed = detail::advanceThermalColumnSubstep(columns, context, substep, scratchLatitudeFactors,
                                                                  chunkSize, chunkTotals, cancellation, workQueue);
        if (!executed) {
            return std::unexpected(executed.error());
        }
    }
    return {};
}

} // namespace derivean::simulation::columnThermal
