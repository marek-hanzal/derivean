#include "crustal-tectonics/fn/ApplyBuoyantMeltAscent.hpp"

#include "crustal-tectonics/fn/AdvanceBuoyantMeltColumn.hpp"
#include "crustal-tectonics/fn/BuoyantMeltSpeciesCatalog.hpp"
#include "crustal-tectonics/fn/UpdateMorphologyMemory.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::crustalTectonics {

std::expected<BuoyantMeltAscentSummary, std::string> applyBuoyantMeltAscent(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws,
    std::span<const double> upperMantleRadialVelocitiesMetersPerSecond, LithosphericStressField& stressField,
    double durationSeconds, const CrustalTectonicsConfiguration& configuration, std::stop_token cancellation,
    PlanetaryMorphologyMemory* morphologyMemory, core::WorkQueue* workQueue,
    std::span<const double> authoritativeColumnCrustThicknessMeters,
    std::span<const crustalSurface::CrustalColumnThicknessBreakdown> authoritativeColumnCrustBreakdowns) {
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    if (radialLayerCount < 2U || !(durationSeconds > 0.0) || !std::isfinite(durationSeconds)) {
        return BuoyantMeltAscentSummary{};
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Volcanic magma ascent cancelled");
    }

    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t upperMantleLayer = radialLayerCount - 2U;
    const double totalPlanetMass = world::componentMassKilograms(fields.components);
    const bool trackMorphology = morphologyMemory != nullptr && morphologyMemory->columns.size() == columnCount;

    BuoyantMeltTwoLayerSpeciesTable twoLayerTable = unpackBuoyantMeltTwoLayerSpeciesTable(fields, laws, workQueue);
    const std::size_t speciesCount = twoLayerTable.catalog.componentKeys.size();
    std::vector<BuoyantMeltColumnOutcome> outcomes(columnCount);
    std::vector<std::uint8_t> modifiedColumns(columnCount, 0U);
    std::atomic<bool> wasCancelled{false};

    constexpr std::size_t buoyantMeltColumnChunkSize = 64U;
    const std::size_t chunkCount =
        (static_cast<std::size_t>(columnCount) + buoyantMeltColumnChunkSize - 1U) / buoyantMeltColumnChunkSize;

    const auto processChunk = [&](std::size_t chunkIndex) {
        const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * buoyantMeltColumnChunkSize);
        const std::uint32_t endColumn = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginColumn) + buoyantMeltColumnChunkSize, columnCount));
        BuoyantMeltColumnScratch scratch{};
        scratch.snapshotMassesKilograms.reserve(speciesCount);
        scratch.snapshotEquations.reserve(speciesCount);
        scratch.surfaceSnapshotMassesKilograms.reserve(speciesCount);
        scratch.depositedMassBySpeciesKilograms.reserve(speciesCount);
        scratch.probeSpeciesSlots.reserve(speciesCount);
        scratch.probeLiquidMassesKilograms.reserve(speciesCount);
        scratch.probeLiquidVolumesCubicMeters.reserve(speciesCount);
        scratch.probeLiquidSpecificEnergiesJoulesPerKilogram.reserve(speciesCount);

        for (std::uint32_t column = beginColumn; column < endColumn; ++column) {
            if (cancellation.stop_requested()) {
                wasCancelled.store(true, std::memory_order_release);
                return;
            }
            const std::uint32_t surfaceCell = world::surfaceCellIndex(column, radialLayerCount);
            const double surfaceArea = world::radialFaceAreaSquareMeters(grid.cellSolidAnglesSteradians[column],
                                                                         fields.surfaceRadiusMeters[column]);
            const double surfaceFluidMobility = stressField.surfaceFluidMobilityFactors[column];
            const double drivingStress = column < stressField.unconstrainedViscousStressPascals.size()
                                             ? stressField.unconstrainedViscousStressPascals[column]
                                             : stressField.columns[column].deviatoricStressPascals;
            const double sourceViscosity = column < stressField.upperMantleViscositiesPascalSeconds.size()
                                               ? stressField.upperMantleViscositiesPascalSeconds[column]
                                               : 0.0;
            const double accumulatedStrain = column < stressField.accumulatedPlasticStrains.size()
                                                 ? stressField.accumulatedPlasticStrains[column]
                                                 : 0.0;

            const double surfaceSolidFraction = std::clamp(1.0 - surfaceFluidMobility, 0.0, 1.0);
            const double surfaceOuterRadius = fields.outerRadiusMeters[surfaceCell];
            const double surfaceCentroidRadius =
                world::columnCellCentroidRadiusMeters(fields.innerRadiusMeters[surfaceCell], surfaceOuterRadius);
            const double halfLithosphereThickness = std::max(surfaceOuterRadius - surfaceCentroidRadius, 1.0);
            const double conductiveCrustThickness = column < stressField.conductiveCrustThicknessesMeters.size()
                                                        ? stressField.conductiveCrustThicknessesMeters[column]
                                                        : (halfLithosphereThickness * surfaceSolidFraction);
            const double peakStrength = (column < stressField.peakLithosphericStrengthsPascals.size() &&
                                         stressField.peakLithosphericStrengthsPascals[column] > 0.0)
                                            ? stressField.peakLithosphericStrengthsPascals[column]
                                            : stressField.columns[column].yieldStressPascals;

            // 100% local smooth physical conduit eruption modulated continuously by solid fraction (1 - fluidMobility)
            // and Stefan solid lid thickness, with zero hard mobility cutoff cliff and zero FaultRegime branching.
            BuoyantMeltColumnOutcome outcome{};
            if (surfaceSolidFraction > 1.0e-4 && conductiveCrustThickness > 0.0) {
                const BuoyantMeltColumnContext columnContext{
                    .columnIndex = column,
                    .surfaceCellIndex = surfaceCell,
                    .primarySourceCellIndex = world::columnCellIndex(column, upperMantleLayer, radialLayerCount),
                    .radialUpwellingSpeedMetersPerSecond = upperMantleRadialVelocitiesMetersPerSecond[column],
                    .sourceViscosityPascalSeconds = sourceViscosity,
                    .drivingStressPascals = drivingStress,
                    .conductiveCrustThicknessMeters = conductiveCrustThickness,
                    .surfaceSolidFraction = surfaceSolidFraction,
                    .peakLithosphericStrengthPascals = peakStrength,
                    .cohesionPascals = std::max(stressField.surfaceCohesionPascals[column], 1.0e5),
                    .accumulatedPlasticStrain = accumulatedStrain,
                    .totalPlanetMassKilograms = totalPlanetMass,
                    .durationSeconds = durationSeconds,
                    .surfaceSkinTemperatureKelvin = column < stressField.surfaceSkinTemperaturesKelvin.size()
                                                        ? stressField.surfaceSkinTemperaturesKelvin[column]
                                                        : 0.0,
                    .authoritativeCrustThicknessMeters =
                        column < authoritativeColumnCrustBreakdowns.size()
                            ? authoritativeColumnCrustBreakdowns[column].totalThicknessMeters()
                            : (column < authoritativeColumnCrustThicknessMeters.size()
                                   ? authoritativeColumnCrustThicknessMeters[column]
                                   : -1.0),
                    .authoritativeLowerCrustThicknessMeters =
                        column < authoritativeColumnCrustBreakdowns.size()
                            ? authoritativeColumnCrustBreakdowns[column].lowerCrustThicknessMeters
                            : -1.0,
                    .authoritativeCrustDensityKilogramsPerCubicMeter =
                        (column < authoritativeColumnCrustBreakdowns.size() &&
                         authoritativeColumnCrustBreakdowns[column].meanCrustDensityKilogramsPerCubicMeter > 0.0)
                            ? authoritativeColumnCrustBreakdowns[column].meanCrustDensityKilogramsPerCubicMeter
                            : -1.0,
                };
                const std::size_t speciesOffset = static_cast<std::size_t>(column) * speciesCount;
                outcome = advanceBuoyantMeltColumnWithDenseSpecies(
                    fields, states, twoLayerTable.catalog,
                    std::span<double>(twoLayerTable.sourceSpeciesMassesKilograms.data() + speciesOffset, speciesCount),
                    std::span<double>(twoLayerTable.surfaceSpeciesMassesKilograms.data() + speciesOffset, speciesCount),
                    stressField.columns[column], columnContext, configuration, scratch);
            }

            if (trackMorphology) {
                updateColumnSurfaceEmplacementMemory(
                    morphologyMemory->columns[column], grid.cellDirections[column], surfaceArea, surfaceFluidMobility,
                    outcome.massTransferred ? outcome.eruptedVolumeCubicMeters : 0.0, durationSeconds);
            }
            if (outcome.massTransferred) {
                stressField.columns[column].volcanicEruptionRateMetersPerSecond =
                    surfaceArea > 0.0 ? (outcome.eruptedVolumeCubicMeters / (surfaceArea * durationSeconds)) : 0.0;
                modifiedColumns[column] = 1U;
            }
            outcomes[column] = std::move(outcome);
        }
    };

    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, processChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            processChunk(chunkIndex);
        }
    }

    if (wasCancelled.load(std::memory_order_acquire)) {
        return std::unexpected("Volcanic magma ascent cancelled");
    }

    world::CompensatedSum totalEruptedMassSum{};
    world::CompensatedSum totalEmergedFluidVolumeSum{};
    world::CompensatedSum totalNetRadialVolumeDeltaSum{};
    world::CompensatedSum totalExsolvedVolatileVolumeSum{};
    world::CompensatedSum energyResidualSum{};
    world::CompensatedSum clippedVolumeSum{};
    std::uint32_t activeVolcanicColumns = 0U;
    std::vector<crustalSurface::SurfaceFluidSourceRecord> surfaceFluidSources;
    bool anyMassTransferred = false;

    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const auto& outcome = outcomes[column];
        world::accumulate(clippedVolumeSum, outcome.clippedVolumeCubicMeters);
        if (!outcome.massTransferred) {
            continue;
        }
        world::accumulate(energyResidualSum, outcome.energyResidualJoules);
        world::accumulate(totalEruptedMassSum, outcome.eruptedMassKilograms);
        world::accumulate(totalEmergedFluidVolumeSum, outcome.surfaceFluidSource.emergingFluidVolumeCubicMeters);
        world::accumulate(totalNetRadialVolumeDeltaSum, outcome.netRadialVolumeDeltaCubicMeters);
        world::accumulate(totalExsolvedVolatileVolumeSum, outcome.surfaceFluidSource.exsolvedVolatileVolumeCubicMeters);
        if (outcome.surfaceFluidSource.emergingFluidVolumeCubicMeters > 0.0 ||
            outcome.surfaceFluidSource.exsolvedVolatileVolumeCubicMeters > 0.0) {
            surfaceFluidSources.push_back(outcome.surfaceFluidSource);
        }
        ++activeVolcanicColumns;
        anyMassTransferred = true;
    }

    if (anyMassTransferred) {
        if (auto repacked =
                repackBuoyantMeltTwoLayerSpeciesTable(twoLayerTable, modifiedColumns, fields, "Volcanic ascent");
            !repacked) {
            return std::unexpected(std::move(repacked.error()));
        }
    }

    return BuoyantMeltAscentSummary{
        .eruptedVolcanicMassKilograms = world::combined(totalEruptedMassSum),
        .emergedSurfaceFluidVolumeCubicMeters = world::combined(totalEmergedFluidVolumeSum),
        .netRadialVolumeDeltaCubicMeters = world::combined(totalNetRadialVolumeDeltaSum),
        .exsolvedVolatileVolumeCubicMeters = world::combined(totalExsolvedVolatileVolumeSum),
        .advectionEnergyResidualJoules = world::combined(energyResidualSum),
        .clippedVolcanicVolumeCubicMeters = world::combined(clippedVolumeSum),
        .activeVolcanicColumnCount = activeVolcanicColumns,
        .surfaceFluidSources = std::move(surfaceFluidSources),
        .massTransferred = anyMassTransferred,
    };
}

} // namespace derivean::simulation::crustalTectonics
