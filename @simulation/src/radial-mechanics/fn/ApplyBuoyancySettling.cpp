// Cohesive global buoyancy settling driver (369 lines): precomputes pressure-invariant species parameters
// once per step, probes CFL drainage rates, and advances all planetary columns with central core coupling.
#include "radial-mechanics/fn/ApplyBuoyancySettling.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "radial-mechanics/fn/ColumnWorkDispatch.hpp"
#include "radial-mechanics/fn/ComputeCellMobility.hpp"
#include "radial-mechanics/fn/EvaluateColumnSettling.hpp"
#include "radial-mechanics/fn/SolveCellTemperature.hpp"
#include "radial-mechanics/schema/PrecomputedSpeciesPressure.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <vector>

namespace derivean::simulation::radialMechanics {
namespace {

struct SpeciesCatalog {
    std::vector<std::uint32_t> componentKeys;
    std::vector<const thermodynamics::MaterialEquationOfState*> equations;
};

[[nodiscard]] std::expected<SpeciesCatalog, std::string> buildSpeciesCatalog(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws) {
    SpeciesCatalog catalog{};
    for (const auto& entry : fields.components) {
        if (std::ranges::find(catalog.componentKeys, entry.component) == catalog.componentKeys.end()) {
            catalog.componentKeys.push_back(entry.component);
        }
    }
    std::ranges::sort(catalog.componentKeys);
    catalog.equations.reserve(catalog.componentKeys.size());
    for (const std::uint32_t key : catalog.componentKeys) {
        const auto* equation = thermodynamics::findMaterialEquationOfState(laws, key);
        if (equation == nullptr) {
            return std::unexpected(std::format("Missing component law {} during radial settling", key));
        }
        catalog.equations.push_back(equation);
    }
    return catalog;
}

void computeEnclosedShellMasses(std::span<const double> speciesMasses, std::size_t speciesCount,
                                std::uint32_t columnCount, std::uint32_t radialLayerCount,
                                std::vector<double>& enclosedMassesOut, std::vector<double>& chunkLayerSumsScratch,
                                core::WorkQueue* workQueue) {
    enclosedMassesOut.assign(static_cast<std::size_t>(radialLayerCount) + 1U, 0.0);
    world::CompensatedSum runningMass{};
    for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
        world::accumulate(runningMass, speciesMasses[speciesIndex]);
    }
    enclosedMassesOut[0] = world::combined(runningMass);

    constexpr std::uint32_t shellChunkColumns = 256U;
    const std::size_t chunkCount = (static_cast<std::size_t>(columnCount) + shellChunkColumns - 1U) / shellChunkColumns;
    chunkLayerSumsScratch.assign(chunkCount * radialLayerCount, 0.0);

    const auto sumChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * shellChunkColumns);
        const std::uint32_t endColumn = std::min(beginColumn + shellChunkColumns, columnCount);
        double* chunkRow = chunkLayerSumsScratch.data() + chunkIndex * radialLayerCount;
        for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
            world::CompensatedSum layerSum{};
            for (std::uint32_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
                const std::size_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
                const std::size_t baseOffset = cellIndex * speciesCount;
                for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                    world::accumulate(layerSum, speciesMasses[baseOffset + speciesIndex]);
                }
            }
            chunkRow[layerIndex] = world::combined(layerSum);
        }
    };

    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, sumChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            sumChunk(chunkIndex);
        }
    }

    for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            world::accumulate(runningMass, chunkLayerSumsScratch[chunkIndex * radialLayerCount + layerIndex]);
        }
        enclosedMassesOut[static_cast<std::size_t>(layerIndex) + 1U] = world::combined(runningMass);
    }
}

} // namespace

std::expected<BuoyancySettlingSummary, std::string> applyBuoyancySettling(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const CellMechanicalMobility> initialMobilities, std::span<const thermodynamics::ComponentLaw> laws,
    double durationSeconds, const RadialMechanicsConfiguration& configuration, std::stop_token cancellation,
    core::WorkQueue* workQueue) {
    const std::size_t totalCells = world::cellCount(fields);
    if (!fields.grid || fields.radialLayerCount == 0U || states.size() != totalCells ||
        initialMobilities.size() != totalCells || !(durationSeconds > 0.0)) {
        return std::unexpected("Buoyancy settling requires valid fields, states, mobilities, and positive duration");
    }

    auto catalogResult = buildSpeciesCatalog(fields, laws);
    if (!catalogResult) {
        return std::unexpected(std::move(catalogResult.error()));
    }
    const auto& catalog = *catalogResult;
    const std::size_t speciesCount = catalog.componentKeys.size();
    if (speciesCount < 2U) {
        return BuoyancySettlingSummary{};
    }

    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;

    std::vector<double> speciesLogLiquidViscosities(speciesCount, 0.0);
    std::vector<double> speciesLogSolidReferenceViscosities(speciesCount, 0.0);
    std::vector<double> speciesMeltingExpansionFactors(speciesCount, 1.0);
    constexpr std::size_t directComponentCapacity = 32U;
    std::array<std::size_t, directComponentCapacity> directSpeciesIndex{};
    directSpeciesIndex.fill(speciesCount);
    for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
        const auto& equation = *catalog.equations[speciesIndex];
        speciesLogLiquidViscosities[speciesIndex] =
            equation.liquidViscosityPascalSeconds > 0.0 ? std::log(equation.liquidViscosityPascalSeconds) : 0.0;
        speciesLogSolidReferenceViscosities[speciesIndex] =
            equation.solidReferenceViscosityPascalSeconds > 0.0
                ? std::log(equation.solidReferenceViscosityPascalSeconds)
                : 0.0;
        speciesMeltingExpansionFactors[speciesIndex] = std::exp(equation.meltingExpansionFraction);
        if (catalog.componentKeys[speciesIndex] < directComponentCapacity) {
            directSpeciesIndex[catalog.componentKeys[speciesIndex]] = speciesIndex;
        }
    }

    std::vector<double> speciesMasses(totalCells * speciesCount, 0.0);
    std::vector<double> cellEnergies = fields.internalEnergyJoules;
    std::vector<double> cellPressures(totalCells, 0.0);
    std::vector<double> cellTemperatures(totalCells, 0.0);
    std::vector<double> cellViscosities(totalCells, 0.0);
    std::vector<double> cellCentroidRadiiMeters(totalCells, 0.0);

    const auto unpackCell = [&](std::size_t cellIndex) noexcept {
        cellPressures[cellIndex] = states[cellIndex].pressurePascals;
        cellTemperatures[cellIndex] = states[cellIndex].temperatureKelvin;
        cellViscosities[cellIndex] = initialMobilities[cellIndex].effectiveViscosityPascalSeconds;
        if (cellIndex > 0U) {
            cellCentroidRadiiMeters[cellIndex] = world::columnCellCentroidRadiusMeters(
                fields.innerRadiusMeters[cellIndex], fields.outerRadiusMeters[cellIndex]);
        }
        for (const auto& entry : world::componentsAt(fields, cellIndex)) {
            std::size_t speciesIndex = speciesCount;
            if (entry.component < directComponentCapacity) {
                speciesIndex = directSpeciesIndex[entry.component];
            } else {
                const auto iterator = std::ranges::lower_bound(catalog.componentKeys, entry.component);
                speciesIndex = static_cast<std::size_t>(iterator - catalog.componentKeys.begin());
            }
            if (speciesIndex < speciesCount) {
                speciesMasses[cellIndex * speciesCount + speciesIndex] = entry.kilograms;
            }
        }
    };
    unpackCell(0U);
    dispatchColumnWork(columnCount, workQueue, [&](std::uint32_t columnIndex) noexcept {
        for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
            unpackCell(world::columnCellIndex(columnIndex, layerIndex, radialLayerCount));
        }
    });

    world::CompensatedSum totalSolidAngleSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        world::accumulate(totalSolidAngleSum, grid.cellSolidAnglesSteradians[columnIndex]);
    }
    const double totalSolidAngle = world::combined(totalSolidAngleSum);

    std::vector<double> enclosedShellMasses;
    std::vector<double> shellChunkScratch;
    computeEnclosedShellMasses(speciesMasses, speciesCount, columnCount, radialLayerCount, enclosedShellMasses,
                               shellChunkScratch, workQueue);
    std::vector<double> centralMassSnapshot(speciesMasses.begin(),
                                            speciesMasses.begin() + static_cast<std::ptrdiff_t>(speciesCount));

    // Pressure is strictly constant across the drainage probe and every settling substep; precompute all
    // Simon-Glatzel melting bounds and compression logarithms once to eliminate ~88M redundant log1p/exp calls.
    std::vector<PrecomputedSpeciesPressure> cellSpeciesPressures(totalCells * speciesCount);
    std::vector<PrecomputedSpeciesPressure> interfaceSpeciesPressures(static_cast<std::size_t>(columnCount) *
                                                                      radialLayerCount * speciesCount);
    const auto fillPressureSlice = [&](double pressurePascals, std::span<PrecomputedSpeciesPressure> destination) {
        const double clampedPressure = std::max(0.0, pressurePascals);
        for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
            const auto& equation = *catalog.equations[speciesIndex];
            const auto [solidusKelvin, liquidusKelvin] =
                thermodynamics::solidusAndLiquidusTemperaturesKelvin(equation, clampedPressure);
            const double compressionLogarithm =
                thermodynamics::compressionLogarithmAtPressure(equation, clampedPressure);
            destination[speciesIndex] = PrecomputedSpeciesPressure{
                .solidusKelvin = solidusKelvin,
                .liquidusKelvin = liquidusKelvin,
                .compressionLogarithm = compressionLogarithm,
                .coldCompressionFactor = std::exp(-compressionLogarithm),
            };
        }
    };
    fillPressureSlice(cellPressures[0], std::span{cellSpeciesPressures}.subspan(0U, speciesCount));
    dispatchColumnWork(columnCount, workQueue, [&](std::uint32_t columnIndex) {
        const std::size_t interfaceBase = static_cast<std::size_t>(columnIndex) * radialLayerCount;
        const std::size_t bottomCell = world::columnCellIndex(columnIndex, 0U, radialLayerCount);
        fillPressureSlice(0.5 * (cellPressures[0] + cellPressures[bottomCell]),
                          std::span{interfaceSpeciesPressures}.subspan(interfaceBase * speciesCount, speciesCount));
        for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
            const std::size_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            fillPressureSlice(cellPressures[cellIndex],
                              std::span{cellSpeciesPressures}.subspan(cellIndex * speciesCount, speciesCount));
            if (layerIndex + 1U < radialLayerCount) {
                const std::size_t outerCell = world::columnCellIndex(columnIndex, layerIndex + 1U, radialLayerCount);
                fillPressureSlice(
                    0.5 * (cellPressures[cellIndex] + cellPressures[outerCell]),
                    std::span{interfaceSpeciesPressures}.subspan(
                        (interfaceBase + static_cast<std::size_t>(layerIndex) + 1U) * speciesCount, speciesCount));
            }
        }
    });

    const double precomputedSaturationArgument = configuration.maximumSettlingFractionPerSubstep < 1.0
                                                     ? -std::log1p(-configuration.maximumSettlingFractionPerSubstep)
                                                     : std::numeric_limits<double>::infinity();
    const ColumnSettlingContext probeContext{
        .fields = &fields,
        .speciesEquations = catalog.equations,
        .speciesLogLiquidViscosities = speciesLogLiquidViscosities,
        .speciesLogSolidReferenceViscosities = speciesLogSolidReferenceViscosities,
        .speciesMeltingExpansionFactors = speciesMeltingExpansionFactors,
        .cellCentroidRadiiMeters = cellCentroidRadiiMeters,
        .enclosedShellMassesKilograms = enclosedShellMasses,
        .centralMassSnapshotKilograms = centralMassSnapshot,
        .cellPressuresPascals = cellPressures,
        .cellSpeciesPressures = cellSpeciesPressures,
        .interfaceSpeciesPressures = interfaceSpeciesPressures,
        .totalSolidAngleSteradians = totalSolidAngle,
        .stepDurationSeconds = durationSeconds,
        .maximumFractionPerSubstep = configuration.maximumSettlingFractionPerSubstep,
        .precomputedSaturationArgument = precomputedSaturationArgument,
    };

    std::vector<double> columnMaximumRates(columnCount, 0.0);
    dispatchColumnWork(columnCount, workQueue, [&](std::uint32_t columnIndex) {
        columnMaximumRates[columnIndex] =
            probeColumnMaximumDrainageRate(probeContext, speciesMasses, cellTemperatures, cellViscosities, columnIndex);
    });
    const double maximumDrainageRate = *std::ranges::max_element(columnMaximumRates);
    if (!(maximumDrainageRate > 0.0) || !std::isfinite(maximumDrainageRate)) {
        return BuoyancySettlingSummary{};
    }

    constexpr double targetDrainagePerSubstep = 0.25;
    const double rawSubsteps = std::ceil((maximumDrainageRate * durationSeconds) / targetDrainagePerSubstep);
    const std::uint32_t substepCount = static_cast<std::uint32_t>(std::clamp(
        rawSubsteps, 1.0, static_cast<double>(std::max<std::uint32_t>(1U, configuration.maximumSettlingSubsteps))));
    const double substepDurationSeconds = durationSeconds / static_cast<double>(substepCount);

    std::vector<double> centralMassDeltasByColumn(static_cast<std::size_t>(columnCount) * speciesCount, 0.0);
    std::vector<ColumnSettlingOutcome> columnOutcomes(columnCount);
    world::CompensatedSum totalGravitationalHeating{};
    world::CompensatedSum totalSettledMass{};
    std::vector<world::CompensatedSum> centralMassSums(speciesCount);

    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Radial buoyancy settling cancelled");
        }
        if (substep > 0U) {
            computeEnclosedShellMasses(speciesMasses, speciesCount, columnCount, radialLayerCount, enclosedShellMasses,
                                       shellChunkScratch, workQueue);
            std::copy_n(speciesMasses.begin(), speciesCount, centralMassSnapshot.begin());
        }
        ColumnSettlingContext substepContext = probeContext;
        substepContext.stepDurationSeconds = substepDurationSeconds;
        const bool updateMobilityAfterSubstep = substep + 1U < substepCount;

        dispatchColumnWork(columnCount, workQueue, [&](std::uint32_t columnIndex) {
            const auto centralSlice = std::span{centralMassDeltasByColumn}.subspan(
                static_cast<std::size_t>(columnIndex) * speciesCount, speciesCount);
            columnOutcomes[columnIndex] =
                advanceColumnSettlingSubstep(substepContext, speciesMasses, cellEnergies, cellTemperatures,
                                             cellViscosities, centralSlice, columnIndex, updateMobilityAfterSubstep);
        });

        // Deterministic sequential reduction across columns 0..columnCount-1 into central cell 0.
        std::ranges::fill(centralMassSums, world::CompensatedSum{});
        world::CompensatedSum centralEnergySum{};
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const std::size_t baseOffset = static_cast<std::size_t>(columnIndex) * speciesCount;
            for (std::size_t index = 0U; index < speciesCount; ++index) {
                world::accumulate(centralMassSums[index], centralMassDeltasByColumn[baseOffset + index]);
            }
            world::accumulate(centralEnergySum, columnOutcomes[columnIndex].centralEnergyDeltaJoules);
            world::accumulate(totalGravitationalHeating, columnOutcomes[columnIndex].gravitationalHeatingJoules);
            world::accumulate(totalSettledMass, columnOutcomes[columnIndex].settledDenseMassKilograms);
        }
        for (std::size_t index = 0U; index < speciesCount; ++index) {
            speciesMasses[index] += world::combined(centralMassSums[index]);
        }
        cellEnergies[0] += world::combined(centralEnergySum);
        if (updateMobilityAfterSubstep) {
            const auto centralSlice = std::span<const double>{speciesMasses}.subspan(0U, speciesCount);
            const auto centralPrecomputed =
                std::span<const PrecomputedSpeciesPressure>{cellSpeciesPressures}.subspan(0U, speciesCount);
            cellTemperatures[0] = solveCellTemperatureFromSpeciesEnergy(
                centralSlice, catalog.equations, cellPressures[0], cellEnergies[0], centralPrecomputed);
            cellViscosities[0] = evaluateCellEffectiveViscosityFromSpecies(
                centralSlice, catalog.equations, speciesLogLiquidViscosities, speciesLogSolidReferenceViscosities,
                cellPressures[0], cellTemperatures[0], centralPrecomputed);
        }
    }

    const double settledMass = world::combined(totalSettledMass);
    if (!(settledMass > 0.0)) {
        return BuoyancySettlingSummary{.substepCount = substepCount};
    }

    world::CompensatedSum netEnergyChangeSum{};
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        if (!std::isfinite(cellEnergies[cellIndex]) || !(cellEnergies[cellIndex] > 0.0)) {
            return std::unexpected(std::format("Radial settling produced invalid energy at cell {}", cellIndex));
        }
        world::accumulate(netEnergyChangeSum, cellEnergies[cellIndex] - fields.internalEnergyJoules[cellIndex]);
    }

    fields.components.clear();
    fields.components.reserve(totalCells * speciesCount);
    fields.componentOffsets.resize(totalCells + 1U, 0U);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        fields.componentOffsets[cellIndex] = fields.components.size();
        for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
            const double massKilograms = speciesMasses[cellIndex * speciesCount + speciesIndex];
            if (!std::isfinite(massKilograms) || massKilograms < 0.0) {
                return std::unexpected(
                    std::format("Radial settling produced invalid species mass at cell {}", cellIndex));
            }
            if (massKilograms > 0.0) {
                fields.components.push_back({catalog.componentKeys[speciesIndex], massKilograms});
            }
        }
    }
    fields.componentOffsets[totalCells] = fields.components.size();
    fields.internalEnergyJoules = std::move(cellEnergies);

    const double heatingJoules = world::combined(totalGravitationalHeating);
    return BuoyancySettlingSummary{
        .gravitationalHeatingJoules = heatingJoules,
        .advectionEnergyResidualJoules = world::combined(netEnergyChangeSum) - heatingJoules,
        .totalSettledMassKilograms = settledMass,
        .substepCount = substepCount,
        .massTransferred = true,
    };
}

} // namespace derivean::simulation::radialMechanics
