#include "crustal-tectonics/fn/BuoyantMeltSpeciesCatalog.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::crustalTectonics {
namespace {

[[nodiscard]] std::uint32_t findCatalogSpeciesSlot(std::span<const std::uint32_t> sortedComponentKeys,
                                                   std::uint32_t componentKey) noexcept {
    const auto iterator = std::ranges::lower_bound(sortedComponentKeys, componentKey);
    if (iterator == sortedComponentKeys.end() || *iterator != componentKey) {
        return invalidBuoyantMeltSpeciesSlot;
    }
    return static_cast<std::uint32_t>(iterator - sortedComponentKeys.begin());
}

void appendUniqueComponentKey(std::vector<std::uint32_t>& keys, std::uint32_t componentKey) {
    if (componentKey != 0U && std::ranges::find(keys, componentKey) == keys.end()) {
        keys.push_back(componentKey);
    }
}

void writeDenseCellComponents(std::span<const std::uint32_t> componentKeys, const double* cellSpeciesMasses,
                              std::uint32_t cellIndex, std::string_view stageName,
                              std::vector<world::ComponentMass>& componentsOut, std::string& errorOut) {
    const std::size_t speciesCount = componentKeys.size();
    for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
        const double massKilograms = cellSpeciesMasses[speciesIndex];
        if (!std::isfinite(massKilograms) || massKilograms < 0.0) {
            errorOut = std::format("{} produced invalid species mass at cell {}", stageName, cellIndex);
            return;
        }
        if (massKilograms > 0.0) {
            componentsOut.push_back(world::ComponentMass{
                .component = componentKeys[speciesIndex],
                .kilograms = massKilograms,
            });
        }
    }
}

} // namespace

BuoyantMeltSpeciesCatalog buildBuoyantMeltSpeciesCatalog(std::span<const std::uint32_t> observedComponentKeys,
                                                         std::span<const thermodynamics::ComponentLaw> laws) {
    BuoyantMeltSpeciesCatalog catalog{};
    for (const std::uint32_t key : observedComponentKeys) {
        appendUniqueComponentKey(catalog.componentKeys, key);
    }
    for (const auto& law : laws) {
        appendUniqueComponentKey(catalog.componentKeys, law.component);
        appendUniqueComponentKey(catalog.componentKeys, law.equationOfState.partialMeltProductComponent);
        appendUniqueComponentKey(catalog.componentKeys, law.equationOfState.metamorphicProductComponent);
    }
    std::ranges::sort(catalog.componentKeys);

    const std::size_t speciesCount = catalog.componentKeys.size();
    catalog.entries.resize(speciesCount);
    for (std::size_t slot = 0U; slot < speciesCount; ++slot) {
        const std::uint32_t componentKey = catalog.componentKeys[slot];
        const auto* equation = thermodynamics::findMaterialEquationOfState(laws, componentKey);
        BuoyantMeltSpeciesEntry entry{.componentKey = componentKey, .equation = equation};
        if (equation != nullptr) {
            entry.referenceDensityKilogramsPerCubicMeter =
                std::max(equation->referenceDensityKilogramsPerCubicMeter, 1.0);
            entry.logLiquidViscosity = std::log(std::max(equation->liquidViscosityPascalSeconds, 1.0e-3));
            entry.rawLogLiquidViscosity =
                equation->liquidViscosityPascalSeconds > 0.0 ? std::log(equation->liquidViscosityPascalSeconds) : 0.0;
            const auto [solidusZero, liquidusZero] =
                thermodynamics::solidusAndLiquidusTemperaturesKelvin(*equation, 0.0);
            entry.solidusAtZeroPressureKelvin = solidusZero;
            entry.liquidusAtZeroPressureKelvin = liquidusZero;
            if (equation->volcanicExsolutionPartitionFactor > 1.0) {
                entry.exsolutionPartitionBoost = equation->volcanicExsolutionPartitionFactor;
            }
            if (equation->conservedChemicalFamily == thermodynamics::volatileChemicalFamily &&
                equation->volatileCondensationTemperatureKelvin > 0.0 &&
                equation->volcanicExsolutionPartitionFactor > 0.0) {
                entry.isCondensableVolatile = true;
                entry.volatileCondensationTemperatureKelvin = equation->volatileCondensationTemperatureKelvin;
            }
            if (equation->partialMeltProductComponent != 0U && equation->partialMeltDifferentiationFraction > 0.0) {
                const auto* productEquation =
                    thermodynamics::findMaterialEquationOfState(laws, equation->partialMeltProductComponent);
                if (productEquation != nullptr &&
                    productEquation->conservedChemicalFamily == equation->conservedChemicalFamily) {
                    const std::uint32_t productSlot =
                        findCatalogSpeciesSlot(catalog.componentKeys, productEquation->component);
                    if (productSlot != invalidBuoyantMeltSpeciesSlot) {
                        entry.differentiationProductSlot = productSlot;
                        entry.differentiationFraction =
                            std::clamp(equation->partialMeltDifferentiationFraction, 0.0, 1.0);
                        entry.minimumDifferentiationPressurePascals = equation->minimumDifferentiationPressurePascals;
                        entry.maximumDifferentiationPressurePascals = equation->maximumDifferentiationPressurePascals;
                        if (equation->metamorphicProductComponent != 0U) {
                            const auto* restiteEquation = thermodynamics::findMaterialEquationOfState(
                                laws, equation->metamorphicProductComponent);
                            if (restiteEquation != nullptr &&
                                restiteEquation->conservedChemicalFamily == equation->conservedChemicalFamily &&
                                restiteEquation->referenceDensityKilogramsPerCubicMeter >
                                    equation->referenceDensityKilogramsPerCubicMeter) {
                                const std::uint32_t restiteSlot =
                                    findCatalogSpeciesSlot(catalog.componentKeys, restiteEquation->component);
                                if (restiteSlot != invalidBuoyantMeltSpeciesSlot) {
                                    entry.differentiationRestiteSlot = restiteSlot;
                                    entry.differentiationRestiteEquation = restiteEquation;
                                }
                            }
                        }
                    }
                }
            }
        }
        catalog.entries[slot] = entry;
    }
    return catalog;
}

BuoyantMeltTwoLayerSpeciesTable unpackBuoyantMeltTwoLayerSpeciesTable(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    core::WorkQueue* workQueue) {
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const std::uint32_t upperMantleLayer = radialLayerCount - 2U;

    std::vector<std::uint32_t> observedKeys;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t sourceCell = world::columnCellIndex(column, upperMantleLayer, radialLayerCount);
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, radialLayerCount);
        for (const auto& entry : world::componentsAt(fields, sourceCell)) {
            appendUniqueComponentKey(observedKeys, entry.component);
        }
        for (const auto& entry : world::componentsAt(fields, surfaceCell)) {
            appendUniqueComponentKey(observedKeys, entry.component);
        }
    }

    BuoyantMeltTwoLayerSpeciesTable table{
        .catalog = buildBuoyantMeltSpeciesCatalog(observedKeys, laws),
    };
    const std::size_t speciesCount = table.catalog.componentKeys.size();
    table.sourceSpeciesMassesKilograms.assign(static_cast<std::size_t>(columnCount) * speciesCount, 0.0);
    table.surfaceSpeciesMassesKilograms.assign(static_cast<std::size_t>(columnCount) * speciesCount, 0.0);

    constexpr std::size_t unpackChunkSize = 512U;
    const std::size_t chunkCount = (static_cast<std::size_t>(columnCount) + unpackChunkSize - 1U) / unpackChunkSize;
    const auto unpackChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * unpackChunkSize);
        const std::uint32_t endColumn = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginColumn) + unpackChunkSize, columnCount));
        for (std::uint32_t column = beginColumn; column < endColumn; ++column) {
            const std::uint32_t sourceCell = world::columnCellIndex(column, upperMantleLayer, radialLayerCount);
            const std::uint32_t surfaceCell = world::surfaceCellIndex(column, radialLayerCount);
            const std::size_t offset = static_cast<std::size_t>(column) * speciesCount;
            for (const auto& entry : world::componentsAt(fields, sourceCell)) {
                const std::uint32_t slot = findCatalogSpeciesSlot(table.catalog.componentKeys, entry.component);
                if (slot != invalidBuoyantMeltSpeciesSlot) {
                    table.sourceSpeciesMassesKilograms[offset + slot] = entry.kilograms;
                }
            }
            for (const auto& entry : world::componentsAt(fields, surfaceCell)) {
                const std::uint32_t slot = findCatalogSpeciesSlot(table.catalog.componentKeys, entry.component);
                if (slot != invalidBuoyantMeltSpeciesSlot) {
                    table.surfaceSpeciesMassesKilograms[offset + slot] = entry.kilograms;
                }
            }
        }
    };

    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, unpackChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            unpackChunk(chunkIndex);
        }
    }
    return table;
}

std::expected<void, std::string> repackBuoyantMeltTwoLayerSpeciesTable(const BuoyantMeltTwoLayerSpeciesTable& table,
                                                                       std::span<const std::uint8_t> modifiedColumns,
                                                                       world::MaterialFields& fields,
                                                                       std::string_view stageName) {
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const std::uint32_t upperMantleLayer = radialLayerCount - 2U;
    const std::size_t totalCells = world::cellCount(fields);
    const std::size_t speciesCount = table.catalog.componentKeys.size();

    std::vector<world::ComponentMass> nextComponents;
    nextComponents.reserve(fields.components.size() + static_cast<std::size_t>(columnCount) * 2U);
    std::vector<std::size_t> nextOffsets(totalCells + 1U, 0U);
    std::string errorMessage;

    nextOffsets[0] = 0U;
    const auto coreView = world::componentsAt(fields, 0U);
    nextComponents.insert(nextComponents.end(), coreView.begin(), coreView.end());

    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const std::uint32_t firstLayerCell = world::columnCellIndex(column, 0U, radialLayerCount);
        const std::uint32_t sourceCell = world::columnCellIndex(column, upperMantleLayer, radialLayerCount);
        const std::uint32_t surfaceCell = world::surfaceCellIndex(column, radialLayerCount);

        if (modifiedColumns[column] == 0U) {
            for (std::uint32_t cell = firstLayerCell; cell <= surfaceCell; ++cell) {
                nextOffsets[cell] = nextComponents.size();
                const auto cellView = world::componentsAt(fields, cell);
                nextComponents.insert(nextComponents.end(), cellView.begin(), cellView.end());
            }
            continue;
        }

        for (std::uint32_t cell = firstLayerCell; cell < sourceCell; ++cell) {
            nextOffsets[cell] = nextComponents.size();
            const auto cellView = world::componentsAt(fields, cell);
            nextComponents.insert(nextComponents.end(), cellView.begin(), cellView.end());
        }

        const std::size_t offset = static_cast<std::size_t>(column) * speciesCount;
        nextOffsets[sourceCell] = nextComponents.size();
        writeDenseCellComponents(table.catalog.componentKeys, table.sourceSpeciesMassesKilograms.data() + offset,
                                 sourceCell, stageName, nextComponents, errorMessage);
        if (!errorMessage.empty()) {
            return std::unexpected(std::move(errorMessage));
        }

        nextOffsets[surfaceCell] = nextComponents.size();
        writeDenseCellComponents(table.catalog.componentKeys, table.surfaceSpeciesMassesKilograms.data() + offset,
                                 surfaceCell, stageName, nextComponents, errorMessage);
        if (!errorMessage.empty()) {
            return std::unexpected(std::move(errorMessage));
        }
    }
    nextOffsets[totalCells] = nextComponents.size();

    fields.components = std::move(nextComponents);
    fields.componentOffsets = std::move(nextOffsets);
    return {};
}

} // namespace derivean::simulation::crustalTectonics
