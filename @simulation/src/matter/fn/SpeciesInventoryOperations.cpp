#include "matter/fn/SpeciesInventoryOperations.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <map>

namespace derivean::simulation::matter {

DenseSpeciesTable unpackDenseSpeciesTable(const world::MaterialFields& fields,
                                          std::span<const std::uint32_t> extraComponentKeys) {
    const std::size_t totalCells = world::cellCount(fields);
    DenseSpeciesTable table{};
    for (const auto& entry : fields.components) {
        if (std::ranges::find(table.componentKeys, entry.component) == table.componentKeys.end()) {
            table.componentKeys.push_back(entry.component);
        }
    }
    for (const std::uint32_t key : extraComponentKeys) {
        if (key != 0U && std::ranges::find(table.componentKeys, key) == table.componentKeys.end()) {
            table.componentKeys.push_back(key);
        }
    }
    std::ranges::sort(table.componentKeys);

    const std::size_t speciesCount = table.componentKeys.size();
    table.cellSpeciesMassesKilograms.assign(totalCells * speciesCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        for (const auto& entry : world::componentsAt(fields, cellIndex)) {
            const std::size_t column = findSpeciesColumnIndex(table, entry.component);
            if (column < speciesCount) {
                table.cellSpeciesMassesKilograms[cellIndex * speciesCount + column] = entry.kilograms;
            }
        }
    }
    return table;
}

std::expected<void, std::string> repackDenseSpeciesTable(const DenseSpeciesTable& table, world::MaterialFields& fields,
                                                         std::string_view stageName) {
    const std::size_t totalCells = world::cellCount(fields);
    const std::size_t speciesCount = table.componentKeys.size();
    if (table.cellSpeciesMassesKilograms.size() != totalCells * speciesCount) {
        return std::unexpected(std::format("{} encountered mismatched dense species table size", stageName));
    }
    fields.components.clear();
    fields.components.reserve(totalCells * speciesCount);
    fields.componentOffsets.resize(totalCells + 1U, 0U);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        fields.componentOffsets[cellIndex] = fields.components.size();
        for (std::size_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
            const double massKilograms = table.cellSpeciesMassesKilograms[cellIndex * speciesCount + speciesIndex];
            if (!std::isfinite(massKilograms) || massKilograms < 0.0) {
                return std::unexpected(
                    std::format("{} produced invalid species mass at cell {}", stageName, cellIndex));
            }
            if (massKilograms > 0.0) {
                fields.components.push_back({table.componentKeys[speciesIndex], massKilograms});
            }
        }
    }
    fields.componentOffsets[totalCells] = fields.components.size();
    return {};
}

std::size_t findSpeciesColumnIndex(const DenseSpeciesTable& table, std::uint32_t componentKey) noexcept {
    const auto iterator = std::ranges::lower_bound(table.componentKeys, componentKey);
    if (iterator == table.componentKeys.end() || *iterator != componentKey) {
        return table.componentKeys.size();
    }
    return static_cast<std::size_t>(iterator - table.componentKeys.begin());
}

bool adjustCellComponentMass(world::MaterialFields& fields, std::uint32_t cellIndex, std::uint32_t componentKey,
                             double deltaKilograms) {
    const std::size_t totalCells = world::cellCount(fields);
    if (cellIndex >= totalCells || !std::isfinite(deltaKilograms) || deltaKilograms == 0.0) {
        return false;
    }
    const std::size_t begin = fields.componentOffsets[cellIndex];
    const std::size_t end = fields.componentOffsets[cellIndex + 1U];
    std::size_t insertPosition = begin;
    while (insertPosition < end && fields.components[insertPosition].component < componentKey) {
        ++insertPosition;
    }

    if (insertPosition < end && fields.components[insertPosition].component == componentKey) {
        const double nextMass = fields.components[insertPosition].kilograms + deltaKilograms;
        if (!std::isfinite(nextMass) || nextMass < 0.0) {
            return false;
        }
        if (nextMass > 0.0) {
            fields.components[insertPosition].kilograms = nextMass;
            return true;
        }
        fields.components.erase(fields.components.begin() + static_cast<std::ptrdiff_t>(insertPosition));
        for (std::size_t cursor = static_cast<std::size_t>(cellIndex) + 1U; cursor <= totalCells; ++cursor) {
            --fields.componentOffsets[cursor];
        }
        return true;
    }

    if (!(deltaKilograms > 0.0)) {
        return false;
    }
    fields.components.insert(fields.components.begin() + static_cast<std::ptrdiff_t>(insertPosition),
                             world::ComponentMass{componentKey, deltaKilograms});
    for (std::size_t cursor = static_cast<std::size_t>(cellIndex) + 1U; cursor <= totalCells; ++cursor) {
        ++fields.componentOffsets[cursor];
    }
    return true;
}

bool transferCellComponentMass(world::MaterialFields& fields, std::uint32_t donorCell, std::uint32_t receiverCell,
                               std::uint32_t componentKey, double massKilograms) {
    if (donorCell == receiverCell || !(massKilograms > 0.0) || !std::isfinite(massKilograms)) {
        return false;
    }
    const std::size_t donorBegin = fields.componentOffsets[donorCell];
    const std::size_t donorEnd = fields.componentOffsets[donorCell + 1U];
    std::size_t donorSlot = donorEnd;
    for (std::size_t slot = donorBegin; slot < donorEnd; ++slot) {
        if (fields.components[slot].component == componentKey) {
            donorSlot = slot;
            break;
        }
    }
    if (donorSlot == donorEnd || massKilograms >= fields.components[donorSlot].kilograms) {
        return false;
    }
    fields.components[donorSlot].kilograms -= massKilograms;
    if (!adjustCellComponentMass(fields, receiverCell, componentKey, massKilograms)) {
        fields.components[donorSlot].kilograms += massKilograms;
        return false;
    }
    return true;
}

std::expected<FamilyConservationAudit, std::string> verifyChemicalFamilyMassConservation(
    std::string_view stageName, const world::MaterialFields& beforeFields, const world::MaterialFields& afterFields,
    std::span<const thermodynamics::ComponentLaw> laws, double relativeTolerance) {
    std::map<std::uint64_t, world::CompensatedSum> beforeFamilies;
    std::map<std::uint64_t, world::CompensatedSum> afterFamilies;
    world::CompensatedSum beforeTotalSum{};
    world::CompensatedSum afterTotalSum{};

    for (const auto& entry : beforeFields.components) {
        const std::uint64_t bucket = thermodynamics::conservedChemicalFamilyBucket(laws, entry.component);
        world::accumulate(beforeFamilies[bucket], entry.kilograms);
        world::accumulate(beforeTotalSum, entry.kilograms);
    }
    for (const auto& entry : afterFields.components) {
        const std::uint64_t bucket = thermodynamics::conservedChemicalFamilyBucket(laws, entry.component);
        world::accumulate(afterFamilies[bucket], entry.kilograms);
        world::accumulate(afterTotalSum, entry.kilograms);
    }
    if (beforeFamilies.size() != afterFamilies.size()) {
        return std::unexpected(std::format("{} altered conserved chemical family inventory", stageName));
    }

    double maximumFamilyError = 0.0;
    for (const auto& [familyBucket, beforeSum] : beforeFamilies) {
        const auto match = afterFamilies.find(familyBucket);
        if (match == afterFamilies.end()) {
            return std::unexpected(std::format("{} lost conserved chemical family {}", stageName, familyBucket));
        }
        const double beforeMass = world::combined(beforeSum);
        const double afterMass = world::combined(match->second);
        const double denominator = std::max({std::abs(beforeMass), std::abs(afterMass), 1.0});
        const double relativeError = std::abs(afterMass - beforeMass) / denominator;
        if (!std::isfinite(relativeError) || relativeError > relativeTolerance) {
            return std::unexpected(
                std::format("{} violated mass conservation for chemical family {} (relativeError {:.3e} > {:.3e})",
                            stageName, familyBucket, relativeError, relativeTolerance));
        }
        maximumFamilyError = std::max(maximumFamilyError, relativeError);
    }

    const double totalBefore = world::combined(beforeTotalSum);
    const double totalAfter = world::combined(afterTotalSum);
    const double totalError =
        std::abs(totalAfter - totalBefore) / std::max({std::abs(totalBefore), std::abs(totalAfter), 1.0});
    if (!std::isfinite(totalError) || totalError > relativeTolerance) {
        return std::unexpected(std::format("{} violated total mass conservation (relativeError {:.3e} > {:.3e})",
                                           stageName, totalError, relativeTolerance));
    }
    return FamilyConservationAudit{
        .maximumFamilyMassRelativeError = maximumFamilyError,
        .totalMassRelativeError = totalError,
    };
}

} // namespace derivean::simulation::matter
