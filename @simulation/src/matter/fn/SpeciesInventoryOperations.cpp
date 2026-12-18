// Cohesive planetary species-inventory table & mass conservation owner (~335 lines): unpacks/repacks dense species
// tables, updates per-cell species masses, and verifies exact species & chemical-family conservation without RB-trees.
#include "matter/fn/SpeciesInventoryOperations.hpp"

#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"

#include <algorithm>
#include <array>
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

namespace {

template <typename KeyType, typename LabelFormatter>
std::expected<double, std::string> verifyDirectAndOverflowTotals(
    std::string_view stageName, std::string_view inventoryName, std::uint32_t directSlotCount,
    std::span<const KeyType> directKeys, std::span<const world::CompensatedSum> beforeDirect,
    std::span<const world::CompensatedSum> afterDirect, std::span<const bool> beforeDirectPresent,
    std::span<const bool> afterDirectPresent, const std::map<KeyType, world::CompensatedSum>& beforeOverflow,
    const std::map<KeyType, world::CompensatedSum>& afterOverflow, double relativeTolerance,
    LabelFormatter&& formatBucketLabel) {
    double maximumRelativeError = 0.0;
    const auto checkBucket = [&](KeyType key, double beforeMass, double afterMass) -> std::expected<void, std::string> {
        const double denominator = std::max({std::abs(beforeMass), std::abs(afterMass), 1.0});
        const double relativeError = std::abs(afterMass - beforeMass) / denominator;
        if (!std::isfinite(relativeError) || relativeError > relativeTolerance) {
            return std::unexpected(std::format("{} violated mass conservation for {} (relativeError {:.3e} > {:.3e})",
                                               stageName, formatBucketLabel(key), relativeError, relativeTolerance));
        }
        maximumRelativeError = std::max(maximumRelativeError, relativeError);
        return {};
    };

    for (std::uint32_t slot = 0U; slot < directSlotCount; ++slot) {
        if (beforeDirectPresent[slot] != afterDirectPresent[slot]) {
            return std::unexpected(std::format("{} altered conserved {} inventory", stageName, inventoryName));
        }
        if (beforeDirectPresent[slot]) {
            if (auto checked = checkBucket(directKeys[slot], world::combined(beforeDirect[slot]),
                                           world::combined(afterDirect[slot]));
                !checked) {
                return std::unexpected(std::move(checked.error()));
            }
        }
    }
    if (beforeOverflow.size() != afterOverflow.size()) {
        return std::unexpected(std::format("{} altered conserved {} inventory", stageName, inventoryName));
    }
    for (const auto& [key, beforeSum] : beforeOverflow) {
        const auto match = afterOverflow.find(key);
        if (match == afterOverflow.end()) {
            return std::unexpected(std::format("{} lost conserved {}", stageName, formatBucketLabel(key)));
        }
        if (auto checked = checkBucket(key, world::combined(beforeSum), world::combined(match->second)); !checked) {
            return std::unexpected(std::move(checked.error()));
        }
    }
    return maximumRelativeError;
}

} // namespace

std::expected<FamilyConservationAudit, std::string> verifyChemicalFamilyMassConservation(
    std::string_view stageName, const world::MaterialFields& beforeFields, const world::MaterialFields& afterFields,
    std::span<const thermodynamics::ComponentLaw> laws, double relativeTolerance,
    std::span<const ExternalFamilyMassDelta> externalFamilyMassDeltas) {
    constexpr std::uint32_t directSpeciesCapacity = 64U;
    std::array<std::uint8_t, directSpeciesCapacity> directFamilySlots{};
    std::array<std::uint64_t, directSpeciesCapacity> uniqueDirectBuckets{};
    std::uint32_t uniqueDirectBucketCount = 0U;
    for (std::uint32_t componentKey = 0U; componentKey < directSpeciesCapacity; ++componentKey) {
        const std::uint64_t bucket = thermodynamics::conservedChemicalFamilyBucket(laws, componentKey);
        std::uint32_t slot = uniqueDirectBucketCount;
        for (std::uint32_t existing = 0U; existing < uniqueDirectBucketCount; ++existing) {
            if (uniqueDirectBuckets[existing] == bucket) {
                slot = existing;
                break;
            }
        }
        if (slot == uniqueDirectBucketCount) {
            uniqueDirectBuckets[uniqueDirectBucketCount++] = bucket;
        }
        directFamilySlots[componentKey] = static_cast<std::uint8_t>(slot);
    }

    std::array<world::CompensatedSum, directSpeciesCapacity> beforeDirectFamilies{};
    std::array<world::CompensatedSum, directSpeciesCapacity> afterDirectFamilies{};
    std::array<bool, directSpeciesCapacity> beforeDirectPresent{};
    std::array<bool, directSpeciesCapacity> afterDirectPresent{};
    std::map<std::uint64_t, world::CompensatedSum> beforeOverflowFamilies;
    std::map<std::uint64_t, world::CompensatedSum> afterOverflowFamilies;
    world::CompensatedSum beforeTotalSum{};
    world::CompensatedSum afterTotalSum{};

    for (const auto& entry : beforeFields.components) {
        if (entry.component < directSpeciesCapacity) {
            const std::uint8_t slot = directFamilySlots[entry.component];
            beforeDirectPresent[slot] = true;
            world::accumulate(beforeDirectFamilies[slot], entry.kilograms);
        } else {
            const std::uint64_t bucket = thermodynamics::conservedChemicalFamilyBucket(laws, entry.component);
            world::accumulate(beforeOverflowFamilies[bucket], entry.kilograms);
        }
        world::accumulate(beforeTotalSum, entry.kilograms);
    }
    for (const auto& externalDelta : externalFamilyMassDeltas) {
        if (!(externalDelta.massKilograms != 0.0) || !std::isfinite(externalDelta.massKilograms)) {
            continue;
        }
        bool matchedDirectBucket = false;
        for (std::uint32_t slot = 0U; slot < uniqueDirectBucketCount; ++slot) {
            if (uniqueDirectBuckets[slot] == externalDelta.familyBucket) {
                if (externalDelta.massKilograms > 0.0) {
                    beforeDirectPresent[slot] = true;
                }
                world::accumulate(beforeDirectFamilies[slot], externalDelta.massKilograms);
                matchedDirectBucket = true;
                break;
            }
        }
        if (!matchedDirectBucket) {
            world::accumulate(beforeOverflowFamilies[externalDelta.familyBucket], externalDelta.massKilograms);
        }
        world::accumulate(beforeTotalSum, externalDelta.massKilograms);
    }
    for (const auto& entry : afterFields.components) {
        if (entry.component < directSpeciesCapacity) {
            const std::uint8_t slot = directFamilySlots[entry.component];
            afterDirectPresent[slot] = true;
            world::accumulate(afterDirectFamilies[slot], entry.kilograms);
        } else {
            const std::uint64_t bucket = thermodynamics::conservedChemicalFamilyBucket(laws, entry.component);
            world::accumulate(afterOverflowFamilies[bucket], entry.kilograms);
        }
        world::accumulate(afterTotalSum, entry.kilograms);
    }

    auto familyError = verifyDirectAndOverflowTotals<std::uint64_t>(
        stageName, "chemical family", uniqueDirectBucketCount, uniqueDirectBuckets, beforeDirectFamilies,
        afterDirectFamilies, beforeDirectPresent, afterDirectPresent, beforeOverflowFamilies, afterOverflowFamilies,
        relativeTolerance, [](std::uint64_t bucket) {
            return std::format("chemical family {}", bucket);
        });
    if (!familyError) {
        return std::unexpected(std::move(familyError.error()));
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
        .maximumFamilyMassRelativeError = *familyError,
        .totalMassRelativeError = totalError,
    };
}

std::expected<double, std::string> verifyExactSpeciesMassConservation(std::string_view stageName,
                                                                      const world::MaterialFields& beforeFields,
                                                                      const world::MaterialFields& afterFields,
                                                                      double relativeTolerance) {
    constexpr std::uint32_t directSpeciesCapacity = 64U;
    std::array<std::uint32_t, directSpeciesCapacity> directKeys{};
    for (std::uint32_t key = 0U; key < directSpeciesCapacity; ++key) {
        directKeys[key] = key;
    }
    std::array<world::CompensatedSum, directSpeciesCapacity> beforeDirect{};
    std::array<world::CompensatedSum, directSpeciesCapacity> afterDirect{};
    std::array<bool, directSpeciesCapacity> beforeDirectPresent{};
    std::array<bool, directSpeciesCapacity> afterDirectPresent{};
    std::map<std::uint32_t, world::CompensatedSum> beforeOverflow;
    std::map<std::uint32_t, world::CompensatedSum> afterOverflow;
    for (const auto& entry : beforeFields.components) {
        if (entry.component < directSpeciesCapacity) {
            beforeDirectPresent[entry.component] = true;
            world::accumulate(beforeDirect[entry.component], entry.kilograms);
        } else {
            world::accumulate(beforeOverflow[entry.component], entry.kilograms);
        }
    }
    for (const auto& entry : afterFields.components) {
        if (entry.component < directSpeciesCapacity) {
            afterDirectPresent[entry.component] = true;
            world::accumulate(afterDirect[entry.component], entry.kilograms);
        } else {
            world::accumulate(afterOverflow[entry.component], entry.kilograms);
        }
    }
    return verifyDirectAndOverflowTotals<std::uint32_t>(
        stageName, "species", directSpeciesCapacity, directKeys, beforeDirect, afterDirect, beforeDirectPresent,
        afterDirectPresent, beforeOverflow, afterOverflow, relativeTolerance, [](std::uint32_t key) {
            return std::format("species {}", key);
        });
}

} // namespace derivean::simulation::matter
