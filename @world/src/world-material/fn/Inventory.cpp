#include "world-material/fn/StoreRange.hpp"

#include "world-archive/service/BlockStore.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-volume/fn/Partition.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

namespace derivean::world {
namespace {

bool validComposition(const MaterialComposition& composition) {
    double total = 0.;
    std::set<std::string> names;
    for (const auto& [name, fraction] : composition.massFractions) {
        if (name.empty() || !names.insert(name).second || !(fraction >= 0. && fraction <= 1.)) {
            return false;
        }
        total += fraction;
    }
    // With nonnegative masses, the two sums each incur at most (n - 1) first-order
    // rounding errors and the normalized sum one division error, each at most epsilon/2.
    // Two extra epsilon cover higher orders at the supported recipe sizes.
    return std::abs(total - 1.) <= (composition.massFractions.size() + 1) * std::numeric_limits<double>::epsilon();
}

} // namespace

bool validContribution(const MaterialInventory& inventory, const MaterialContribution& contribution) {
    return validPortion(inventory, contribution.portion) &&
           std::ranges::find(inventory.definitions, contribution.identity, &MaterialDefinition::identity) !=
               inventory.definitions.end();
}

bool validPortion(const MaterialInventory& inventory, const MaterialPortion& portion) {
    if (!inventory.grid || inventory.grid->sphericalRadiiMeters.empty() || portion.entrySide > 6 ||
        (portion.throughSide != 6 && (portion.throughSide >= 4 || portion.entrySide != 6))) {
        return false;
    }
    const auto limit = inventory.grid->transitionIntervals + inventory.grid->sphericalRadiiMeters.size() - 1;
    const bool lateral = portion.entrySide < 4 || portion.throughSide < 4;
    return (lateral ? portion.entryRadialIndex < limit && portion.donorRadialIndex < limit
                    : !portion.entryRadialIndex && !portion.donorRadialIndex) &&
           (portion.entrySide < 6
                ? portion.transportedVolumeCubicMeters > 0. && std::isfinite(portion.transportedVolumeCubicMeters)
                : portion.transportedVolumeCubicMeters == 0.) &&
           portion.composition < inventory.compositions.size() && portion.originEvent < inventory.events.size() &&
           validAddress(*inventory.grid, portion.origin) && portion.balance.mass > 0;
}

namespace {
std::size_t planeIndex(const MaterialInventory& inventory, const VolumeAddress& address) {
    return static_cast<std::size_t>(address.root[1]) * inventory.grid->panelWidth + address.root[0];
}

void appendCode(MaterialBlock& block, std::size_t definition) {
    const auto entry = std::ranges::find(block.palette, definition);
    const auto code = static_cast<std::size_t>(entry - block.palette.begin()) + 1;
    if (entry == block.palette.end()) {
        block.palette.push_back(definition);
    }
    if (auto* small = std::get_if<std::vector<std::uint8_t>>(&block.codes)) {
        if (code <= std::numeric_limits<std::uint8_t>::max()) {
            small->push_back(static_cast<std::uint8_t>(code));
            return;
        }
        block.codes = std::vector<std::size_t>(small->begin(), small->end());
    }
    std::get<std::vector<std::size_t>>(block.codes).push_back(code);
}

} // namespace

std::optional<MaterialInventory> makeInventory(std::shared_ptr<const WorldGrid> grid,
                                               std::vector<MaterialDefinition> definitions,
                                               std::vector<MaterialComposition> compositions,
                                               std::vector<std::string> events) {
    std::set<MaterialIdentity> identities;
    for (const auto& definition : definitions) {
        if (definition.identity.name.empty() || !definition.identity.version || definition.structure.empty() ||
            !identities.insert(definition.identity).second) {
            return {};
        }
    }
    if (!grid || !std::ranges::all_of(compositions, validComposition) ||
        std::ranges::any_of(events, [](const auto& event) {
            return event.empty();
        })) {
        return {};
    }
    return MaterialInventory{std::move(grid), std::move(definitions), std::move(compositions), std::move(events), {}};
}

std::shared_ptr<const MaterialBlock> readBlock(const MaterialInventory& inventory, std::uint32_t block,
                                               std::uint32_t plane) {
    const auto& planes = inventory.blocks.at(block);
    if (plane < planes.size() && planes[plane]) {
        return planes[plane];
    }
    return inventory.backing ? inventory.backing->read({block, plane}) : nullptr;
}

// Only blocks allocated as mutable MaterialBlock instances enter the directory.
// A shared block is immutable until a writer detaches it.
MaterialBlock& writableBlock(MaterialInventory& inventory, const VolumeAddress& address) {
    auto& planes = inventory.blocks.at(address.block);
    auto plane = address.root[2];
    if (planes.size() <= plane) {
        planes.resize(plane + 1);
    }
    auto& entry = planes[plane];
    if (!entry) {
        const auto stored = readBlock(inventory, address.block, plane);
        entry = stored ? std::make_shared<MaterialBlock>(*stored) : std::make_shared<MaterialBlock>();
    }
    if (entry.use_count() > 1) {
        entry = std::make_shared<MaterialBlock>(*entry);
    }
    return *std::const_pointer_cast<MaterialBlock>(entry);
}

bool assignMaterial(MaterialInventory& inventory, const VolumeAddress& address,
                    std::span<const MaterialContribution> contributions, bool mixed) {
    if (std::ranges::any_of(contributions, [](const auto& entry) {
            return entry.portion.identifier != 0;
        })) {
        return false;
    }
    return storage::storeRange(inventory, address, contributions, mixed);
}

bool storage::storeRange(MaterialInventory& inventory, const VolumeAddress& address,
                         std::span<const MaterialContribution> contributions, bool mixed) {
    if (!inventory.grid || !validAddress(*inventory.grid, address) || address.horizontalLevel || address.depthLevel ||
        (mixed && contributions.size() < 2)) {
        return false;
    }
    const auto resolve = [&](const auto& contribution) {
        return std::ranges::find(inventory.definitions, contribution.identity, &MaterialDefinition::identity);
    };
    for (const auto& contribution : contributions) {
        if (!validContribution(inventory, contribution)) {
            return false;
        }
    }
    const auto required = std::ranges::count_if(contributions, [](const auto& entry) {
        return !entry.portion.identifier;
    });
    if (static_cast<std::uint64_t>(required) > std::numeric_limits<std::uint64_t>::max() - inventory.nextIdentifier) {
        return false;
    }
    auto& block = writableBlock(inventory, address);
    if (block.ranges.empty()) {
        const auto width = static_cast<std::size_t>(inventory.grid->panelWidth);
        block.ranges.resize(width * width);
        block.portions.reserve(width * width);
        std::get<std::vector<std::uint8_t>>(block.codes).reserve(width * width);
    }
    auto& range = block.ranges[planeIndex(inventory, address)];
    if (range.state != MaterialState::Unavailable) {
        return false;
    }
    const auto first = block.portions.size();
    for (const auto& contribution : contributions) {
        appendCode(block, resolve(contribution) - inventory.definitions.begin());
        block.portions.push_back(contribution.portion);
        if (!block.portions.back().identifier) {
            block.portions.back().identifier = inventory.nextIdentifier++;
        }
    }
    const auto state = contributions.empty()       ? MaterialState::Empty
                       : contributions.size() == 1 ? MaterialState::Single
                       : mixed                     ? MaterialState::Mixture
                                                   : MaterialState::Separate;
    range = {first, contributions.size(), state};
    return true;
}

void readMaterialRange(const MaterialInventory& inventory, const VolumeAddress& address, MaterialView& view) {
    if (!inventory.grid || !validAddress(*inventory.grid, address)) {
        view = {};
        return;
    }
    const auto plane = address.root[2];
    if (view.inventory != &inventory || view.owner.block != address.block || view.owner.root[2] != plane) {
        view = {};
        view.inventory = &inventory;
        const auto& planes = inventory.blocks[address.block];
        if (plane < planes.size() && planes[plane]) {
            view.block = planes[plane].get();
        } else if (inventory.backing) {
            view.pinned = inventory.backing->read({address.block, plane});
            view.block = view.pinned.get();
        }
    }
    view.owner = baseVolume(address);
    if (!view.block || view.block->ranges.empty()) {
        return;
    }
    const auto& block = *view.block;
    const auto& range = block.ranges[planeIndex(inventory, address)];
    view.state = range.state;
    view.first = range.first;
    view.portions = std::span(block.portions).subspan(range.first, range.count);
}

MaterialView materialAt(const MaterialInventory& inventory, const VolumeAddress& address) {
    MaterialView view{};
    readMaterialRange(inventory, address, view);
    return view;
}

const MaterialDefinition& definitionAt(const MaterialView& view, std::size_t index) {
    if (index >= view.portions.size()) {
        throw std::out_of_range("Unknown material contribution");
    }
    return definitionAt(*view.inventory, *view.block, view.first + index);
}

const MaterialDefinition& definitionAt(const MaterialInventory& inventory, const MaterialBlock& block,
                                       std::size_t portionIndex) {
    const auto code = std::visit(
        [&](const auto& codes) -> std::size_t {
            return codes.at(portionIndex);
        },
        block.codes);
    return inventory.definitions.at(block.palette.at(code - 1));
}

std::optional<double> specificInternalEnergyJoulesPerKilogram(const MaterialView& view) {
    if (view.portions.size() == 1 && view.portions.front().balance.mass > 0) {
        const auto& balance = view.portions.front().balance;
        return specificEnergyJoulesPerKilogram(balance.internalEnergy, balance.mass);
    }
    double mass = 0., internalEnergy = 0.;
    for (const auto& portion : view.portions) {
        mass += massKilograms(portion.balance);
        internalEnergy += internalEnergyJoules(portion.balance);
    }
    if (!(mass > 0. && std::isfinite(mass) && std::isfinite(internalEnergy / mass))) {
        return {};
    }
    return internalEnergy / mass;
}

} // namespace derivean::world
