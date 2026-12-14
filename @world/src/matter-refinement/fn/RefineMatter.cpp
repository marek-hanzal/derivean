#include "matter-refinement/fn/RefineMatter.hpp"
#include "affine-restriction/fn/RestrictMaterialFields.hpp"
#include "material-bisection/fn/BisectMaterialVolume.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-refinement/schema/MatterPartitionChange.hpp"
#include "matter-refinement/schema/MatterRefinement.hpp"
#include "matter-refinement/schema/MatterRefinementLimits.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refined-inventory/fn/BuildRefinedInventory.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "spatial-index/schema/MatterSnapshot.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <limits>
#include <memory>
#include <new>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace derivean::world {
std::expected<MatterRefinement, std::string> refineMatter(const MatterView& source,
                                                          std::span<const std::uint32_t> owners,
                                                          MatterRefinementLimits limits) try {
    if (!source || !source->fields) {
        return std::unexpected("refinement requires a source matter view");
    }
    if (!(limits.relativeTolerance >= 0 && limits.relativeTolerance < 1) ||
        !finitePosition(limits.angularMomentumOriginMeters)) {
        return std::unexpected("invalid refinement tolerance or angular momentum origin");
    }
    const auto& fields = *source->fields;
    std::vector<std::uint32_t> selected(owners.begin(), owners.end());
    std::ranges::sort(selected);
    selected.erase(std::ranges::unique(selected).begin(), selected.end());
    if (!selected.empty() && selected.back() >= fields.extents.size()) {
        return std::unexpected("refinement owner is outside the source view");
    }
    const auto pointLimit =
        std::min<std::size_t>(limits.maximumResultPoints, std::numeric_limits<std::uint32_t>::max());
    if (fields.extents.size() > pointLimit || selected.size() > pointLimit - fields.extents.size()) {
        return std::unexpected("refinement point capacity exceeded");
    }
    MatterRefinement result{source, source, {}, {}};
    if (selected.empty()) {
        return result;
    }

    auto snapshot = std::make_shared<MatterSnapshot>();
    snapshot->layout = source->layout;
    {
        const auto tolerance = rationalCoordinate(limits.relativeTolerance);
        const auto origin = exactMaterialFieldPosition(limits.angularMomentumOriginMeters);
        std::vector<MaterialPointInput> children;
        children.reserve(2 * selected.size());
        result.changes.reserve(selected.size());
        for (const auto owner : selected) {
            const auto& parent = fields.extents[owner];
            const auto extents = bisectMaterialVolume(parent);
            if (!extents) {
                return std::unexpected("owner " + std::to_string(owner) + ": " + extents.error());
            }
            auto restricted = restrictMaterialFields(fields, owner, *extents, origin, tolerance);
            if (!restricted) {
                return std::unexpected("owner " + std::to_string(owner) + ": " + restricted.error());
            }
            const auto appendedPoint = static_cast<std::uint32_t>(fields.extents.size() + result.changes.size());
            result.changes.push_back({owner, {owner, appendedPoint}, volumeBounds(parent)});
            for (auto& child : *restricted) {
                children.push_back(std::move(child));
            }
        }

        const auto validated = assembleMaterialFields(children, fields.revision);
        if (!validated) {
            return std::unexpected("refinement child inventory: " + validated.error());
        }
        for (std::uint32_t child = 0; child < children.size(); ++child) {
            // Affine traces are checked by assembly. Uniform inventory can be valid even when a density is unreadable.
            if (children[child].fieldGradients.empty()) {
                const auto trace =
                    sampleMaterialField(**validated, child, children[child].extent.cornersMeters.front());
                if (!trace) {
                    return std::unexpected("refinement child " + std::to_string(child) + " trace: " + trace.error());
                }
            }
        }
        snapshot->fields = buildRefinedInventory(fields, selected, **validated);
        result.work.childrenValidated = children.size();
    }
    // The exact in-edge split proves that every new support is a subset of its already validated parent.
    // Rebuild the derived index using that proof, without rerunning pairwise overlap tests on unrelated owners.
    auto indexed = rebuildIndex(std::move(snapshot), source->layout);
    if (!indexed) {
        return std::unexpected("refinement index: " + indexed.error());
    }

    result.matter = std::move(*indexed);
    result.work.parentsSplit = selected.size();
    result.work.indexReferencesBuilt = result.matter->entries.size();
    result.work.copiedFieldBytes = fieldPayloadBytes(fields);
    result.work.candidateFieldBytes = materialStorageBytes(*result.matter->fields);
    result.work.candidateIndexBytes = indexStorageBytes(*result.matter);
    result.work.partitionChangeBytes = result.changes.capacity() * sizeof(MatterPartitionChange);
    return result;
} catch (const std::bad_alloc&) {
    return std::unexpected("refinement allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("refinement storage capacity exceeded");
}
} // namespace derivean::world
