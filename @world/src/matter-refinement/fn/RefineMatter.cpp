#include "matter-refinement/fn/RefineMatter.hpp"
#include "affine-restriction/fn/RestrictMaterialFields.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "material-subdivision/fn/SubdivideMaterialVolume.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-field/schema/MaterialFieldGradient.hpp"
#include "matter-refinement/schema/MatterPartitionChange.hpp"
#include "matter-refinement/schema/MatterRefinement.hpp"
#include "matter-refinement/schema/MatterRefinementLimits.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/ComponentMass.hpp"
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
namespace {
std::size_t childInputBytes(const std::vector<MaterialPointInput>& children) {
    auto bytes = children.capacity() * sizeof(MaterialPointInput);
    for (const auto& child : children) {
        bytes += child.components.capacity() * sizeof(ComponentMass);
        bytes += child.fieldGradients.capacity() * sizeof(MaterialFieldGradient);
    }
    return bytes;
}
} // namespace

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
    const auto resolution = limits.resolutionMeters;
    if (!finitePosition(resolution) ||
        !(resolution.coordinateX > 0 && resolution.coordinateY > 0 && resolution.coordinateZ > 0)) {
        return std::unexpected("refinement resolution scales must be positive finite lengths");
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
    auto retainedStageBytes = indexStorageBytes(*snapshot) + selected.capacity() * sizeof(std::uint32_t);
    {
        const auto tolerance = rationalCoordinate(limits.relativeTolerance);
        const auto origin = exactMaterialFieldPosition(limits.angularMomentumOriginMeters);
        ExactMaterialFieldVector inverseSquaredResolution = exactMaterialFieldPosition(resolution);
        for (auto& scale : inverseSquaredResolution) {
            scale = 1 / ExactMaterialFieldNumber(scale * scale);
        }
        std::vector<MaterialPointInput> children;
        children.reserve(2 * selected.size());
        result.changes.reserve(selected.size());
        auto nextAppendedPoint = fields.extents.size();
        for (const auto owner : selected) {
            const auto& parent = fields.extents[owner];
            const auto subdivision = subdivideMaterialVolume(parent, inverseSquaredResolution);
            if (!subdivision) {
                return std::unexpected("owner " + std::to_string(owner) + ": " + subdivision.error());
            }
            const auto extents = subdivision->children();
            const auto appendedCount = extents.size() - 1;
            if (appendedCount > pointLimit - nextAppendedPoint) {
                return std::unexpected("refinement point capacity exceeded");
            }
            const auto firstChild = children.size();
            children.resize(firstChild + extents.size());
            const auto output = std::span(children).subspan(firstChild);
            if (const auto restricted = restrictMaterialFields(fields, owner, extents, output, origin, tolerance);
                !restricted) {
                return std::unexpected("owner " + std::to_string(owner) + ": " + restricted.error());
            }
            auto& change = result.changes.emplace_back(MatterPartitionChange{
                owner, {{owner}, static_cast<std::uint32_t>(extents.size())}, volumeBounds(parent)});
            for (std::size_t child = 1; child < extents.size(); ++child) {
                change.childPoints.points[child] = static_cast<std::uint32_t>(nextAppendedPoint++);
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
        snapshot->fields = buildRefinedInventory(fields, result.changes, **validated);
        result.work.childrenValidated = children.size();
        result.work.candidateFieldBytes = materialStorageBytes(*snapshot->fields);
        result.work.partitionChangeBytes = result.changes.capacity() * sizeof(MatterPartitionChange);
        retainedStageBytes += result.work.candidateFieldBytes + result.work.partitionChangeBytes;
        result.work.peakCandidateBytes =
            retainedStageBytes + childInputBytes(children) + materialStorageBytes(**validated);
    }
    // Both exact partitions keep every new support inside its already validated parent.
    // Rebuild the derived index using that proof, without rerunning pairwise overlap tests on unrelated owners.
    auto indexed = rebuildIndex(std::move(snapshot), source->layout);
    if (!indexed) {
        return std::unexpected("refinement index: " + indexed.error());
    }

    result.matter = std::move(*indexed);
    result.work.parentsSplit = selected.size();
    result.work.indexReferencesBuilt = result.matter->entries.size();
    result.work.copiedFieldBytes = fieldPayloadBytes(fields);
    result.work.candidateIndexBytes = indexStorageBytes(*result.matter);
    result.work.peakCandidateBytes =
        std::max(result.work.peakCandidateBytes, retainedStageBytes + result.work.candidateIndexBytes);
    return result;
} catch (const std::bad_alloc&) {
    return std::unexpected("refinement allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("refinement storage capacity exceeded");
}
} // namespace derivean::world
