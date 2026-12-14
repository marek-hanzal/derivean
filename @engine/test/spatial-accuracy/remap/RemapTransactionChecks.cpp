#include "RemapControls.hpp"

#include "../SpatialReadingFixtures.hpp"
#include "RemapOverhang.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter-refinement/schema/MatterRefinement.hpp"
#include "matter-refinement/schema/MatterRefinementLimits.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <string>

namespace derivean::engine::test::spatialAccuracy::remap {
namespace {
using fixtures::checked;
using fixtures::require;

constexpr std::array selected{std::uint32_t{0}, std::uint32_t{1}};
constexpr std::array reversed{selected[1], selected[0]};
constexpr std::array upperOnly{selected[1]};
constexpr world::Vector3Double upperProbe{1.25, 0.125, 0.75};

bool sameBits(double first, double second) {
    return std::bit_cast<std::uint64_t>(first) == std::bit_cast<std::uint64_t>(second);
}

bool sameVector(world::Vector3Double first, world::Vector3Double second) {
    return sameBits(first.coordinateX, second.coordinateX) && sameBits(first.coordinateY, second.coordinateY) &&
           sameBits(first.coordinateZ, second.coordinateZ);
}

bool sameBox(world::SpaceBox first, world::SpaceBox second) {
    return sameVector(first.lowerMeters, second.lowerMeters) && sameVector(first.upperMeters, second.upperMeters);
}

void checkSameCandidate(const world::MatterRefinement& first, const world::MatterRefinement& second) {
    const auto& firstFields = *first.matter->fields;
    const auto& secondFields = *second.matter->fields;
    require(first.source == second.source && firstFields.revision == secondFields.revision &&
                first.matter->entries == second.matter->entries &&
                firstFields.componentOffsets == secondFields.componentOffsets &&
                firstFields.extents.size() == secondFields.extents.size(),
            "remap replay changed the source, layout entries, component offsets, or owner count");
    require(firstFields.fieldGradients.empty() && secondFields.fieldGradients.empty() &&
                firstFields.fieldGradientRanges.empty() && secondFields.fieldGradientRanges.empty(),
            "splitting motionless homogeneous matter introduced an affine field");
    require(std::ranges::equal(firstFields.components, secondFields.components,
                               [](const auto& left, const auto& right) {
                                   return left.component == right.component &&
                                          sameBits(left.kilograms, right.kilograms);
                               }),
            "owner order changed the component bits");
    for (std::size_t owner = 0; owner < firstFields.extents.size(); ++owner) {
        require(std::ranges::equal(firstFields.extents[owner].cornersMeters, secondFields.extents[owner].cornersMeters,
                                   sameVector) &&
                    sameBits(firstFields.internalEnergyJoules[owner], secondFields.internalEnergyJoules[owner]) &&
                    sameVector(firstFields.momentumKilogramMetersPerSecond[owner],
                               secondFields.momentumKilogramMetersPerSecond[owner]),
                "owner order changed the extent, energy, or momentum bits");
    }
    require(std::ranges::equal(first.changes, second.changes,
                               [](const auto& left, const auto& right) {
                                   return left.ancestorPoint == right.ancestorPoint &&
                                          left.childPoints == right.childPoints && sameBox(left.region, right.region);
                               }),
            "owner order changed provenance");
}

void checkProvenance(const world::MatterRefinement& result, const world::MatterView& source) {
    require(result.source == source && result.matter != source && result.matter->fields != source->fields &&
                result.matter->fields->revision == source->fields->revision,
            "private remap lost its source identity");
    require(result.matter->fields->extents.size() == source->fields->extents.size() + result.changes.size(),
            "private remap did not add one owner per split");
    require(result.work.parentsSplit == result.changes.size() &&
                result.work.childrenValidated == 2 * result.changes.size() &&
                result.work.indexReferencesBuilt == result.matter->entries.size(),
            "remap work counters disagree with the candidate");
    for (const auto& change : result.changes) {
        require(change.childPoints.size() == 2 && change.ancestorPoint < source->fields->extents.size() &&
                    change.childPoints[0] != change.childPoints[1] &&
                    sameBox(change.region, world::volumeBounds(source->fields->extents[change.ancestorPoint])),
                "split provenance lost its ancestor or closed footprint");
        const auto indexed = world::closedCandidates(*result.matter, change.region);
        for (const auto child : change.childPoints) {
            require(child < result.matter->fields->extents.size() && std::ranges::find(indexed, child) != indexed.end(),
                    "a derived child owner is absent from the rebuilt index");
        }
    }
}

void checkLateFailure(const world::MatterView& source, const world::MatterRefinement& whole) {
    auto constrainedLayout = source->layout;
    constrainedLayout.maximumReferences = whole.matter->entries.size() - 1;
    const auto constrained =
        checked(world::rebuildIndex(source, constrainedLayout), "give the remap one fewer index slot");
    const auto retained = checked(world::readPosition(constrained, upperProbe), "retain a pre-remap point read");
    const auto originalEntries = constrained->entries;
    const auto rejected = world::refineMatter(constrained, reversed);
    require(!rejected, "the two splits unexpectedly fit in the reduced index budget");
    require(rejected.error().find("spatial reference capacity") != std::string::npos, rejected.error());
    const auto after = checked(world::readPosition(constrained, upperProbe), "read the original owner after failure");
    require(retained.fields == source->fields && constrained->fields == retained.fields &&
                after.fields == retained.fields && constrained->entries == originalEntries && after.material &&
                retained.material && after.material->point == retained.material->point,
            "late rejection changed the retained physical or derived source");
    checkOverhangReading(constrained);

    const auto retryOne =
        checked(world::refineMatter(constrained, upperOnly), "retry with one split from the same view");
    checkProvenance(retryOne, constrained);
    require(retryOne.matter->fields->extents[0].cornersMeters == source->fields->extents[0].cornersMeters,
            "the retry changed the untouched lower owner");
    checkOverhangReading(retryOne.matter);

    constrainedLayout.maximumReferences = whole.matter->entries.size();
    const auto reopened =
        checked(world::rebuildIndex(constrained, constrainedLayout), "restore the missing reference slot");
    require(reopened->fields == constrained->fields, "changing only the budget replaced material fields");
    const auto retryAll =
        checked(world::refineMatter(reopened, reversed), "retry both splits from the retained fields");
    const auto fresh = checked(world::refineMatter(reopened, selected), "run a clean remap over the same fields");
    checkSameCandidate(retryAll, fresh);
    checkOverhangReading(retryAll.matter);
    std::printf("remap rollback | rejected at %zu references, retried both splits at %zu references\n",
                whole.matter->entries.size() - 1, whole.matter->entries.size());
}
} // namespace

void checkTransaction() {
    const auto overhang = makeOverhang();
    auto coarseLayout = overhang->layout;
    coarseLayout.cellWidthMeters = 16;
    const auto source = checked(world::rebuildIndex(overhang, coarseLayout), "assemble the constrained index fixture");
    const auto forward = checked(world::refineMatter(source, selected), "split the touching owners");
    const auto reverse =
        checked(world::refineMatter(source, reversed), "split the touching owners in the opposite order");
    checkProvenance(forward, source);
    checkProvenance(reverse, source);
    require(forward.changes.size() == 2 && forward.changes[0].ancestorPoint == 0 &&
                forward.changes[1].ancestorPoint == 1,
            "touching changes were not applied in canonical source order");
    checkSameCandidate(forward, reverse);
    // Two closed search regions can report the same owner. Repeating it must not consume a third split.
    constexpr std::array overlappingSelection{selected[1], selected[0], selected[1]};
    world::MatterRefinementLimits limits;
    limits.maximumResultPoints = forward.matter->fields->extents.size();
    const auto overlap = checked(world::refineMatter(source, overlappingSelection, limits),
                                 "split overlapping selections within the unique-owner budget");
    checkSameCandidate(forward, overlap);
    checkOverhangReading(forward.matter);
    checkLateFailure(source, forward);

    const auto point = checked(world::readPosition(forward.matter, upperProbe), "find a child through the new index");
    require(point.fields == forward.matter->fields && point.material, "new owner unavailable for the next remap");
    const std::array next{point.material->point};
    const auto further = checked(world::refineMatter(forward.matter, next), "remap using the new owner");
    checkProvenance(further, forward.matter);
    checkOverhangReading(further.matter);

    const auto alternate = checked(world::rebuildIndex(further.matter, overhang->layout), "reindex the refined state");
    require(alternate != further.matter && alternate->fields == further.matter->fields,
            "index-only change should retain remapped field identity");
    checkOverhangReading(alternate);
}
} // namespace derivean::engine::test::spatialAccuracy::remap
