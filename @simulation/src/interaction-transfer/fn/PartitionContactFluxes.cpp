// Keep the 261-line partition together so boundary processing and work accounting share one owner.
#include "interaction-transfer/fn/PartitionContactFluxes.hpp"
#include "interaction-transfer/fn/ContactFootprint.hpp"
#include "interaction-transfer/schema/SelectedContactFlux.hpp"
#include "material-geometry/schema/ExactPosition.hpp"
#include "matter-contact/fn/ContactPolygon.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "matter-section/fn/RoundFaceRoot.hpp"
#include "refinement-flux/schema/ComponentFluxDensity.hpp"
#include "refinement-flux/schema/ContactFluxTransfer.hpp"
#include "sample-time/schema/ExactSeconds.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <set>
#include <span>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace derivean::simulation::transfer::detail {
namespace {
constexpr std::size_t maximumPartitionOperations = 65'536;

auto contactPair(const SelectedContactFlux& contact) {
    return std::tie(contact.flux.firstPoint, contact.flux.secondPoint);
}

auto patchKey(const SelectedContactFlux& contact) {
    // The full face clipped to the patch's tight exact bounds gives the same patch.
    return std::tie(contact.flux.firstPoint, contact.flux.secondPoint, contact.bounds.lowerMeters,
                    contact.bounds.upperMeters);
}

bool sameRates(const ContactFluxTransfer& first, const ContactFluxTransfer& second) {
    return first.internalEnergyJoulesPerSquareMeterSecond == second.internalEnergyJoulesPerSquareMeterSecond &&
           first.kineticEnergyJoulesPerSquareMeterSecond == second.kineticEnergyJoulesPerSquareMeterSecond &&
           first.momentumKilogramMetersPerSecondPerSquareMeterSecond ==
               second.momentumKilogramMetersPerSecondPerSquareMeterSecond &&
           std::ranges::equal(first.components, second.components,
                              [](const ComponentFluxDensity& left, const ComponentFluxDensity& right) {
                                  return left.component == right.component &&
                                         left.kilogramsPerSquareMeterSecond == right.kilogramsPerSquareMeterSecond;
                              });
}

std::unexpected<std::string> conflictingProposals() {
    return std::unexpected<std::string>("overlapping refinement flux proposals on one contact with conflicting rates "
                                        "or without an explicit contact selection");
}

std::expected<std::vector<SelectedContactFlux>, std::string> mergeDuplicatePatches(
    std::vector<SelectedContactFlux> selected) {
    std::ranges::sort(selected, [](const auto& first, const auto& second) {
        return std::tuple_cat(patchKey(first), std::tie(first.flux.beginSeconds, first.flux.endSeconds)) <
               std::tuple_cat(patchKey(second), std::tie(second.flux.beginSeconds, second.flux.endSeconds));
    });
    std::vector<SelectedContactFlux> partition;
    partition.reserve(selected.size());
    for (std::size_t index = 0; index < selected.size();) {
        auto& current = selected[index++];
        if (index == selected.size() || patchKey(selected[index]) != patchKey(current) ||
            selected[index].flux.beginSeconds >= current.flux.endSeconds) {
            partition.push_back(std::move(current));
            continue;
        }
        std::vector<time::ExactSeconds> boundaries{current.flux.beginSeconds, current.flux.endSeconds};
        auto end = current.flux.endSeconds;
        do {
            const auto& duplicate = selected[index++];
            if (!current.explicitSelection || !duplicate.explicitSelection ||
                !sameRates(current.flux, duplicate.flux)) {
                return conflictingProposals();
            }
            boundaries.push_back(duplicate.flux.beginSeconds);
            boundaries.push_back(duplicate.flux.endSeconds);
            end = std::max(end, duplicate.flux.endSeconds);
        } while (index < selected.size() && patchKey(selected[index]) == patchKey(current) &&
                 selected[index].flux.beginSeconds < end);
        // Energy settlement needs every declared time boundary even when equal rates overlap.
        std::ranges::sort(boundaries);
        boundaries.erase(std::ranges::unique(boundaries).begin(), boundaries.end());
        for (std::size_t boundary = 1; boundary < boundaries.size(); ++boundary) {
            current.flux.beginSeconds = boundaries[boundary - 1];
            current.flux.endSeconds = boundaries[boundary];
            partition.push_back(current);
        }
    }
    return partition;
}

std::unexpected<std::string> exhaustedPartitionWork() {
    return std::unexpected<std::string>("interaction contact partition work limit exhausted");
}

std::expected<bool, std::string> needsSpatialPartition(std::span<const SelectedContactFlux> patches,
                                                       std::size_t& remainingWork) {
    bool overlaps = false;
    for (std::size_t index = 0; index < patches.size(); ++index) {
        const auto& first = patches[index];
        for (std::size_t other = index + 1; other < patches.size(); ++other) {
            const auto& second = patches[other];
            if (first.flux.endSeconds <= second.flux.beginSeconds) {
                break;
            }
            if (remainingWork == 0) {
                return exhaustedPartitionWork();
            }
            --remainingWork;
            if (!contactFootprintsOverlap(first.polygon, first.bounds, second.bounds)) {
                continue;
            }
            if (!first.explicitSelection || !second.explicitSelection || !sameRates(first.flux, second.flux)) {
                return conflictingProposals();
            }
            overlaps = true;
        }
    }
    return overlaps;
}

constexpr auto coveringPatchFirst = [](const SelectedContactFlux* first, const SelectedContactFlux* second) {
    if (first->flux.areaSquareMeters != second->flux.areaSquareMeters) {
        return first->flux.areaSquareMeters > second->flux.areaSquareMeters;
    }
    return patchKey(*first) < patchKey(*second);
};

// The earlier duplicate pass prevents identical footprints from being active together.
using ActiveContactPatches = std::set<const SelectedContactFlux*, decltype(coveringPatchFirst)>;

std::expected<void, std::string> appendWindow(const ActiveContactPatches& active, const time::ExactSeconds& begin,
                                              const time::ExactSeconds& end,
                                              std::vector<ContactFluxTransfer>& transfers, std::size_t& remainingWork) {
    if (remainingWork == 0) {
        return exhaustedPartitionWork();
    }
    --remainingWork;
    // The first footprint is intact. Use its already evaluated exact centroid and rounded area.
    auto current = active.begin();
    auto whole = (*current)->flux;
    whole.beginSeconds = begin;
    whole.endSeconds = end;
    transfers.push_back(std::move(whole));

    for (++current; current != active.end(); ++current) {
        const auto& patch = **current;
        std::vector<world::ContactPolygon> pieces{patch.polygon.get()};
        for (auto earlier = active.begin(); earlier != current && !pieces.empty(); ++earlier) {
            std::vector<world::ContactPolygon> uncovered;
            if (pieces.size() > remainingWork) {
                return exhaustedPartitionWork();
            }
            remainingWork -= pieces.size();
            for (auto& piece : pieces) {
                subtractContactFootprint(std::move(piece), (*earlier)->bounds, uncovered);
            }
            pieces = std::move(uncovered);
        }
        if (pieces.size() > remainingWork) {
            return exhaustedPartitionWork();
        }
        remainingWork -= pieces.size();
        for (const auto& piece : pieces) {
            const auto twiceArea = world::twiceContactAreaVector(piece);
            auto transfer = patch.flux;
            transfer.beginSeconds = begin;
            transfer.endSeconds = end;
            transfer.areaSquareMeters = world::roundFaceRoot(world::faceDotProduct(twiceArea, twiceArea) / 4);
            if (!(transfer.areaSquareMeters > 0) || !std::isfinite(transfer.areaSquareMeters)) {
                return std::unexpected("unrepresentable positive contact area after overlap partition");
            }
            transfer.positionMeters = world::contactCentroid(piece, twiceArea);
            transfers.push_back(std::move(transfer));
        }
    }
    return {};
}

std::expected<void, std::string> appendSpatialPartition(std::span<const SelectedContactFlux> patches,
                                                        std::vector<ContactFluxTransfer>& transfers,
                                                        std::size_t& remainingWork) {
    std::vector<const SelectedContactFlux*> ending;
    ending.reserve(patches.size());
    for (const auto& patch : patches) {
        ending.push_back(&patch);
    }
    std::ranges::sort(ending, {}, [](const auto* patch) -> const time::ExactSeconds& {
        return patch->flux.endSeconds;
    });

    // Begin times are already ordered. Visit each end and begin once and keep the active patches in coverage order.
    auto entering = patches.begin();
    auto leaving = ending.begin();
    const auto nextBoundary = [&]() -> const time::ExactSeconds& {
        const auto& end = (*leaving)->flux.endSeconds;
        return entering == patches.end() ? end : std::min(entering->flux.beginSeconds, end);
    };
    ActiveContactPatches active;
    while (leaving != ending.end()) {
        const auto& begin = nextBoundary();
        // Compare equal endpoints exactly. Removing first keeps adjacent copies of a footprint distinct.
        while (leaving != ending.end() && (*leaving)->flux.endSeconds == begin) {
            active.erase(*leaving);
            ++leaving;
        }
        while (entering != patches.end() && entering->flux.beginSeconds == begin) {
            active.insert(&*entering);
            ++entering;
        }
        if (leaving != ending.end() && !active.empty()) {
            if (auto window = appendWindow(active, begin, nextBoundary(), transfers, remainingWork); !window) {
                return window;
            }
        }
    }
    return {};
}
} // namespace

std::expected<std::vector<ContactFluxTransfer>, std::string> partitionContactFluxes(
    std::vector<SelectedContactFlux> selected) {
    auto partition = mergeDuplicatePatches(std::move(selected));
    if (!partition) {
        return std::unexpected(std::move(partition.error()));
    }
    std::ranges::sort(*partition, [](const auto& first, const auto& second) {
        return std::tuple_cat(contactPair(first), std::tie(first.flux.beginSeconds, first.flux.endSeconds),
                              std::tie(first.bounds.lowerMeters, first.bounds.upperMeters)) <
               std::tuple_cat(contactPair(second), std::tie(second.flux.beginSeconds, second.flux.endSeconds),
                              std::tie(second.bounds.lowerMeters, second.bounds.upperMeters));
    });
    std::vector<ContactFluxTransfer> transfers;
    transfers.reserve(partition->size());
    std::size_t remainingWork = maximumPartitionOperations;
    for (std::size_t begin = 0; begin < partition->size();) {
        std::size_t end = begin + 1;
        while (end < partition->size() && contactPair((*partition)[begin]) == contactPair((*partition)[end])) {
            ++end;
        }
        const auto pair = std::span(*partition).subspan(begin, end - begin);
        const auto needsPartition = needsSpatialPartition(pair, remainingWork);
        if (!needsPartition) {
            return std::unexpected(needsPartition.error());
        }
        if (*needsPartition) {
            if (auto result = appendSpatialPartition(pair, transfers, remainingWork); !result) {
                return std::unexpected(result.error());
            }
        } else {
            for (auto& patch : pair) {
                transfers.push_back(std::move(patch.flux));
            }
        }
        begin = end;
    }
    return transfers;
}
} // namespace derivean::simulation::transfer::detail
