#include "world-transfer/fn/PrepareTransfers.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-flux/fn/ReconcileFaces.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-time/fn/ExactSum.hpp"
#include "world-transfer/fn/Parcel.hpp"
#include "world-volume/fn/Partition.hpp"
#include <algorithm>
#include <set>

namespace derivean::world {
namespace {

bool account(MaterialTransferEvent& event, const TransferInterval& interval, const PotentialChange& potential,
             const MaterialInventory& inventory) {
    event.epochSeconds = interval.epochSeconds;
    event.localSeconds = interval.localSeconds;
    if (event.source.edgeMeters == 0.) {
        event.sourceCenterMeters = ownerFrame(inventory, event.route.source.owner).originMeters;
        event.recipientCenterMeters = ownerFrame(inventory, event.route.recipient.owner).originMeters;
        // A transfer between lumped cell centres changes the orbital moment.
        event.angularImpulseKilogramSquareMetersPerSecond =
            computeCrossProduct(subtractVectors(event.recipientCenterMeters, event.sourceCenterMeters),
                                momentumKilogramMetersPerSecond(event.amount));
    }
    if (event.amount.mass) {
        const auto change = potential(event.sourceCenterMeters, event.recipientCenterMeters);
        if (!change) {
            return false;
        }
        event.gravitationalEnergyChangeJoules = massKilograms(event.amount) * *change;
    }
    event.externalWorkJoules = event.gravitationalEnergyChangeJoules + event.kineticEnergyChangeJoules;
    return std::isfinite(event.externalWorkJoules) &&
           std::isfinite(computeVectorLengthSquared(event.angularImpulseKilogramSquareMetersPerSecond)) &&
           std::isfinite(computeVectorLengthSquared(event.impulseKilogramMetersPerSecond));
}

bool validPartition(const WorldGrid& grid, const VolumePartition& partition) {
    VolumePartition constructed;
    std::vector<VolumeAddress> nodes;
    for (const auto& [node, division] : partition) {
        nodes.push_back(node);
    }
    std::ranges::sort(nodes, {}, [](const auto& node) {
        return node.depthLevel + node.horizontalLevel;
    });
    for (const auto& node : nodes) {
        if (!splitVolume(grid, constructed, node, partition.at(node))) {
            return false;
        }
    }
    return constructed == partition;
}

bool apply(MaterialInventory& working, const TransferInterval& interval, const PotentialChange& potential) {
    if (interval.partition) {
        if (!validPartition(*working.grid, *interval.partition)) {
            return false;
        }
        working.partition = *interval.partition;
    }
    const auto firstEvent = working.history.size();
    std::vector<Parcel> parcels;
    std::set<VolumeAddress> modified;
    for (const auto& move : interval.moves) {
        for (const auto& previous : parcels) {
            if (transfer::overlaps(move.source, previous.move.source) ||
                transfer::overlaps(move.recipient, previous.move.recipient)) {
                return false;
            }
        }
        auto parcel = transfer::select(working, move);
        if (!parcel) {
            return false;
        }
        const auto& receipt = parcel->components.front().receipt;
        for (const auto& cell : receipt.sourceCells) {
            modified.insert(baseVolume(cell));
        }
        for (const auto& cell : receipt.recipientCells) {
            modified.insert(baseVolume(cell));
        }
        parcels.push_back(std::move(*parcel));
    }
    // A flux on the same stock as a spatial edit would spend the same matter
    // twice. Require the caller to reconcile that overlap into one proposal.
    for (const auto& face : interval.faces) {
        if (modified.contains(baseVolume(face.sourceCell)) || modified.contains(baseVolume(face.recipientCell))) {
            return false;
        }
    }
    if (!applyFaceTransfers(working, interval.faces)) {
        return false;
    }
    std::ranges::sort(parcels, {}, [](const Parcel& parcel) {
        const auto point = parcel.move.source.centerMeters;
        return std::array{point.coordinateX, point.coordinateY, point.coordinateZ};
    });
    for (auto& parcel : parcels) {
        if (!transfer::withdraw(working, parcel)) {
            return false;
        }
    }
    const auto firstParcel = working.history.size();
    for (auto& parcel : parcels) {
        if (!transfer::deposit(working, parcel)) {
            return false;
        }
    }
    std::set<std::uint64_t> deliveries;
    for (auto index = firstParcel; index < working.history.size(); ++index) {
        const auto& event = working.history[index];
        const auto& portion = portionAt(working, event.route.recipient);
        if (portion.identifier != event.recipientIdentifier || portion.balance.mass != event.amount.mass ||
            portion.balance.enthalpy != event.amount.enthalpy || portion.origin != event.origin ||
            portion.composition != event.composition || portion.originEvent != event.originEvent ||
            identityAt(working, event.route.recipient) != event.material ||
            !deliveries.insert(portion.identifier).second) {
            return false;
        }
    }
    for (auto& parcel : parcels) {
        const auto sample = sampleMaterial(working, working.partition, parcel.move.recipient);
        if (!sample || sample->shares.empty()) {
            return false;
        }
        for (const auto& share : sample->shares) {
            if (share.region.owners.empty()) {
                return false;
            }
            for (const auto& owner : share.region.owners) {
                if (!deliveries.erase(portionAt(working, owner).identifier)) {
                    return false;
                }
            }
        }
    }
    if (!deliveries.empty()) {
        return false;
    }
    for (auto index = firstEvent; index < working.history.size(); ++index) {
        if (!account(working.history[index], interval, potential, working)) {
            return false;
        }
    }
    return true;
}
} // namespace

std::optional<MaterialInventory> prepareTransfers(const MaterialInventory& confirmed,
                                                  std::span<const TransferInterval> intervals,
                                                  const PotentialChange& potentialChange,
                                                  const std::function<bool()>& cancelled) {
    if (!confirmed.grid || intervals.empty() || !potentialChange || (cancelled && cancelled())) {
        return {};
    }
    auto working = confirmed;
    std::optional<std::pair<double, double>> previous;
    if (!confirmed.history.empty()) {
        const auto& last = confirmed.history.back();
        previous = exactSum(last.epochSeconds, last.localSeconds);
    }
    for (const auto& interval : intervals) {
        const auto instant = exactSum(interval.epochSeconds, interval.localSeconds);
        if (!std::isfinite(instant.first) || !std::isfinite(instant.second) || (previous && instant <= *previous) ||
            !apply(working, interval, potentialChange) || (cancelled && cancelled())) {
            return {};
        }
        previous = instant;
    }
    return working;
}
} // namespace derivean::world
