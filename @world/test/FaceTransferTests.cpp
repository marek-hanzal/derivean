#include "SpatialFixture.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-flux/fn/Proportion.hpp"
#include "world-flux/fn/ReconcileFaces.hpp"
#include <algorithm>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using namespace spatial;
constexpr VolumeAddress above{centerBlock, {1, 1, 2}};
constexpr VolumeAddress below{centerBlock, {1, 1, 0}};
constexpr QuantityCount largest = static_cast<QuantityCount>((UnsignedCount{1} << 127u) - 1);

void add(MaterialInventory& inventory, VolumeAddress address, MaterialBalance amount, bool second = false) {
    auto entry = portion(address, 1., 1., second);
    entry.portion.balance = amount;
    entry.portion.composition = second ? 1 : 0;
    if (!assignMaterial(inventory, address, std::array{entry})) {
        throw std::runtime_error("Cannot initialize face transfer stock");
    }
}

MaterialInventory fixture(MaterialBalance donor = {100, 200}, MaterialBalance receiver = {10, -20}) {
    auto inventory = stock();
    inventory.compositions.push_back({{{"nitrogen", 1.}}});
    add(inventory, middle, donor);
    add(inventory, above, receiver, true);
    add(inventory, below, {4, 5});
    return inventory;
}

FaceProposal request(VolumeAddress from, VolumeAddress to, unsigned side, QuantityCount mass) {
    return {{{from, 0}, {to, 0}}, from, to, side, {mass}};
}

void checkCoverage(int& failures) {
    auto inventory = fixture();
    auto coarse = request(middle, above, 5, 95);
    coarse.end = 2;
    std::vector<FaceProposal> proposals{coarse};
    for (unsigned child = 0; child < 4; ++child) {
        auto fine = request(middle, above, 5, child);
        fine.recipientCell = childVolume(above, Division::Horizontal, child);
        proposals.push_back(fine);
        fine.begin = 1;
        fine.end = 2;
        fine.amount.mass = 2;
        proposals.push_back(fine);
    }
    const auto resolved = reconcileFaces(inventory, {}, proposals);
    std::ranges::reverse(proposals);
    const auto reversed = reconcileFaces(inventory, {}, proposals);
    requireSimulationCondition(failures,
                               resolved && reversed && resolved->accepted.size() == 7 &&
                                   resolved->accepted == reversed->accepted &&
                                   reversed->continuation == resolved->continuation,
                               "Four pieces times two intervals replace the estimate including a zero part");
    auto partial = proposals;
    partial.erase(partial.begin());
    auto repeated = proposals;
    repeated.push_back(coarse);
    requireSimulationCondition(failures,
                               !applyFaceTransfers(inventory, partial) && !applyFaceTransfers(inventory, repeated) &&
                                   inventory.history.empty() && inventory.faceContinuation == FaceContinuation{},
                               "Missing and duplicate subintervals leave no changes");
    requireSimulationCondition(failures,
                               applyFaceTransfers(inventory, proposals) &&
                                   portionAt(inventory, {middle, 0}).balance == MaterialBalance{86, 172} &&
                                   inventory.history.size() == 7,
                               "Only sum(0..3) + 4*2 counts leave the donor");
    auto gap = request(middle, above, 5, 1);
    gap.recipientCell = childVolume(above, Division::Depth, 1);
    requireSimulationCondition(failures, !applyFaceTransfers(inventory, std::array{gap}),
                               "A child separated from the donor cannot receive mass through its face");
}

void checkExhaustion(int& failures) {
    auto inventory = fixture({5, -15, {20, 25, -10}});
    const auto sourceIdentifier = portionAt(inventory, {middle, 0}).identifier;
    const auto outlets = std::array{request(middle, above, 5, 8), request(middle, below, 4, 2)};
    requireSimulationCondition(failures,
                               applyFaceTransfers(inventory, outlets) &&
                                   materialAt(inventory, middle).state == MaterialState::Empty &&
                                   portionAt(inventory, {above, 1}).balance == MaterialBalance{4, -12, {16, 20, -8}} &&
                                   portionAt(inventory, {below, 1}).balance == MaterialBalance{1, -3, {4, 5, -2}},
                               "Scarce donor splits 4:1 with signed internal energy and momentum");
    for (const auto& event : inventory.history) {
        const auto& received = portionAt(inventory, event.route.recipient);
        requireSimulationCondition(
            failures,
            event.sourceIdentifier == sourceIdentifier && event.recipientIdentifier == received.identifier &&
                event.origin == middle && received.origin == middle && event.amount == received.balance &&
                event.composition == 0 && event.recipientMaterial == event.material &&
                event.recipientComposition == 0 && identityAt(inventory, event.route.recipient).name == "silicate",
            "New portion retains the correct origin, recipe, stable identity and exact counts");
    }
    auto one = fixture({1});
    auto equal = std::array{request(middle, above, 5, 1), request(middle, below, 4, 1)};
    const auto first = reconcileFaces(one, {}, equal);
    const auto next = first ? reconcileFaces(one, first->continuation, equal) : std::nullopt;
    requireSimulationCondition(failures,
                               first && next && first->accepted.size() == 1 && next->accepted.size() == 1 &&
                                   first->accepted[0].route != next->accepted[0].route,
                               "Alternating tie on successive equal contests for one indivisible quantum");
    const auto wide = static_cast<UnsignedCount>(largest) * 2;
    requireSimulationCondition(failures,
                               flux::proportion(largest, largest - 4, wide) ==
                                       static_cast<QuantityCount>(UnsignedCount{1} << 126u) - 2 &&
                                   flux::proportion(-largest - 1, (UnsignedCount{1} << 126u) + 1, wide) ==
                                       -static_cast<QuantityCount>(UnsignedCount{1} << 125u) - 1,
                               "Round 254-bit products once, including a negative full-scale stock and a tie");
}

void checkOpposing(int& failures) {
    auto inventory = fixture({100, 200, {100, 0, 0}}, {10, -20, {-10, 0, 0}});
    const auto counterflows = std::array{request(middle, above, 5, 10), request(above, middle, 4, 10)};
    requireSimulationCondition(failures,
                               applyFaceTransfers(inventory, counterflows) &&
                                   portionAt(inventory, {above, 0}).balance == MaterialBalance{10, 20, {10, 0, 0}} &&
                                   portionAt(inventory, {above, 0}).composition == 0 &&
                                   portionAt(inventory, {middle, 1}).balance == MaterialBalance{10, -20, {-10, 0, 0}} &&
                                   portionAt(inventory, {middle, 1}).composition == 1 &&
                                   identityAt(inventory, {middle, 1}).name == "steam" &&
                                   materialAt(inventory, middle).state == MaterialState::Mixture,
                               "Zero net mass flow swaps separate compositions and their momenta");
    const auto first = request(above, middle, 4, 1);
    auto duplicate = first;
    duplicate.route.recipient.ordinal = 1;
    requireSimulationCondition(failures, !applyFaceTransfers(inventory, std::array{first, duplicate}),
                               "Choosing a different ambient constituent cannot duplicate advected matter");
}

void checkRemainders(int& failures) {
    auto inventory = fixture();
    auto transfer = request(middle, above, 5, 0);
    transfer.channel = FaceChannel::Contact;
    transfer.amount = {0, 3, {-1, 1, 0}};
    transfer.withheldBits = 2;
    auto fine = transfer;
    fine.recipientCell = childVolume(above, Division::Horizontal, 0);
    requireSimulationCondition(failures,
                               applyFaceTransfers(inventory, std::array{fine}) &&
                                   inventory.faceContinuation.remainders.size() == 1 && inventory.history.empty(),
                               "Pending heat and impulse are no available stock");
    auto other = fine;
    other.recipientCell = childVolume(above, Division::Horizontal, 1);
    requireSimulationCondition(failures,
                               applyFaceTransfers(inventory, std::array{other}) &&
                                   inventory.faceContinuation.remainders.size() == 2 && inventory.history.empty(),
                               "Neighboring face pieces retain distinct signed tails");
    transfer.amount = {};
    transfer.withheldBits = 1;
    requireSimulationCondition(failures,
                               applyFaceTransfers(inventory, std::array{transfer}) &&
                                   inventory.faceContinuation.remainders.empty() && inventory.history.size() == 1 &&
                                   inventory.history.front().material == MaterialIdentity{"silicate", 1} &&
                                   inventory.history.front().recipientMaterial == MaterialIdentity{"steam", 1} &&
                                   inventory.history.front().recipientComposition == 1 &&
                                   portionAt(inventory, {middle, 0}).balance == MaterialBalance{100, 194, {2, -2, 0}} &&
                                   portionAt(inventory, {above, 0}).balance == MaterialBalance{10, -14, {-2, 2, 0}},
                               "Coarse interface reclaims both subordinate heat and impulse tails exactly once");
    auto maximum = fixture({10}, {1, largest});
    transfer.amount.internalEnergy = 2;
    requireSimulationCondition(failures,
                               !applyFaceTransfers(maximum, std::array{transfer}) && maximum.history.empty() &&
                                   portionAt(maximum, {middle, 0}).balance == MaterialBalance{10},
                               "Contact overflow leaves both owners, history and continuation unchanged");
}

void checkTimeAndWork(int& failures) {
    auto inventory = fixture();
    auto first = request(middle, above, 5, 0);
    first.channel = FaceChannel::Contact;
    first.withheldBits = 2;
    first.amount.internalEnergy = 4;
    first.end = 2;
    auto last = first;
    last.amount.internalEnergy = -2;
    last.begin = first.end;
    last.end = first.end + 1;
    requireSimulationCondition(failures,
                               applyFaceTransfers(inventory, std::array{last, first}) &&
                                   inventory.faceContinuation.remainders.size() == 1 &&
                                   inventory.faceContinuation.remainders.begin()->second.internalEnergy == -2 &&
                                   portionAt(inventory, {above, 0}).balance.internalEnergy == -16,
                               "A later, shorter contact interval cannot consume previously released heat");
    auto refined = first;
    refined.recipientCell = childVolume(above, Division::Horizontal, 2);
    refined.amount.internalEnergy = 1;
    requireSimulationCondition(failures,
                               applyFaceTransfers(inventory, std::array{refined}) &&
                                   inventory.faceContinuation.remainders.size() == 2,
                               "A child face cannot spend a pending amount for the whole wall");
    first.amount.internalEnergy = 1;
    requireSimulationCondition(failures,
                               applyFaceTransfers(inventory, std::array{first}) &&
                                   inventory.faceContinuation.remainders.empty() && inventory.history.size() == 1,
                               "Returning coarse coverage recovers both unresolved directions of signed heat");

    auto atRest = fixture(makeBalance(1., 0.).value(), makeBalance(2., 0.).value());
    first.amount = makeBalance(0., 0., {2., 0., 0.}).value();
    if (!applyFaceTransfers(atRest, std::array{first}) || atRest.history.size() != 1) {
        requireSimulationCondition(failures, false, "Missing contact impulse history");
        return;
    }
    requireSimulationNear(failures, "Opposite impulses of 2 kg m/s on resting 1 and 2 kg",
                          atRest.history.front().kineticEnergyChangeJoules, 3., 1.e-14, "J");
}

void checkPanels(int& failures) {
    auto inventory = stock();
    const VolumeAddress root{0, {0, 0, inventory.grid->transitionIntervals}};
    add(inventory, root, {10});
    for (const auto& part : faceParts(*inventory.grid, {}, root)) {
        if (part.neighbor && part.neighbor->block != root.block) {
            add(inventory, *part.neighbor, {10});
            auto transfer = request(root, *part.neighbor, part.side, 1);
            requireSimulationCondition(failures, applyFaceTransfers(inventory, std::array{transfer}),
                                       "Signed panel axes resolve the same physical seam");
        }
    }
}

} // namespace

int runFaceTransferTests() {
    int failures{};
    checkCoverage(failures);
    checkExhaustion(failures);
    checkOpposing(failures);
    checkRemainders(failures);
    checkTimeAndWork(failures);
    checkPanels(failures);
    return failures;
}
} // namespace derivean::simulation::test
