#include "SimulationTestSupport.hpp"
#include "SpatialFixture.hpp"
#include "world-balance/fn/Encoding.hpp"
#include "world-balance/fn/Posting.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-balance/fn/Resolution.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-material/fn/Inventory.hpp"

#include <limits>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using namespace world;

constexpr VolumeAddress first{0, {0, 0, 1}};
constexpr VolumeAddress second{1, {1, 0, 1}};
constexpr TransferRoute route{{first, 0}, {second, 0}};
constexpr QuantityCount largest = static_cast<QuantityCount>((UnsignedCount{1} << 127u) - 1);
constexpr QuantityCount smallest = -largest - 1;

void checkSpecificEnergy(int& failures) {
    // Two exact 4 MJ/kg ratios. Projecting each stock first biases them by opposite steps of 2^-30 J/kg.
    auto inventory = spatial::stock();
    const auto check = [&](VolumeAddress address, QuantityCount massAtEnergyResolution) {
        auto part = spatial::portion(address);
        part.portion.balance = {massAtEnergyResolution * 262'144, massAtEnergyResolution * 4'000'000};
        requireSimulationCondition(failures, assignMaterial(inventory, address, std::array{part}), "Single stock");
        const auto view = materialAt(inventory, address);
        requireSimulationNear(failures, "Single portion in inventory",
                              specificInternalEnergyJoulesPerKilogram(view).value_or(0.), 4'000'000., 0x1p-31, "J/kg");
        requireSimulationNear(failures, "Single portion in region",
                              specificInternalEnergyInRegion(inventory, regionOf(view, nullptr)).value_or(0.),
                              4'000'000., 0x1p-31, "J/kg");
    };
    check(first, (UnsignedCount{10} << 96u) + (UnsignedCount{340} << 44u));
    check(second, (UnsignedCount{17} << 96u) + (UnsignedCount{24} << 44u));

    const auto ratio = specificEnergyJoulesPerKilogram;
    requireSimulationCondition(failures, std::isnan(ratio(0, 0)) && std::isnan(ratio(1, -1)), "Invalid mass");
    requireSimulationCondition(failures,
                               ratio(0, largest) == 0. && ratio(1, largest) == 0x1p-109 &&
                                   ratio(smallest, 1) == -0x1p145 && ratio(largest, 1) == 0x1p145,
                               "Zero, minimum magnitude and signed extremes in J/kg");
    constexpr QuantityCount mass = UnsignedCount{1} << 126u;
    constexpr QuantityCount halfStep = UnsignedCount{1} << (126u - 53u);
    requireSimulationCondition(failures,
                               ratio(mass + halfStep, mass) == 0x1p18 &&
                                   ratio(mass + halfStep + 1, mass) == 0x1.0000000000001p18 &&
                                   ratio(mass + halfStep, mass - 1) == 0x1.0000000000001p18 &&
                                   ratio(-mass - 3 * halfStep, mass) == -0x1.0000000000002p18,
                               "Round ties to even and resolve a single count on either side of the ratio");
}

void checkConversions(int& failures) {
    const auto signedValues = makeBalance(0x1p-50, -0x1p-32, {0., 0x1p-44, -0x1p-44});
    requireSimulationCondition(failures, signedValues == MaterialBalance{1, -1, {0, 1, -1}}, "Independent local units");
    const auto ties = makeBalance(0x1.4p-49, -0x1.cp-31);
    requireSimulationCondition(failures, ties == MaterialBalance{2, -4}, "Half units round to even on both sides");
    requireSimulationCondition(failures,
                               !makeBalance(0x1p77, 0.) && !makeBalance(1., 0x1p95) &&
                                   !makeBalance(1., 0., {0., 0., 0x1p83}) && !makeBalance(0x1p-51, 0.) &&
                                   !makeBalance(1., std::numeric_limits<double>::quiet_NaN()) &&
                                   !makeBalance(1., -std::numeric_limits<double>::infinity()),
                               "Reject overflow, non-finite and lost changes");
    const auto limits = makeBalance(-0x1p77, -0x1p95, {0., -0x1p83, 0.});
    requireSimulationCondition(failures,
                               limits && limits->mass == smallest && massKilograms(*limits) == -0x1p77 &&
                                   internalEnergyJoules(*limits) == -0x1p95 &&
                                   momentumKilogramMetersPerSecond(*limits).coordinateY == -0x1p83,
                               "Most negative counts survive projection");
    const QuantityCount leading = static_cast<QuantityCount>(UnsignedCount{1} << 110u);
    const QuantityCount half = static_cast<QuantityCount>(UnsignedCount{1} << 57u);
    requireSimulationCondition(failures,
                               massKilograms({leading + half}) == 0x1p60 &&
                                   massKilograms({leading + half + 1}) == 0x1.0000000000001p60 &&
                                   massKilograms({-leading - 3 * half}) == -0x1.0000000000002p60,
                               "Project a wide count with a single rounding including its low bit");

    const MaterialBalance pattern{1, -1, {largest, smallest, 0}};
    constexpr std::string_view expected = "2:00000000000000000000000000000001ffffffffffffffffffffffffffffffff"
                                          "7fffffffffffffffffffffffffffffff80000000000000000000000000000000"
                                          "00000000000000000000000000000000";
    requireSimulationCondition(failures,
                               encodeBalance(pattern) == expected && decodeBalance(expected) == pattern &&
                                   !decodeBalance(expected.substr(1)) &&
                                   !decodeBalance(expected.substr(0, expected.size() - 1)) &&
                                   !decodeBalance(std::string(expected).replace(0, 1, "1")) &&
                                   !decodeBalance(std::string(expected).replace(100, 1, "x")),
                               "Version, byte order, signed limits and invalid encodings");
}

MaterialInventory inventoryWithStock(MaterialBalance source, MaterialBalance recipient) {
    const auto grid = buildWorldGrid(2, std::array{1., 2.}, 2.);
    const MaterialDefinition definition{{"iron", 1}, "solid"};
    auto inventory = makeInventory(grid, {definition}, {MaterialComposition{{{"iron", 1.}}}}, {"assembly"}).value();
    const auto place = [&](const VolumeAddress& address, MaterialBalance balance) {
        const MaterialContribution part{definition.identity, {balance, 0, 0, address}};
        return assignMaterial(inventory, address, std::array{part, part});
    };
    if (!place(first, source) || !place(second, recipient)) {
        throw std::logic_error("Invalid balance fixture");
    }
    return inventory;
}

MaterialBalance stock(const MaterialInventory& inventory, const PortionAddress& address) {
    return materialAt(inventory, std::get<VolumeAddress>(address.owner)).portions[address.ordinal].balance;
}

void checkGrouping(int& failures) {
    // All choices of the 15 breaks between 16 quarter-unit contributions.
    auto inventory = inventoryWithStock({1}, {1});
    constexpr unsigned breaks = 1u << 15u;
    for (unsigned pattern = 0; pattern < breaks; ++pattern) {
        unsigned length = 0;
        for (unsigned position = 0; position < 16; ++position) {
            ++length;
            if (position != 15 && !(pattern & (1u << position))) {
                continue;
            }
            const auto part = static_cast<QuantityCount>(UnsignedCount{length} << 30u);
            const auto receipt = postBalance(inventory, route, {0, -part, {part, -part, 0}}, 32);
            if (!receipt) {
                requireSimulationCondition(failures, false, "Accepted quarter contributions");
                return;
            }
            length = 0;
        }
        const auto total = static_cast<QuantityCount>(UnsignedCount{pattern + 1u} << 34u);
        if (!inventory.remainders.empty() ||
            stock(inventory, route.source) != MaterialBalance{1, total, {-total, total, 0}} ||
            stock(inventory, route.recipient) != MaterialBalance{1, -total, {total, -total, 0}}) {
            requireSimulationCondition(failures, false, "Grouping changed the signed result");
            return;
        }
    }
    requireSimulationCondition(failures, true, "All 32768 groupings post exactly four joules with opposite signs");
}

void checkMomentum(int& failures) {
    const auto large = largest / 2;
    const MaterialBalance initial{10, 0, {large, -large, large}};
    auto inventory = inventoryWithStock(initial, initial);
    const MaterialBalance movement{1, 0, {-1, 2, 3}};
    requireSimulationCondition(
        failures,
        postBalance(inventory, route, movement) == movement &&
            stock(inventory, route.source) == MaterialBalance{9, 0, {large + 1, -large - 2, large - 3}} &&
            stock(inventory, route.recipient) == MaterialBalance{11, 0, {large - 1, -large + 2, large + 3}},
        "All three momentum axes retain small signed changes beside large quantities");
}

void checkRoutes(int& failures) {
    auto inventory = inventoryWithStock({9, 0, {0, 0, smallest}}, {2, 0, {0, 0, largest}});
    const TransferRoute other{route.source, {second, 1}};
    const TransferRoute reverse{route.recipient, route.source};
    const MaterialBalance pending{0, -3, {3, 0, 0}};
    requireSimulationCondition(failures,
                               postBalance(inventory, route, pending, 2) == MaterialBalance{} &&
                                   postBalance(inventory, other, {0, 1}, 2) == MaterialBalance{} &&
                                   postBalance(inventory, reverse, {0, 1}, 2) == MaterialBalance{} &&
                                   inventory.remainders.size() == 3 && stock(inventory, route.source).mass == 9,
                               "Each directed portion pair owns its remainder without acquiring stock");
    constexpr VolumeAddress elsewhere{0, {1, 0, 1}};
    requireSimulationCondition(failures,
                               std::ranges::distance(localRemainders(materialAt(inventory, first))) == 3 &&
                                   std::ranges::distance(localRemainders(materialAt(inventory, second))) == 3 &&
                                   std::ranges::distance(localRemainders(materialAt(inventory, elsewhere))) == 0,
                               "Read each remainder at both endpoints and nowhere else");
    const auto before = inventory.remainders;
    const auto source = stock(inventory, route.source);
    const auto recipient = stock(inventory, route.recipient);
    requireSimulationCondition(
        failures,
        !postBalance(inventory, route, {1, 2, {0, 0, 1}}) && !postBalance(inventory, route, {0, smallest}) &&
            !postBalance(inventory, route, {9}) && !postBalance(inventory, route, {-1}) &&
            !postBalance(inventory, route, {}, 127) && !postBalance(inventory, {route.source, route.source}, {1}) &&
            !postBalance(inventory, {route.source, {second, 2}}, {1}) &&
            !postBalance(inventory, {route.source, {elsewhere, 0}}, {1}) &&
            !postBalance(inventory, {{VolumeAddress{0, first.root, {}, 1}, 0}, route.recipient}, {1}) &&
            inventory.remainders == before && stock(inventory, route.source) == source &&
            stock(inventory, route.recipient) == recipient,
        "Overflow and overdraw reject all channels and preserve tails");
    const MaterialBalance parcel{1, 4, {0, 2, 0}};
    requireSimulationCondition(failures,
                               !postBalance(inventory, route, parcel, 2) && inventory.remainders == before &&
                                   stock(inventory, route.source) == source &&
                                   stock(inventory, route.recipient) == recipient &&
                                   postBalance(inventory, route, parcel) == parcel && inventory.remainders == before &&
                                   stock(inventory, route.source) == MaterialBalance{8, -4, {0, -2, smallest}} &&
                                   stock(inventory, route.recipient) == MaterialBalance{3, 4, {0, 2, largest}},
                               "A parcel cannot round independently or pick up another flux on its route");
    requireSimulationCondition(failures,
                               postBalance(inventory, route, {0, 1}, 1) == MaterialBalance{0, -2, {2, 0, 0}} &&
                                   inventory.remainders.at(route) == MaterialBalance{0, 0, {1, 0, 0}} &&
                                   inventory.remainders.at(other) == MaterialBalance{0, 1} &&
                                   postBalance(inventory, route, {}, 0) == MaterialBalance{0, 0, {1, 0, 0}} &&
                                   !inventory.remainders.contains(route) && stock(inventory, route.source).mass == 8 &&
                                   stock(inventory, route.recipient).mass == 3,
                               "Finer quantum releases only this route, preserving signed cancellation and mass");
    auto full = inventoryWithStock({8}, {largest});
    requireSimulationCondition(failures,
                               !postBalance(full, route, {1}) && stock(full, route.source).mass == 8 &&
                                   stock(full, route.recipient).mass == largest,
                               "Recipient overflow cannot debit source");
    auto coarser = inventoryWithStock({9}, {3});
    requireSimulationCondition(failures,
                               postBalance(coarser, route, {0, -1}, 1) == MaterialBalance{} &&
                                   postBalance(coarser, route, {0, -2}, 2) == MaterialBalance{} &&
                                   coarser.remainders.at(route) == MaterialBalance{0, -3} &&
                                   postBalance(coarser, route, {0, -1}, 2) == MaterialBalance{0, -4} &&
                                   coarser.remainders.empty() &&
                                   stock(coarser, route.source) == MaterialBalance{9, 4} &&
                                   stock(coarser, route.recipient) == MaterialBalance{3, -4},
                               "Coarser quantum retains the old tail in base units");
    auto releasing = inventoryWithStock({9}, {1});
    requireSimulationCondition(
        failures,
        postBalance(releasing, route, {0, 1}, 2) == MaterialBalance{} && !releasing.remainders.empty() &&
            postBalance(releasing, releasing.remainders.begin()->first, {}) == MaterialBalance{0, 1} &&
            releasing.remainders.empty() && stock(releasing, route.source).internalEnergy == -1 &&
            stock(releasing, route.recipient).internalEnergy == 1,
        "Release from a stored route even when the posting removes its own key");
    auto scarce = inventoryWithStock({5}, {2});
    requireSimulationCondition(
        failures,
        postBalance(scarce, route, {0, 3}, 2) == MaterialBalance{} && postBalance(scarce, other, {3}) &&
            !postBalance(scarce, route, {3, 1}) && scarce.remainders.at(route).internalEnergy == 3 &&
            stock(scarce, route.source).mass == 2 && postBalance(scarce, route, {0, -3}, 2) == MaterialBalance{} &&
            scarce.remainders.empty(),
        "A scarce source rejects a second parcel and its independent tail can cancel");
}

} // namespace

int runMaterialBalanceTests() {
    int failures = 0;
    checkConversions(failures);
    checkSpecificEnergy(failures);
    checkGrouping(failures);
    checkRoutes(failures);
    checkMomentum(failures);
    return failures;
}

} // namespace derivean::simulation::test
