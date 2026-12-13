#include "SimulationTestSupport.hpp"
#include "counterflow-heat/fn/TransportCounterflowHeat.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "magma-donor/fn/RetainedMagma.hpp"
#include "mantle-flow/schema/MantleFlow.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "mantle-transport/schema/MantleWorkspace.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-balance/fn/Encoding.hpp"
#include "world-balance/fn/PostChange.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <format>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace derivean::simulation::test {
namespace {

using planet::MagmaDonor;
using planet::MantleNetwork;
using world::MaterialBalance;
using world::QuantityCount;

std::string describe(const MagmaDonor& donor) {
    return std::format("{} -> {} on face {}, retained mass 0x{}, energy 0x{}, supply 0x{} counts", donor.sourceIndex,
                       donor.targetIndex, donor.faceIndex, world::encodeCount(donor.retained.mass),
                       world::encodeCount(donor.retained.internalEnergy), world::encodeCount(donor.upwellingMass));
}

void checkDonor(int& failures, const std::optional<MagmaDonor>& actual, const MagmaDonor& expected,
                const char* inputs) {
    const bool match = actual && actual->retained == expected.retained &&
                       actual->upwellingMass == expected.upwellingMass && actual->faceIndex == expected.faceIndex &&
                       actual->sourceIndex == expected.sourceIndex && actual->targetIndex == expected.targetIndex;
    const auto message =
        std::format("{}, expected {}, actual {}", inputs, describe(expected), actual ? describe(*actual) : "rejected");
    requireSimulationCondition(failures, match, message.c_str());
}

void checkAllColumns(int& failures, const MantleNetwork& network, std::uint32_t width) {
    planet::MantleWorkspace workspace;
    planet::MantleFlow flow;
    // Alternating layers move in opposite directions across a lateral temperature gradient.
    for (unsigned stock = 0; stock < 4 * width; ++stock) {
        workspace.opening.push_back({128, 128 * (8 + 8 * (stock % 7))});
    }
    for (const auto& face : network.faces) {
        const auto sign = (face.first / width + face.first % width) % 2 ? 1 : -1;
        workspace.faceMassCounts.push_back(sign * (2 + static_cast<int>(face.second % 7)));
    }
    if (!planet::transportCounterflowHeat(network, workspace, &flow)) {
        throw std::runtime_error("Rejected counterflow on the seven-cell panel");
    }

    // Reverse the receipts in the final mixed stocks using only the endpoints.
    // This reference needs neither the side lookup nor the production face order.
    auto original = workspace.result;
    std::vector<std::size_t> upper(original.size(), network.faces.size());
    std::vector<QuantityCount> supply(original.size());
    bool corrected = false;
    for (std::size_t index = 0; index < network.faces.size(); ++index) {
        const auto [first, second] = network.faces[index];
        const auto& transfer = flow.transfers.at(index);
        const auto receiver = transfer.mass > 0 ? second : first;
        const auto sender = transfer.mass > 0 ? first : second;
        if (!world::postChange(original.at(receiver), transfer, transfer.mass > 0)) {
            throw std::runtime_error("Overflow while removing receipts");
        }
        if (second == first + width) {
            upper[first] = index;
            if (transfer.mass > 0) {
                supply[second] = transfer.mass;
            }
        }
        if (sender / width == 2 &&
            transfer.internalEnergy != transfer.mass * (workspace.opening[sender].internalEnergy / 128)) {
            corrected = true;
        }
    }
    requireSimulationCondition(failures, corrected, "At least one donor paid a corrected energy transfer");
    for (std::uint32_t cell = 0; cell < width; ++cell) {
        const auto source = 2 * width + cell;
        const auto& balance = original[source];
        checkDonor(failures, planet::retainedMagma(network, workspace.opening, flow.transfers, cell),
                   {{balance.mass, balance.internalEnergy}, supply[source], upper[source], source, source + width},
                   "All accepted receipts removed from closing stock");
    }
}

void checkExhaustion(int& failures, const MantleNetwork& network) {
    const auto width = network.edgeBySide.size();
    const auto source = 2 * width + 8;
    const auto upper = network.faces.size() - width + 8;
    const auto lower = upper - width;
    const auto west = 2 * network.edges.size() + network.edgeBySide[8][0];
    const auto east = 2 * network.edges.size() + network.edgeBySide[8][1];
    std::vector<MaterialBalance> opening(4 * width, {20, 40});
    std::vector<MaterialBalance> transfers(network.faces.size());
    const auto read = [&] {
        return planet::retainedMagma(network, opening, transfers, 8);
    };
    const auto check = [&](world::MagmaAmount retained, QuantityCount supply, const char* inputs) {
        checkDonor(failures, read(), {retained, supply, upper, source, source + width}, inputs);
    };

    check({20, 40}, 0, "Six idle contacts leave the full opening balance");
    transfers[west] = {-3, 0};
    transfers[east] = {2, 7};
    transfers[lower] = {11, 0};
    transfers[upper] = {14, 33};
    check({1, 0}, 11, "Zero-energy reverse withdrawal and upward receipt");
    transfers[upper].mass = 15;
    check({}, 11, "Exhaustion despite eleven counts arriving from below");
    transfers[upper].mass = 16;
    requireSimulationCondition(failures, !read(), "Reject 21 of 20 mass counts despite the receipt");
    transfers[lower] = {11, 25};
    transfers[upper] = {15, 34};
    requireSimulationCondition(failures, !read(), "Reject 41 of 40 energy counts despite the receipt");
    transfers[lower] = {-4, -10};
    transfers[upper] = {-3, -7};
    check({11, 23}, 0, "Downward flow at both radial contacts");

    const auto north = 2 * network.edges.size() + network.edgeBySide[8][2];
    const auto south = 2 * network.edges.size() + network.edgeBySide[8][3];
    transfers[north] = {-3, -6};
    transfers[south] = {5, 10};
    transfers[upper] = {3, 7};
    check({}, 0, "All six outflows together spend the last count of both quantities");
    transfers[north] = {};
    transfers[south] = {};

    constexpr auto maximum = std::numeric_limits<QuantityCount>::max();
    constexpr auto minimum = std::numeric_limits<QuantityCount>::min();
    opening[source] = {maximum, maximum};
    transfers[upper] = {};
    transfers[lower] = {-maximum + 1, -maximum};
    transfers[west] = {-1, 0};
    transfers[east] = {};
    check({}, 0, "Spend 2^127 - 1 counts exactly, split across two faces");
    transfers[east] = {1, 0};
    requireSimulationCondition(failures, !read(), "Reject 2^127 outgoing mass counts");
    transfers[west] = {-1, -1};
    transfers[east] = {};
    transfers[lower].mass = -1;
    requireSimulationCondition(failures, !read(), "Reject 2^127 outgoing energy counts");
    const auto reject = [&](MaterialBalance transfer, const char* reason) {
        transfers[lower] = transfer;
        requireSimulationCondition(failures, !read(), reason);
    };
    reject({minimum, 0}, "Reject a reverse mass that cannot be represented");
    reject({-1, minimum}, "Reject a reverse energy that cannot be represented");
    reject({0, 1}, "Reject energy without mass");
    reject({-2, 1}, "Reject positive energy on a downward mass transfer");
    reject({2, -1}, "Reject negative energy on an upward mass transfer");
    reject({2, 1, {1}}, "Reject momentum in the overdamped transfer");
}

void checkContacts(int& failures, const MantleNetwork& network) {
    const auto width = network.edgeBySide.size();
    const auto upper = network.faces.size() - width + 8;
    const auto edge = network.edgeBySide[8][0];
    const auto wall = 2 * network.edges.size() + edge;
    std::vector<MaterialBalance> opening(4 * width, {1, 2});
    std::vector<MaterialBalance> transfers(network.faces.size());
    auto changed = network;
    const auto reject = [&](const char* reason) {
        requireSimulationCondition(failures, !planet::retainedMagma(changed, opening, transfers, 8), reason);
        changed = network;
    };
    changed.faces[upper].second--;
    reject("Reject a displaced upper contact");
    std::swap(changed.faces[upper - width].first, changed.faces[upper - width].second);
    reject("Reject a reversed supply contact");
    changed.faces[wall].first++;
    reject("Reject a lateral face inconsistent with the edge");
    changed.edgeBySide[8][0] = changed.edgeBySide[8][1];
    reject("Reject a repeated side");
    const auto duplicate = network.edgeBySide[8][1];
    changed.edges[duplicate] = {7, 8, 0, 1};
    changed.edgeBySide[7][0] = duplicate;
    changed.faces[2 * network.edges.size() + duplicate] = changed.faces[wall];
    reject("Reject a second reciprocal edge to the same neighbor");
    changed.edgeBySide[7][1] = changed.edgeBySide[7][0];
    reject("Reject a nonreciprocal side");
    changed.edges[edge].firstSide = 4;
    reject("Reject an invalid opposite side");
    changed.edgeBySide[8][0] = static_cast<std::uint32_t>(network.edges.size());
    reject("Reject a missing edge");
    changed.faces.pop_back();
    reject("Reject a truncated face table");
    changed.edges.pop_back();
    reject("Reject a truncated edge table");
    requireSimulationCondition(failures,
                               !planet::retainedMagma(network, opening, transfers, static_cast<std::uint32_t>(width)),
                               "Reject a cell past the last panel");
    opening[2 * width + 8] = {0, 2};
    reject("Reject a missing source mass");
    opening[2 * width + 8] = {1, 0};
    reject("Reject a missing opening energy");
    opening[2 * width + 8] = {1, 2, {0, 1, 0}};
    reject("Reject opening momentum");
    opening[2 * width + 8] = {1, 2};
    opening.pop_back();
    reject("Reject an incomplete fourth layer");
    opening.push_back({1, 2});
    transfers.pop_back();
    reject("Reject incomplete transfers");
}

} // namespace

int runMagmaDonorTests() {
    const auto grid = world::buildWorldGrid(7, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    const auto inventory = planet::makeInitialInventory(grid, std::nullopt);
    if (!inventory) {
        throw std::runtime_error("Missing initial inventory for magma donors");
    }
    const auto network = planet::buildMantleNetwork(*grid, planet::deriveHydrostaticProfile(*inventory).value());
    if (!network) {
        throw std::runtime_error("Missing mantle network for magma donors");
    }
    int failures{};
    checkAllColumns(failures, *network, grid->totalCellCount);
    checkExhaustion(failures, *network);
    checkContacts(failures, *network);
    return failures;
}

} // namespace derivean::simulation::test
