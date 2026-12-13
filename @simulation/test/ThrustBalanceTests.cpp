#include "SimulationTestSupport.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "thrust-balance/fn/ThrustBalance.hpp"
#include "world-balance/fn/Encoding.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-flux/fn/UniformTransport.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <cstdint>
#include <format>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace derivean::simulation::test {
namespace {

using planet::MantleNetwork;
using world::MaterialBalance;
using world::QuantityCount;
using Bodies = std::vector<world::Underthrust>;
constexpr auto maximumCount = std::numeric_limits<QuantityCount>::max();
constexpr auto minimumCount = std::numeric_limits<QuantityCount>::min();

std::string describe(const Bodies& bodies) {
    std::string result;
    for (const auto& body : bodies) {
        result += std::format(" [host {}/{}, from {}, 0x{} mass counts, {} m^2, {} N]", body.hostCellIndex,
                              body.hostSide, body.sourceCellIndex, world::encodeCount(body.massCounts),
                              body.footprintSquareMeters, body.normalForceNewtons);
    }
    return result.empty() ? " empty" : result;
}

void checkRetention(int& failures, const MantleNetwork& network, std::span<const MaterialBalance> opening,
                    std::span<const QuantityCount> faces, Bodies bodies, const Bodies& expected,
                    const std::string& inputs) {
    const bool success = planet::retainUnderthrusts(network, opening, faces, bodies);
    const auto message =
        inputs + ", expected" + describe(expected) + ", actual" + (success ? describe(bodies) : " rejected");
    requireSimulationCondition(failures, success && bodies == expected, message.c_str());
}

void checkSimultaneousFaces(int& failures, const MantleNetwork& network, const world::WorldGrid& grid) {
    const auto width = grid.totalCellCount;
    const auto walls = 3 * network.edges.size();
    const auto radial = network.faces.size() - width;
    const auto& sides = network.edgeBySide[8];
    const std::vector<MaterialBalance> opening(4 * width, {20, 40});
    std::vector<QuantityCount> faces(network.faces.size());
    // On the first 7x7 panel, cell 8 sends 3 to 7, 2 to 9 and 5 downwards.
    // It receives 7 from 1 and 5 from 15. Only ten opening counts remain.
    faces[walls + sides[0]] = -3;
    faces[walls + sides[1]] = 2;
    faces[walls + sides[2]] = 7;
    faces[walls + sides[3]] = -5;
    faces[radial + 8] = -5;
    faces[radial + 7] = 3;
    faces[walls + network.edgeBySide[9][1]] = 20;
    faces[2 * network.edges.size() + sides[0]] = -11;
    std::vector<MaterialBalance> result;
    requireSimulationCondition(failures,
                               world::transportUniformStocks(network.faces, faces, opening, result) &&
                                   result.at(3 * width + 8).mass == 22 && result.at(3 * width + 9).mass == 2,
                               "Accepted faces leave 22 counts in cell 8 and two entirely new counts in cell 9");

    // Before rounding the retained prefixes for host 8 are 0.5, 1.5, 2.5, 4.5, rounding to 0, 2, 2, 4.
    // Six retained counts are unmarked. Host 7 keeps its origin across the panel seam.
    const auto across = world::surfaceNeighbors(grid, 7)[0];
    const Bodies bodies{{7, 0, across, 7, 8., 1.}, {8, 0, 7, 1, 2., 3.},  {8, 1, 9, 2, 4., 5.},
                        {8, 2, 1, 2, 6., 7.},      {8, 3, 15, 4, 8., 9.}, {9, 0, 8, 20, 10., 11.},
                        {15, 2, 8, 7, 12., 13.}};
    Bodies expected{{7, 0, across, 7, 8., 0.}, {8, 1, 9, 2, 4., 0.}, {8, 3, 15, 2, 8., 0.}, {15, 2, 8, 5, 12., 0.}};
    checkRetention(failures, network, opening, faces, bodies, expected, "Two lateral debits and one radial debit");
    checkRetention(failures, network, opening, faces, {}, {}, "No incoming transfer creates a retained body");

    faces[radial + 8] = -16;
    auto candidate = bodies;
    requireSimulationCondition(failures, !planet::retainUnderthrusts(network, opening, faces, candidate),
                               "Reject 21 counts withdrawn from 20 even with 12 counts arriving");

    faces[walls + sides[2]] = -4;
    faces[walls + sides[3]] = 1;
    faces[radial + 8] = 8;
    expected.back().massCounts = 7;
    checkRetention(failures, network, opening, faces, bodies, expected, "Four lateral debits and a radial receipt");
}

void checkRemainders(int& failures, const MantleNetwork& network) {
    const auto width = network.edgeBySide.size();
    std::vector<MaterialBalance> opening(4 * width, {7, 14});
    std::vector<QuantityCount> faces(network.faces.size());
    const auto radial = faces.size() - width + 8;
    const Bodies bodies{{8, 0, 7, 1, 1., 0.}, {8, 1, 9, 1, 1., 0.}, {8, 2, 1, 1, 1., 0.}, {8, 3, 15, 2, 1., 0.}};
    for (int retained = 0; retained <= 7; ++retained) {
        faces[radial] = retained - 7;
        Bodies expected;
        int previous{};
        for (auto body : bodies) {
            // With denominator seven the nearest integer is floor((product + 3) / 7).
            const int prefix = body.hostSide == 3 ? 5 : static_cast<int>(body.hostSide) + 1;
            const int cumulative = (retained * prefix + 3) / 7;
            body.massCounts = cumulative - previous;
            previous = cumulative;
            if (body.massCounts) {
                expected.push_back(body);
            }
        }
        checkRetention(failures, network, opening, faces, bodies, expected,
                       std::format("Retain {}/7 counts", retained));
    }

    // (M-1)^2 / M = M-2 + 1/M. The last count stays with the second side.
    opening[3 * width + 8].mass = maximumCount;
    faces[radial] = -1;
    const Bodies full{{8, 0, 7, maximumCount - 1, 1., 0.}, {8, 1, 9, 1, 1., 0.}};
    auto expected = full;
    --expected.front().massCounts;
    checkRetention(failures, network, opening, faces, full, expected, "Withdraw one count from 2^127-1");
    faces[radial] = -maximumCount;
    checkRetention(failures, network, opening, faces, full, {}, "Withdraw the largest positive stock");
    faces[3 * network.edges.size() + network.edgeBySide[8][1]] = 1;
    auto candidate = full;
    requireSimulationCondition(failures, !planet::retainUnderthrusts(network, opening, faces, candidate),
                               "Reject two withdrawals totaling 2^127 counts without signed overflow");
}

void checkRejections(int& failures, const MantleNetwork& network) {
    const auto width = network.edgeBySide.size();
    std::vector<MaterialBalance> opening(4 * width, {maximumCount, 1});
    std::vector<QuantityCount> faces(network.faces.size());
    const world::Underthrust valid{8, 0, 7, 1, 1., 0.};
    const auto reject = [&](Bodies bodies, const char* message) {
        requireSimulationCondition(failures, !planet::retainUnderthrusts(network, opening, faces, bodies), message);
    };
    reject({valid, valid}, "Reject a repeated side");
    reject({{8, 1, 9, 1, 1., 0.}, valid}, "Reject descending sides");
    reject({{9, 0, 8, 1, 1., 0.}, valid}, "Reject descending hosts");
    reject({{static_cast<std::uint32_t>(width), 0, 7, 1, 1., 0.}}, "Reject an unknown host");
    reject({{8, 4, 7, 1, 1., 0.}}, "Reject an unknown host side");
    reject({{8, 0, 9, 1, 1., 0.}}, "Reject a source from another side");
    reject({{8, 0, 7, 0, 1., 0.}}, "Reject zero body mass");
    reject({{8, 0, 7, -1, 1., 0.}}, "Reject negative body mass");
    reject({valid, {8, 1, 9, maximumCount, 1., 0.}}, "Reject a prefix above 2^127-1");
    reject({{8, 0, 7, 1, 0., 0.}}, "Reject a missing footprint");
    reject({{8, 0, 7, 1, std::numeric_limits<double>::infinity(), 0.}}, "Reject an infinite footprint");
    reject({{8, 0, 7, 1, 1., std::numeric_limits<double>::quiet_NaN()}}, "Reject a nonfinite reaction");
    reject({{8, 0, 7, 1, 1., -1.}}, "Reject a negative reaction");

    const auto wall = 3 * network.edges.size() + network.edgeBySide[8][0];
    const auto radial = faces.size() - width + 8;
    auto damaged = network;
    const auto rejectNetwork = [&](const char* message) {
        Bodies bodies{valid};
        requireSimulationCondition(failures, !planet::retainUnderthrusts(damaged, opening, faces, bodies), message);
        damaged = network;
    };
    std::swap(damaged.faces[wall].first, damaged.faces[wall].second);
    rejectNetwork("Reject reversed lateral endpoints");
    std::swap(damaged.faces[radial].first, damaged.faces[radial].second);
    rejectNetwork("Reject reversed radial endpoints");
    damaged.edgeBySide[8][0] = static_cast<std::uint32_t>(network.edges.size());
    rejectNetwork("Reject a missing lateral edge");
    damaged.edgeBySide[7][1] = damaged.edgeBySide[7][0];
    rejectNetwork("Reject a nonreciprocal side");
    damaged.edges.pop_back();
    rejectNetwork("Reject a truncated edge table");
    damaged.faces.pop_back();
    rejectNetwork("Reject a truncated face table");

    faces[wall] = minimumCount;
    reject({valid}, "Reject unrepresentable reverse withdrawal");
    faces[wall] = 0;
    opening[3 * width + 8].mass = minimumCount;
    reject({valid}, "Reject a negative host stock");
    opening[3 * width + 8].mass = 0;
    reject({valid}, "Reject empty host");
    opening[3 * width + 8].mass = 1;
    opening.pop_back();
    reject({valid}, "Reject a missing opening stock");
    opening.push_back({1, 1});
    faces.pop_back();
    reject({valid}, "Reject a missing face settlement");
}

void checkEnergy(int& failures) {
    const auto check = [&](QuantityCount mass, QuantityCount energy, QuantityCount portion,
                           std::optional<QuantityCount> expected) {
        const auto actual = planet::thrustEnergyCounts({mass, energy}, portion);
        const auto show = [](std::optional<QuantityCount> count) {
            return count ? "0x" + world::encodeCount(*count) : "rejected";
        };
        const auto message = std::format("Mass counts {} of {}, energy counts {}, expected {}, actual {}",
                                         show(portion), show(mass), show(energy), show(expected), show(actual));
        requireSimulationCondition(failures, actual == expected, message.c_str());
    };
    check(0, 0, 0, 0);
    check(0, 0, 1, {});
    check(0, 1, 0, {});
    check(minimumCount, -1, 1, {});
    check(-1, minimumCount, 1, {});
    for (const int sign : {-1, 1}) {
        check(sign * 4, sign * 10, 0, 0);
        check(sign * 4, sign * 10, 1, 2);
        check(sign * 4, sign * 10, 3, 8);
        check(sign * 4, sign * 10, 4, 10);
        check(sign * 7, sign * 12, 4, 7);
        check(sign * 7, 0, 4, 0);
        check(sign * maximumCount, sign * (maximumCount - 1), maximumCount - 1, maximumCount - 2);
        check(sign * maximumCount, sign * maximumCount, maximumCount, maximumCount);
        check(sign * 4, sign * 10, -1, {});
        check(sign * 4, sign * 10, 5, {});
        check(sign * 4, -sign * 10, 1, {});
    }
}

} // namespace

int runThrustBalanceTests() {
    const auto grid = world::buildWorldGrid(7, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    const auto inventory = planet::makeInitialInventory(grid, std::nullopt);
    if (!inventory) {
        throw std::runtime_error("Missing mantle inventory for underthrust accounting");
    }
    const auto network = planet::buildMantleNetwork(*grid, planet::deriveHydrostaticProfile(*inventory).value());
    if (!network) {
        throw std::runtime_error("Missing mantle network for underthrust accounting");
    }
    int failures{};
    checkSimultaneousFaces(failures, *network, *grid);
    checkRemainders(failures, *network);
    checkRejections(failures, *network);
    checkEnergy(failures);
    return failures;
}

} // namespace derivean::simulation::test
