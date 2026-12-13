// 261 lines. One integer face replay fixture resolves competing loops and both relief budgets.
#include "SimulationTestSupport.hpp"
#include "mantle-transport/fn/SettleCirculation.hpp"
#include "silicate-strength/constant/StrengthReference.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-flux/fn/UniformTransport.hpp"

#include <array>
#include <cstdint>
#include <format>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace derivean::simulation::test {
namespace {

using world::QuantityCount;
constexpr QuantityCount kilogram = world::UnsignedCount{1} << static_cast<unsigned>(world::massFractionBits);

planet::MantleNetwork makeNetwork(std::uint32_t width, std::vector<planet::MantleEdge> edges) {
    planet::MantleNetwork network;
    network.densityKilogramsPerCubicMeter = 2.;
    network.basalDensityKilogramsPerCubicMeter = 3.;
    network.referenceSurfaceMassCounts.assign(width, 20 * kilogram);
    network.referenceBasalMassCounts.assign(width, 20 * kilogram);
    network.edges = std::move(edges);
    for (unsigned offset = 0; offset < 4 * width; offset += width) {
        for (const auto& edge : network.edges) {
            network.faces.push_back({offset + edge.first, offset + edge.second});
        }
    }
    for (unsigned stock = 0; stock < 3 * width; ++stock) {
        network.faces.push_back({stock, stock + width});
    }
    return network;
}

void checkCount(int& failures, const std::string& inputs, const char* quantity, QuantityCount actual,
                QuantityCount expected) {
    // All counts in these small fixtures fit in a signed 64-bit diagnostic.
    const auto message = std::format("{} | {} expected {} mass counts, actual {}", inputs, quantity,
                                     static_cast<long long>(expected), static_cast<long long>(actual));
    requireSimulationCondition(failures, actual == expected, message.c_str());
}

planet::MantleFlow transport(int& failures, const std::string& inputs, const planet::MantleNetwork& network,
                             std::span<const double> rates, planet::MantleWorkspace& workspace) {
    const auto width = network.referenceSurfaceMassCounts.size();
    const std::vector<double> masses(4 * width, 20.);
    workspace.opening.resize(masses.size());
    for (std::size_t stock = 0; stock < masses.size(); ++stock) {
        // Distinct integer heat counts per mass count expose any spurious recrossing.
        workspace.opening[stock] = {20 * kilogram, (stock + 1) * 20 * kilogram};
    }
    planet::MantleFlow flow;
    if (!planet::settleCirculation(network, masses, rates, 2., workspace, &flow) ||
        !world::transportUniformStocks(network.faces, workspace.faceMassCounts, workspace.opening, workspace.result,
                                       &flow.transfers)) {
        throw std::runtime_error(inputs + " rejected");
    }
    const auto recorded = workspace.faceMassCounts;
    requireSimulationCondition(failures,
                               planet::settleCirculation(network, masses, rates, 2., workspace, nullptr) &&
                                   recorded == workspace.faceMassCounts,
                               (inputs + " | same faces without a recording").c_str());
    auto replay = workspace.opening;
    for (std::size_t face = 0; face < network.faces.size(); ++face) {
        const auto [first, second] = network.faces[face];
        const auto& transfer = flow.transfers.at(face);
        const auto donor = transfer.mass < 0 ? second : first;
        const auto heat = (donor + 1) * transfer.mass;
        replay[first].mass -= transfer.mass;
        replay[second].mass += transfer.mass;
        replay[first].internalEnergy -= heat;
        replay[second].internalEnergy += heat;
        if (transfer.mass != recorded[face] || transfer.internalEnergy != heat) {
            throw std::runtime_error(std::format("{} | wrong mass or donor heat on face {}", inputs, face));
        }
    }
    requireSimulationCondition(failures, replay == workspace.result,
                               (inputs + " | signed face replay closes every stock and heat count").c_str());
    return flow;
}

struct PairExchange {
    double firstConnection{};
    double secondConnection{};
    double upperCubicMetersPerSecond = 5.;
    double lowerCubicMetersPerSecond{};
    double surfaceKilograms{};
    double basalKilograms{};
    QuantityCount acceptedUpper = 10 * kilogram;
    QuantityCount acceptedLower{};
    QuantityCount acceptedSurface{};
    QuantityCount acceptedBasal{};
    QuantityCount expectedSheet{};
};

void checkPair(int& failures, int direction, const PairExchange& exchange) {
    const auto network = makeNetwork(2, {{0, 1, 1, 0}});
    planet::MantleWorkspace workspace;
    workspace.plate.sections.resize(2);
    workspace.plate.sections[0].strength.shearModulusPascals =
        exchange.firstConnection * planet::intactShearModulusPascals;
    workspace.plate.sections[1].strength.shearModulusPascals =
        exchange.secondConnection * planet::intactShearModulusPascals;
    workspace.surfaceKilograms = {direction * exchange.surfaceKilograms};
    workspace.basalKilograms = {direction * exchange.basalKilograms};
    const std::array rates{0., direction * exchange.lowerCubicMetersPerSecond,
                           direction * exchange.upperCubicMetersPerSecond};
    const auto inputs = std::format("Connection {}/{}, loops {}/{} m^3/s, surface/basal {}/{} kg",
                                    exchange.firstConnection, exchange.secondConnection, rates[2], rates[1],
                                    workspace.surfaceKilograms.front(), workspace.basalKilograms.front());
    const auto flow = transport(failures, inputs, network, rates, workspace);
    const auto sheet = direction * exchange.expectedSheet;
    const auto upper = direction * exchange.acceptedUpper;
    const auto lower = direction * exchange.acceptedLower;
    const auto surface = direction * exchange.acceptedSurface;
    const auto basal = direction * exchange.acceptedBasal;
    checkCount(failures, inputs, "sheet", flow.sheetTransfers.at(0), sheet);
    checkCount(failures, inputs, "surface budget", flow.surfaceTransfers.at(0), surface + sheet);
    checkCount(failures, inputs, "basal budget", flow.basalTransfers.at(0), basal - sheet);
    const std::array<QuantityCount, 10> faces{0,     -lower, lower - upper + basal, upper + surface, 0, 0,
                                              lower, -lower, upper - sheet,         sheet - upper};
    for (std::size_t face = 0; face < faces.size(); ++face) {
        checkCount(failures, inputs, std::format("face {}", face).c_str(), flow.transfers.at(face).mass, faces[face]);
    }
    for (unsigned cell = 0; cell < 2; ++cell) {
        const auto orientation = cell == 0 ? -1 : 1;
        const auto change = [&](unsigned stock) {
            return workspace.result[stock].mass - workspace.opening[stock].mass;
        };
        checkCount(failures, inputs, "upper change", change(6 + cell), orientation * (surface + sheet));
        checkCount(failures, inputs, "basal change", change(4 + cell), orientation * (basal - sheet));
    }
}

void checkSquare(int& failures, int direction, bool converging) {
    const auto network = makeNetwork(4, {{0, 1, 1, 0}, {1, 2, 3, 2}, {2, 3, 0, 1}, {0, 3, 3, 2}});
    planet::MantleWorkspace workspace;
    workspace.plate.sections.resize(4);
    for (auto& section : workspace.plate.sections) {
        section.strength.shearModulusPascals = planet::intactShearModulusPascals;
    }
    workspace.surfaceKilograms.resize(4);
    workspace.basalKilograms.resize(4);
    // Each corner supplies two 10 kg requests from 20 kg. Half of each is admitted.
    const double forward = direction * 2.5;
    const double across = converging ? -forward : forward;
    const std::array rates{0., 0., 0., 0., 0., 0., 0., 0., forward, forward, across, -across};
    const auto inputs = std::format("Solid square, direction {}, converging {}", direction, converging);
    const auto flow = transport(failures, inputs, network, rates, workspace);
    // England & McKenzie (1982), p. 299 (18), Appendix B (B9). Integrate
    // over a flat cell and the interval. Density times area times thickness
    // change equals incoming minus outgoing mass on its lateral walls.
    const auto amount = direction * 5 * kilogram;
    const auto other = converging ? -amount : amount;
    const std::vector<QuantityCount> expected{amount, amount, other, -other};
    requireSimulationCondition(failures, flow.sheetTransfers == expected && flow.surfaceTransfers == expected,
                               (inputs + " | all accepted upper flow stays in the sheet").c_str());
    for (unsigned edge = 0; edge < 4; ++edge) {
        const auto description = std::format("{} | wall {}", inputs, edge);
        checkCount(failures, description, "upper flow", flow.transfers.at(12 + edge).mass, expected[edge]);
        checkCount(failures, description, "return flow", flow.transfers.at(8 + edge).mass, -expected[edge]);
        checkCount(failures, description, "basal budget", flow.basalTransfers.at(edge), -expected[edge]);
    }
    const auto gain = converging ? direction * 10 * kilogram : 0;
    const std::array<QuantityCount, 4> expectedChange{-gain, 0, gain, 0};
    // Two walls at 1.25 m^3/s for 2 s over 128 m^2. The reference
    // thickness change and the inventory projection are both exact in binary.
    const double growthMeters = converging ? direction * 2. * 1.25 * 2. / 128. : 0.;
    const std::array expectedMeters{-growthMeters, 0., growthMeters, 0.};
    for (unsigned cell = 0; cell < 4; ++cell) {
        const auto description = std::format("{} | cell {}", inputs, cell);
        const auto change = workspace.result[12 + cell].mass - 20 * kilogram;
        checkCount(failures, description, "upper", change, expectedChange[cell]);
        const double meters = world::massKilograms({.mass = change}) / (128. * network.densityKilogramsPerCubicMeter);
        requireSimulationCondition(
            failures, meters == expectedMeters[cell],
            std::format("{} | thickness change expected {} m, actual {} m", description, expectedMeters[cell], meters)
                .c_str());
        checkCount(failures, description, "basal", workspace.result[8 + cell].mass - 20 * kilogram,
                   -expectedChange[cell]);
        checkCount(failures, description, "radial", flow.transfers.at(24 + cell).mass, 0);
    }
}

} // namespace

int runSheetContinuityTests() {
    int failures{};
    const auto network = makeNetwork(2, {{.first = 0, .second = 1}});
    for (const unsigned endpoint : {0u, 1u}) {
        planet::MantleWorkspace workspace;
        workspace.surfaceKilograms = {0.};
        workspace.plate.sections.resize(2);
        workspace.plate.sections[endpoint].strength.shearModulusPascals = std::numeric_limits<double>::quiet_NaN();
        const std::vector<double> masses(8, 20.);
        requireSimulationCondition(
            failures, !planet::settleCirculation(network, masses, std::array{0., 0., 5.}, 2., workspace, nullptr),
            "Invalid modulus on either side cannot be masked by a weaker neighbor");
    }
    for (const int direction : {-1, 1}) {
        // 5 m^3/s times 2 s times 2 kg/m^3 requests one complete turnover.
        // The connected share is a game assumption bounded by the weaker end.
        checkPair(failures, direction, {});
        checkPair(failures, direction, {.firstConnection = 1.});
        checkPair(failures, direction, {.secondConnection = 1.});
        checkPair(failures, direction, {.firstConnection = 1., .secondConnection = 1., .expectedSheet = 10 * kilogram});
        checkPair(failures, direction,
                  {.firstConnection = 0.3, .secondConnection = 0.8, .expectedSheet = 3 * kilogram});
        checkPair(failures, direction,
                  {.firstConnection = 0.8, .secondConnection = 0.3, .expectedSheet = 3 * kilogram});
        // One admitted count at half connection. The radial half rounds to even zero.
        checkPair(failures, direction,
                  {.firstConnection = 0.5,
                   .secondConnection = 1.,
                   .upperCubicMetersPerSecond = 0x1p-52,
                   .acceptedUpper = 1,
                   .expectedSheet = 1});
        // A sub-count connected contribution leaves that same single count circulating.
        checkPair(failures, direction,
                  {.firstConnection = 0.3,
                   .secondConnection = 0.8,
                   .upperCubicMetersPerSecond = 0x1p-52,
                   .acceptedUpper = 1});
        // Both horizontal faces cancel, leaving only 3.5 kg of radial exchange.
        checkPair(failures, direction,
                  {.firstConnection = 0.3,
                   .secondConnection = 0.8,
                   .upperCubicMetersPerSecond = 2.5,
                   .surfaceKilograms = -10.,
                   .basalKilograms = 10.,
                   .acceptedUpper = 5 * kilogram,
                   .acceptedSurface = -5 * kilogram,
                   .acceptedBasal = 5 * kilogram,
                   .expectedSheet = 3 * kilogram / 2});
        // Both loops and the basal request share a 20 kg corner with 60 kg
        // demand. Surface demand at its donor is also 60 kg including the loop.
        checkPair(failures, direction,
                  {.firstConnection = 0.8,
                   .secondConnection = 0.3,
                   .lowerCubicMetersPerSecond = -5.,
                   .surfaceKilograms = -40.,
                   .basalKilograms = 20.,
                   .acceptedUpper = 5 * kilogram,
                   .acceptedLower = -5 * kilogram,
                   .acceptedSurface = -10 * kilogram,
                   .acceptedBasal = 5 * kilogram,
                   .expectedSheet = 3 * kilogram / 2});
        checkSquare(failures, direction, false);
        checkSquare(failures, direction, true);
    }
    return failures;
}

} // namespace derivean::simulation::test
