// 252 lines. A shared ring and integer replay check paired reconstruction, limiting and wave transport.
#include "SimulationTestSupport.hpp"
#include "counterflow-heat/fn/TransportCounterflowHeat.hpp"
#include "mantle-transport/fn/SettleCirculation.hpp"
#include "world-balance/fn/PostChange.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-flux/fn/UniformTransport.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <numbers>

namespace derivean::simulation::test {
namespace {

planet::MantleNetwork ring(unsigned width) {
    planet::MantleNetwork network;
    for (unsigned cell = 0; cell < width; ++cell) {
        const auto next = (cell + 1) % width;
        network.edges.push_back({std::min(cell, next), std::max(cell, next), 0, 1});
    }
    for (unsigned layer = 0; layer < 4; ++layer) {
        for (const auto& edge : network.edges) {
            network.faces.push_back({layer * width + edge.first, layer * width + edge.second});
        }
    }
    for (unsigned stock = 0; stock < 3 * width; ++stock) {
        network.faces.push_back({stock, stock + width});
    }
    return network;
}

void checkLinearFlux(int& failures) {
    constexpr unsigned width = 8;
    const auto network = ring(width);
    planet::MantleWorkspace workspace;
    planet::MantleFlow flow;
    workspace.faceMassCounts.resize(network.faces.size());
    // Each stock has 16 mass counts. A linear ramp rises 32 energy counts per mass count
    // per cell. Integrate the swept part of the ramp at 3|4, away from the periodic seam.
    for (unsigned stock = 0; stock < 4 * width; ++stock) {
        workspace.opening.push_back({16, 16 * 32 * (1 + stock % width)});
    }
    for (int moved : {1, 2, 8, 14, 15, 16}) {
        for (unsigned cell = 0; cell < width; ++cell) {
            workspace.faceMassCounts[width + cell] = cell + 1 < width ? moved : -moved;
            workspace.faceMassCounts[2 * width + cell] = -workspace.faceMassCounts[width + cell];
        }
        if (!planet::transportCounterflowHeat(network, workspace, &flow)) {
            requireSimulationCondition(failures, false, "Admit signed ring transport through a full cell displacement");
            return;
        }
        for (int direction : {-1, 1}) {
            const auto face = (direction > 0 ? width : 2 * width) + 3;
            const auto integral = direction * moved * (144 - direction * moved);
            const auto actual = flow.transfers.at(face).internalEnergy;
            const auto message =
                std::format("Linear ramp, displacement {}/16 cell, expected {}, actual {} energy counts",
                            direction * moved, integral, static_cast<long long>(actual));
            requireSimulationCondition(failures, actual == integral, message.c_str());
        }
    }
}

bool replay(const planet::MantleNetwork& network, planet::MantleWorkspace& workspace, const planet::MantleFlow& flow) {
    auto replayed = workspace.opening;
    auto remaining = workspace.opening;
    for (std::size_t face = 0; face < network.faces.size(); ++face) {
        const auto [first, second] = network.faces[face];
        const auto& transfer = flow.transfers.at(face);
        auto& donor = remaining[transfer.mass > 0 ? first : second];
        if (transfer.mass != workspace.faceMassCounts[face] || (!transfer.mass && transfer.internalEnergy) ||
            (transfer.mass > 0 ? transfer.internalEnergy < 0 : transfer.internalEnergy > 0) ||
            !world::postChange(donor, transfer, transfer.mass > 0) || donor.mass < 0 || donor.internalEnergy < 0 ||
            !world::postChange(replayed[first], transfer, true) || !world::postChange(replayed[second], transfer)) {
            return false;
        }
    }
    planet::MantleFlow repeated;
    return workspace.result == replayed && planet::transportCounterflowHeat(network, workspace, nullptr) &&
           workspace.result == replayed && planet::transportCounterflowHeat(network, workspace, &repeated) &&
           workspace.result == replayed && repeated.transfers == flow.transfers;
}

void checkJointLimit(int& failures) {
    const auto network = ring(3);
    for (bool cold : {false, true}) {
        planet::MantleWorkspace workspace;
        workspace.opening.assign(12, {8, 72});
        workspace.opening[0].internalEnergy = cold ? 1 : 64;
        workspace.opening[3].internalEnergy = cold ? 8 : 6;
        workspace.opening[6] = workspace.opening[3];
        workspace.faceMassCounts.resize(network.faces.size());
        workspace.faceMassCounts[3] = workspace.faceMassCounts[5] = 2;
        workspace.faceMassCounts[6] = workspace.faceMassCounts[8] = -2;
        workspace.faceMassCounts[12] = 2;
        // A cold radial receipt gives a minimum of ceil(6/8) = 1 count
        // and three counts of room above it. A hot receipt leaves only
        // three unsent opening counts. Both faces ask for 1.5 after limiting.
        planet::MantleFlow flow;
        if (!planet::transportCounterflowHeat(network, workspace, &flow) || !replay(network, workspace, flow)) {
            requireSimulationCondition(failures, false, "Replay the two withdrawals and radial receipt exactly");
            return;
        }
        const auto sent = flow.transfers.at(3).internalEnergy + flow.transfers.at(5).internalEnergy;
        requireSimulationCondition(
            failures, sent == (cold ? 7 : 6) && workspace.result[3].internalEnergy == (cold ? 1 : 16),
            cold ? "Two rounded faces respect the specific energy minimum" : "A hot receipt is never re-exported");
    }
}

void checkPairs(int& failures) {
    constexpr unsigned width = 8;
    const auto network = ring(width);
    planet::MantleWorkspace workspace;
    workspace.faceMassCounts.resize(network.faces.size());
    const auto check = [&](std::array<int, 4> directions, int jump, std::array<int, 4> expected,
                           const char* description, int deepestJump = 0) {
        workspace.opening.clear();
        for (unsigned stock = 0; stock < 4 * width; ++stock) {
            const int layer = stock / width;
            const unsigned cell = stock % width;
            workspace.opening.push_back({16, 16 * (32 * (1 + cell) + jump * layer + (layer == 0 ? deepestJump : 0))});
            workspace.faceMassCounts[stock] = directions[layer] * (cell + 1 == width ? -8 : 8);
        }
        planet::MantleFlow flow;
        std::vector<world::MaterialBalance> uniform, transfers;
        if (!world::transportUniformStocks(network.faces, workspace.faceMassCounts, workspace.opening, uniform,
                                           &transfers) ||
            !planet::transportCounterflowHeat(network, workspace, &flow)) {
            requireSimulationCondition(failures, false, description);
            return;
        }
        requireSimulationCondition(failures, replay(network, workspace, flow), description);
        if (expected == std::array<int, 4>{}) {
            requireSimulationCondition(failures, flow.transfers == transfers && workspace.result == uniform,
                                       description);
        }
        for (unsigned layer = 0; layer < 4; ++layer) {
            const auto face = layer * width + 3;
            const auto correction = flow.transfers.at(face).internalEnergy - transfers.at(face).internalEnergy;
            const auto details = std::format("{}, layer {}, expected {}, actual {} energy counts", description, layer,
                                             expected[layer], static_cast<long long>(correction));
            requireSimulationCondition(failures, correction == expected[layer], details.c_str());
        }
    };
    check({1, 1, 1, 1}, 0, {}, "Parallel flow");
    check({-1, 0, 1, 0}, 0, {}, "Nonadjacent layers");
    check({0, 1, -1, 0}, 256, {}, "Depth intervals overlap everywhere");
    check({0, 1, -1, 0}, 16, {0, 32, 32, 0}, "Half the lateral contrast survives a depth swap");
    // A vanishing gradient in the deeper pair cannot abruptly double the other pair's flux.
    check({1, -1, 1, 0}, 0, {0, 32, 32, 0}, "Mass shares are independent of temperature at contact", 32);
    check({1, -1, 1, 0}, 0, {1, 33, 32, 0}, "One count of separation across the deeper pair", 31);
    check({1, -1, 1, -1}, 0, {32, 64, 64, 32}, "Both middle faces share their mass, including the outer pairs");
}

// Cell averages of a translated cosine and the integral through the right face
// over one interval. Compare to the donor error on the very same admitted mass.
void checkWave(int& failures, unsigned width, double fraction) {
    const auto network = ring(width);
    planet::MantleWorkspace workspace;
    workspace.faceMassCounts.resize(network.faces.size());
    const double spacing = 2. * std::numbers::pi / width;
    constexpr double mass = 4096.;
    constexpr double mean = 2.5e6;
    const auto average = [](double center, double length) {
        return mean + 1.e4 * std::cos(center) * std::sin(length / 2.) / (length / 2.);
    };
    world::QuantityCount moved{};
    requireSimulationCondition(failures, world::quantizeMass(mass * fraction, moved), "Represent displaced mass");
    for (unsigned stock = 0; stock < 4 * width; ++stock) {
        const int cell = static_cast<int>(stock % width);
        workspace.opening.push_back(world::makeBalance(mass, mass * average(cell * spacing, spacing)).value());
        if (stock / width == 1 || stock / width == 2) {
            workspace.faceMassCounts[stock] =
                ((stock / width == 1) == (cell + 1 < static_cast<int>(width))) ? moved : -moved;
        }
    }
    const auto inputs = std::format("{} cell cosine, displacement {} cells", width, fraction);
    planet::MantleFlow flow;
    if (!planet::transportCounterflowHeat(network, workspace, &flow) || !replay(network, workspace, flow)) {
        requireSimulationCondition(failures, false, inputs.c_str());
        return;
    }
    double fluxError{}, uniformFluxError{}, shiftError{}, uniformShiftError{}, initialPower{}, finalPower{};
    const auto square = [](double value) {
        return value * value;
    };
    for (int cell = 0; cell < static_cast<int>(width); ++cell) {
        for (int direction : {-1, 1}) {
            const auto stock = width * (direction == 1 ? 1 : 2) + cell;
            const double current = world::internalEnergyJoules(workspace.result[stock]) / mass;
            const double opening = average(cell * spacing, spacing);
            const double shifted = average((cell - direction * fraction) * spacing, spacing);
            const double upstream = average((cell - direction) * spacing, spacing);
            const double signedFlux = world::internalEnergyJoules(flow.transfers.at(stock)) / mass *
                                      (cell + 1 < static_cast<int>(width) ? direction : -direction);
            const double integral =
                fraction * average((cell + 0.5 - direction * fraction / 2.) * spacing, fraction * spacing);
            fluxError += square(signedFlux - integral);
            uniformFluxError += square(fraction * (direction > 0 ? opening : upstream) - integral);
            shiftError += square(current - shifted);
            uniformShiftError += square(std::lerp(opening, upstream, fraction) - shifted);
            initialPower += square(opening - mean);
            finalPower += square(current - mean);
        }
    }
    const auto compare = [&](const char* measure, double corrected, double uniform) {
        const auto details = std::format("{}, {} RMS {} J/kg below donor {} J/kg", inputs, measure,
                                         std::sqrt(corrected / (2 * width)), std::sqrt(uniform / (2 * width)));
        requireSimulationCondition(failures, corrected < uniform, details.c_str());
    };
    compare("integrated flux per cell mass", fluxError, uniformFluxError);
    compare("shift", shiftError, uniformShiftError);
    requireSimulationCondition(failures, finalPower <= initialPower,
                               (inputs + ", no amplification of the wave").c_str());
}
} // namespace

int runCounterflowHeatTests() {
    int failures{};
    checkLinearFlux(failures);
    checkPairs(failures);
    checkJointLimit(failures);
    // The donor shares are exact. Rounding an antidiffusive flux upward can amplify this pulse.
    planet::MantleWorkspace workspace;
    const auto network = ring(8);
    workspace.faceMassCounts.resize(network.faces.size());
    for (unsigned index = 0; index < 32; ++index) {
        workspace.opening.push_back({4, std::array{28, 24, 24, 20, 28, 20, 12, 20}[index % 8]});
        if (index >= 8 && index < 24) {
            workspace.faceMassCounts[index] = (index < 16) != (index % 8 == 7) ? 1 : -1;
        }
    }
    const bool transported = planet::transportCounterflowHeat(network, workspace, nullptr);
    world::QuantityCount power{};
    for (const auto& stock : workspace.result) {
        power += stock.internalEnergy * stock.internalEnergy;
    }
    const auto details =
        std::format("One quarter cell, sum of squared counts {} <= opening 16256", static_cast<long long>(power));
    requireSimulationCondition(failures, transported && power <= 16256, details.c_str());
    for (unsigned width : {16U, 32U, 64U}) {
        for (double fraction : {0.03125, 0.5, 0.96875}) {
            checkWave(failures, width, fraction);
        }
    }
    return failures;
}
} // namespace derivean::simulation::test
