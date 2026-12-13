#include "thrust-balance/fn/ThrustBalance.hpp"

#include "mantle-exchange/fn/MixColumn.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "world-flux/fn/PreparedProportion.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::simulation::planet {
namespace {

using world::QuantityCount;

std::optional<QuantityCount> retainedOpeningMass(const MantleNetwork& network,
                                                 std::span<const QuantityCount> faceMassCounts, std::uint32_t host,
                                                 QuantityCount remaining, std::array<std::uint32_t, 4>& neighbors) {
    if (remaining <= 0) {
        return {};
    }
    // An inflow cannot fund another withdrawal or inherit this contact's origin.
    const auto debit = [&](std::size_t face, bool hostFirst) {
        const auto count = faceMassCounts[face];
        if (count == std::numeric_limits<QuantityCount>::min()) {
            return false;
        }
        const auto outward = hostFirst ? count : -count;
        if (outward > remaining) {
            return false;
        }
        if (outward > 0) {
            remaining -= outward;
        }
        return true;
    };

    const auto columns = network.edgeBySide.size();
    const auto surface = (mantleLayers - 1) * columns;
    const auto firstWall = (mantleLayers - 1) * network.edges.size();
    for (unsigned side = 0; side < neighbors.size(); ++side) {
        const auto index = network.edgeBySide[host][side];
        if (index >= network.edges.size()) {
            return {};
        }
        const auto [first, second, firstSide, secondSide] = network.edges[index];
        const bool hostFirst = first == host;
        const auto neighbor = hostFirst ? second : first;
        const auto opposite = hostFirst ? secondSide : firstSide;
        const auto wall = firstWall + index;
        const auto& face = network.faces[wall];
        if (first >= second || second >= columns || (!hostFirst && second != host) ||
            (hostFirst ? firstSide : secondSide) != side || opposite >= neighbors.size() ||
            network.edgeBySide[neighbor][opposite] != index || face.first != surface + first ||
            face.second != surface + second || !debit(wall, hostFirst)) {
            return {};
        }
        neighbors[side] = neighbor;
    }
    // The last radial band is oriented from the underlying stock to the host.
    const auto radial = network.faces.size() - columns + host;
    const auto& face = network.faces[radial];
    if (face.first != surface - columns + host || face.second != surface + host || !debit(radial, false)) {
        return {};
    }
    return remaining;
}

} // namespace

bool retainUnderthrusts(const MantleNetwork& network, std::span<const world::MaterialBalance> opening,
                        std::span<const QuantityCount> faceMassCounts, std::vector<world::Underthrust>& bodies) {
    const auto columns = network.edgeBySide.size();
    if (!columns || columns > std::numeric_limits<std::uint32_t>::max() / mantleLayers ||
        network.edges.size() != 2 * columns || network.faces.size() != (3 * mantleLayers - 1) * columns ||
        opening.size() != mantleLayers * columns || faceMassCounts.size() != network.faces.size()) {
        return false;
    }

    std::size_t written{};
    std::size_t index{};
    while (index < bodies.size()) {
        const auto host = bodies[index].hostCellIndex;
        if (host >= columns) {
            return false;
        }
        const auto mass = opening[(mantleLayers - 1) * columns + host].mass;
        std::array<std::uint32_t, 4> neighbors{};
        const auto remaining = retainedOpeningMass(network, faceMassCounts, host, mass, neighbors);
        if (!remaining) {
            return false;
        }

        // Round each cumulative share of the retained stock once, nearest even.
        // Differences telescope. The unmarked rock owns the final remainder.
        const auto divisor = world::flux::prepareProportion(mass);
        QuantityCount marked{}, retained{};
        unsigned nextSide{};
        do {
            auto body = bodies[index++];
            if (body.hostSide < nextSide || body.hostSide >= neighbors.size() ||
                body.sourceCellIndex != neighbors[body.hostSide] || body.massCounts <= 0 ||
                body.massCounts > mass - marked || !(body.footprintSquareMeters > 0.) ||
                !std::isfinite(body.footprintSquareMeters) || !(body.normalForceNewtons >= 0.) ||
                !std::isfinite(body.normalForceNewtons)) {
                return false;
            }
            nextSide = body.hostSide + 1;
            marked += body.massCounts;
            const auto cumulative = world::flux::proportion(*remaining, marked, divisor);
            body.massCounts = cumulative - retained;
            retained = cumulative;
            if (body.massCounts) {
                body.normalForceNewtons = 0.;
                bodies[written++] = body;
            }
        } while (index < bodies.size() && bodies[index].hostCellIndex == host);
        if (index < bodies.size() && bodies[index].hostCellIndex < host) {
            return false;
        }
    }
    bodies.resize(written);
    return true;
}

std::optional<QuantityCount> thrustEnergyCounts(const world::MaterialBalance& accepted,
                                                QuantityCount portionMassCounts) {
    // A transfer magnitude must fit in the positive opening balance of its donor.
    if (portionMassCounts < 0 || accepted.mass == std::numeric_limits<QuantityCount>::min() ||
        accepted.internalEnergy == std::numeric_limits<QuantityCount>::min()) {
        return {};
    }
    const auto mass = accepted.mass < 0 ? -accepted.mass : accepted.mass;
    const auto energy = accepted.mass < 0 ? -accepted.internalEnergy : accepted.internalEnergy;
    if (portionMassCounts > mass || energy < 0 || (!mass && energy)) {
        return {};
    }
    if (!portionMassCounts) {
        return 0;
    }
    return world::flux::proportion(energy, portionMassCounts, world::flux::prepareProportion(mass));
}

} // namespace derivean::simulation::planet
