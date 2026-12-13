#include "thrust-profile/fn/ThrustProfiles.hpp"

#include "planet/schema/PlanetMaterials.hpp"
#include "silicate-sample/fn/SampleSilicate.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-interface-sector/fn/InterfaceSector.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-underthrust/fn/UnderthrustSection.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::simulation::planet {
namespace {

// underthrustSection has checked the two occupied ranges and their common
// composition. Read the confirmed balances, including any partial interval.
std::optional<world::MaterialBalance> surfaceStock(const world::MaterialInventory& inventory, std::uint32_t cell) {
    const auto& grid = *inventory.grid;
    const auto& radii = grid.sphericalRadiiMeters;
    const auto surface = std::ranges::find(radii, grid.planetRadiusMeters);
    const auto plane = grid.transitionIntervals + static_cast<std::uint32_t>(surface - radii.begin() - 1);
    const auto view = world::materialAt(inventory, world::columnAddress(grid, plane, cell));
    if (view.portions.size() != 1) {
        return {};
    }
    const auto& portion = view.portions.front();
    if (portion.balance.internalEnergy <= 0 ||
        !isDrySilicate(inventory, world::definitionAt(view, 0).identity, portion)) {
        return {};
    }
    return portion.balance;
}

bool readTransfer(ThrustProfile& profile, const MantleFlow& flow) {
    const auto& body = profile.body;
    for (const auto& transfer : flow.thrustTransfers) {
        if (transfer.hostCellIndex != body.hostCellIndex || transfer.hostSide != body.hostSide ||
            transfer.sourceCellIndex != body.sourceCellIndex) {
            continue;
        }
        if (profile.transfer || !time::isFiniteSimulationClock(flow.start) || !(flow.durationSeconds > 0.) ||
            !std::isfinite(flow.durationSeconds) || transfer.massCounts <= 0 || transfer.energyCounts < 0 ||
            !std::isfinite(transfer.shorteningMeters) || !std::isfinite(transfer.slidingMeters) ||
            !std::isfinite(transfer.compressionPascals) || !std::isfinite(transfer.failureDepthMeters) ||
            !std::isfinite(transfer.densityContrastKilogramsPerCubicMeter) ||
            !std::isfinite(transfer.bendingResistanceNewtonsPerMeter)) {
            return false;
        }
        profile.transfer = transfer;
    }
    return true;
}

bool readProfile(ThrustProfile& profile, const PlanetMaterials& materials, const world::Underthrust& body) {
    const auto& inventory = *materials.inventory;
    const auto& grid = *inventory.grid;
    const auto section = world::underthrustSection(inventory, body);
    if (!section) {
        return false;
    }
    const auto source = surfaceStock(inventory, body.sourceCellIndex);
    const auto host = surfaceStock(inventory, body.hostCellIndex);
    const double sourceArea = grid.cellAreasSquareMeters[body.sourceCellIndex];
    const double hostArea = grid.cellAreasSquareMeters[body.hostCellIndex];
    if (!source || !host || !(sourceArea > 0.) || !(hostArea > 0.) || !std::isfinite(sourceArea) ||
        !std::isfinite(hostArea)) {
        return false;
    }

    profile.body = body;
    profile.sourceHeightMeters = world::surfaceDisplacementMeters(inventory, body.sourceCellIndex);
    profile.hostHeightMeters = world::surfaceDisplacementMeters(inventory, body.hostCellIndex);
    // Opposite forces act over different reference areas (SI Brochure, table 4, Pa = N/m²).
    profile.sourcePressurePascals = -body.normalForceNewtons / sourceArea;
    profile.hostPressurePascals = body.normalForceNewtons / hostArea;
    profile.bendRadiusMeters = section->radiusMeters;
    profile.reachMeters = section->reachMeters;
    profile.massKilograms = world::massKilograms({.mass = body.massCounts});
    profile.hostMassKilograms = world::massKilograms(*host);
    profile.sourceMassKilograms = world::massKilograms(*source);
    profile.specificEnergyJoulesPerKilogram = world::specificEnergyJoulesPerKilogram(host->internalEnergy, host->mass);
    if (!std::isfinite(profile.sourcePressurePascals) || !std::isfinite(profile.hostPressurePascals) ||
        (materials.mantleFlow && !readTransfer(profile, *materials.mantleFlow))) {
        return false;
    }
    for (std::size_t index = 0; index < profile.stations.size(); ++index) {
        // Scale both coordinates from their endpoints. Multiplying reach by
        // edge length could round a full sector's last station past its end.
        const double fraction = static_cast<double>(index) / (profile.stations.size() - 1);
        const double distance = fraction * section->reachMeters;
        const auto direction =
            world::interfaceDirection(grid, body.hostCellIndex, body.hostSide, fraction * body.footprintSquareMeters);
        const auto span = world::underthrustSpan(*section, distance);
        if (!direction || !span) {
            return false;
        }
        profile.stations[index] = {.distanceMeters = distance,
                                   .topDepthMeters = grid.planetRadiusMeters - span->topRadiusMeters,
                                   .bottomDepthMeters = grid.planetRadiusMeters - span->bottomRadiusMeters,
                                   .direction = *direction};
    }
    return true;
}

} // namespace

std::optional<std::vector<ThrustProfile>> thrustProfiles(const PlanetMaterials& materials, std::uint32_t cellIndex) {
    if (!materials.inventory || !materials.inventory->grid) {
        return {};
    }
    const auto& inventory = *materials.inventory;
    const auto& grid = *inventory.grid;
    const auto& bodies = inventory.underthrusts;
    if (cellIndex >= grid.totalCellCount || grid.panelWidth > world::planetPanelWidth ||
        grid.totalCellCount != world::surfaceCellCount(grid.panelWidth)) {
        return {};
    }
    std::vector<ThrustProfile> profiles;
    if (bodies.empty()) {
        return profiles;
    }
    if (grid.sphericalRadiiMeters.size() < 3 || grid.cellAreasSquareMeters.size() != grid.totalCellCount) {
        return {};
    }

    // Only the four neighbours can host material from this column. Search
    // the committed host index before opening any (possibly cold) stocks.
    const auto collect = [&](std::uint32_t host) {
        auto body = std::ranges::lower_bound(bodies, host, {}, &world::Underthrust::hostCellIndex);
        unsigned nextSide = 0;
        for (; body != bodies.end() && body->hostCellIndex == host; ++body) {
            if (body->hostSide < nextSide || body->hostSide >= 4) {
                return false;
            }
            nextSide = body->hostSide + 1;
            if ((host == cellIndex || body->sourceCellIndex == cellIndex) &&
                !readProfile(profiles.emplace_back(), materials, *body)) {
                return false;
            }
        }
        return true;
    };
    if (!collect(cellIndex) || !std::ranges::all_of(world::surfaceNeighbors(grid, cellIndex), collect)) {
        return {};
    }
    std::ranges::sort(profiles, [](const ThrustProfile& first, const ThrustProfile& second) {
        const auto& left = first.body;
        const auto& right = second.body;
        if (left.massCounts != right.massCounts) {
            return left.massCounts > right.massCounts;
        }
        return std::pair{left.hostCellIndex, left.hostSide} < std::pair{right.hostCellIndex, right.hostSide};
    });
    return profiles;
}

} // namespace derivean::simulation::planet
