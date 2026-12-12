#include "SimulationTestSupport.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "planet/fn/PlanetState.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"
#include <algorithm>
#include <numeric>

namespace derivean::simulation::test {
namespace {

void checkExchange(int& failures, const planet::PlanetState& initial, const planet::MaterialTransfer& request) {
    const planet::MaterialAction exchange = request;
    const auto& grid = *initial.grid;
    const auto cube = [&](auto site) {
        return world::probeCube(grid, grid.cellDirections[site.cellIndex], site.depthMeters, site.voxel);
    };
    const auto source = cube(request.first);
    const auto destination = cube(request.second);
    const auto& initialStock = *initial.materials->inventory;
    const auto before = world::sampleMaterial(initialStock, {}, source).value();
    const auto first = planet::advancePlanet(initial, {0., 1.}, nullptr, &exchange);
    requireSimulationCondition(failures,
                               first && first->materials != initial.materials && initialStock.history.empty() &&
                                   initialStock.partition.empty(),
                               "Exchange publishes a new immutable stock and its refinement together");
    if (!first) {
        return;
    }
    const auto& inventory = *first->materials->inventory;
    const auto recipient = world::sampleMaterial(inventory, inventory.partition, destination).value();
    requireSimulationCondition(failures,
                               recipient.geometry.parts.size() == 4 &&
                                   recipient.shares.size() == before.shares.size() &&
                                   before.contacts.size() == recipient.contacts.size(),
                               "Solver leaves preserve material identity and topology");
    if (!before.contacts.empty() && !recipient.contacts.empty()) {
        const auto& contact = recipient.contacts.front();
        requireSimulationNear(failures, "Transferred contact area", contact.areaSquareMeters,
                              before.contacts.front().areaSquareMeters, 1.e-12, "m²");
        const auto normal = world::localVector({{}, source.axes}, before.contacts.front().areaVectorSquareMeters);
        const auto carried = world::localVector({{}, destination.axes}, contact.areaVectorSquareMeters);
        requireSimulationNear(failures, "Contact normal in the transported frame",
                              world::computeVectorLength(world::subtractVectors(normal, carried)), 0., 1.e-12, "m²");
    }
    const auto& materials = *initial.materials;
    const auto& core = materials.liquidCore.elements;
    const double mass = std::accumulate(core.begin(), core.end(), materials.magmaOcean.silicateMassKilograms);
    const double surfaceGravity = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * mass /
                                  (grid.planetRadiusMeters * grid.planetRadiusMeters);
    for (const auto& event : inventory.history) {
        const double lift = world::computeVectorLength(event.recipientCenterMeters) -
                            world::computeVectorLength(event.sourceCenterMeters);
        const auto amount = world::massKilograms(event.amount);
        // Within 1.6 km the difference from the surface field must be below
        // one percent for this seed. This also checks the direction of work.
        requireSimulationNear(failures, "Specific lift work per metre", event.externalWorkJoules / (amount * lift),
                              surfaceGravity, .01 * surfaceGravity, "m/s²");
    }
    const planet::MaterialAction merge = planet::VolumeCoarsening{request.second.cellIndex, request.second.depthMeters};
    const auto merged = planet::advancePlanet(*first, {0., 2.}, nullptr, &merge);
    requireSimulationCondition(
        failures,
        merged && merged->materials->inventory->partition.empty() && !inventory.partition.empty() &&
            merged->materials->inventory->lastTransferInstant == inventory.lastTransferInstant &&
            merged->materials->inventory->nextIdentifier == inventory.nextIdentifier &&
            merged->materials->inventory->blocks == inventory.blocks &&
            merged->materials->inventory->history.size() == inventory.history.size() &&
            !planet::advancePlanet(*merged, {0., 3.}, nullptr, &merge),
        "Changing resolution shares the material planes and preserves transfer time and identity");
    if (!merged) {
        return;
    }
    const auto restored = planet::advancePlanet(*merged, {0., 3.}, nullptr, &exchange);
    requireSimulationCondition(failures, restored.has_value(),
                               "The same command can exchange the transported cuts again");
    if (restored) {
        const auto repeated = planet::advancePlanet(*restored, {0., 4.}, nullptr, &exchange);
        requireSimulationCondition(failures, repeated.has_value(),
                                   "Returned fragments on their original wall can travel again");
        const auto& stock = *restored->materials->inventory;
        const auto reading = world::sampleMaterial(stock, {}, source).value();
        for (const auto& share : before.shares) {
            const auto& origin = world::portionAt(initialStock, share.region.owners.front()).origin;
            const auto found = std::ranges::find_if(reading.shares, [&](const auto& entry) {
                return world::portionAt(stock, entry.region.owners.front()).origin == origin;
            });
            requireSimulationCondition(failures, found != reading.shares.end(),
                                       "Origin is preserved across the return");
            if (found != reading.shares.end()) {
                requireSimulationNear(failures, "Returned mass", found->massKilograms, share.massKilograms, 1.e-8,
                                      "kg");
            }
        }
    }
}

} // namespace

int runPlanetTransferTests() {
    int failures = 0;
    const auto state = planet::initializePlanet({42, world::standardPanelWidth}).value();
    checkExchange(failures, state, {{668, 1499.875}, {668, 1500.125}});
    checkExchange(failures, state, {{668, 1500., {world::voxelEdgeMeters, 13., 21., 37.}}, {668, 1500.25}});
    return failures;
}
} // namespace derivean::simulation::test
