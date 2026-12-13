#include "PulseTransferChecks.hpp"
#include "SimulationTestSupport.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "planet-probe/fn/PointMotion.hpp"
#include "planet-transfer/fn/ApplyMaterialTransfer.hpp"
#include "planet/fn/PlanetState.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"
#include <algorithm>
#include <numeric>

namespace derivean::simulation::test {
namespace {

void checkExchange(int& failures, const planet::PlanetState& initial, const planet::MaterialTransfer& request) {
    // Topology belongs to the instantaneous exchange, before any pressure work.
    const auto& grid = *initial.grid;
    const auto cube = [&](auto site) {
        return world::probeCube(grid, grid.cellDirections[site.cellIndex], site.depthMeters, site.voxel);
    };
    const auto source = cube(request.first);
    const auto destination = cube(request.second);
    const auto& initialStock = *initial.materials->inventory;
    const auto before = world::sampleMaterial(initialStock, {}, source).value();
    const auto first = planet::applyMaterialTransfer(*initial.materials, request, {}, nullptr);
    requireSimulationCondition(
        failures, first && first != initial.materials && initialStock.history.empty() && initialStock.partition.empty(),
        "Exchange publishes a new immutable stock and its refinement together");
    if (!first) {
        return;
    }
    const auto& inventory = *first->inventory;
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
    const auto merge = planet::VolumeCoarsening{request.second.cellIndex, request.second.depthMeters};
    const auto merged = planet::coarsenCalculation(*first, merge);
    requireSimulationCondition(
        failures,
        merged && merged->inventory->partition.empty() && !inventory.partition.empty() &&
            merged->inventory->lastTransferInstant == inventory.lastTransferInstant &&
            merged->inventory->nextIdentifier == inventory.nextIdentifier &&
            merged->inventory->blocks == inventory.blocks &&
            merged->inventory->history.size() == inventory.history.size() &&
            !planet::coarsenCalculation(*merged, merge),
        "Changing resolution shares the material planes and preserves transfer time and identity");
    if (!merged) {
        return;
    }
    const auto restored = planet::applyMaterialTransfer(*merged, request, {0., 1.}, nullptr);
    requireSimulationCondition(failures, restored != nullptr,
                               "The same command can exchange the transported cuts again");
    if (restored) {
        const auto repeated = planet::applyMaterialTransfer(*restored, request, {0., 2.}, nullptr);
        requireSimulationCondition(failures, repeated != nullptr,
                                   "Returned fragments on their original wall can travel again");
        const auto& stock = *restored->inventory;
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

void checkRaisedStock(int& failures, const planet::PlanetState& initial) {
    auto raised = *initial.materials;
    auto inventory = std::make_shared<world::MaterialInventory>(*raised.inventory);
    inventory->surfaceDisplacementsMeters.resize(initial.grid->totalCellCount);
    inventory->surfaceDisplacementsMeters[2681] = .5;
    raised.inventory = inventory;
    const auto exchange = [&](double depth) {
        return planet::applyMaterialTransfer(raised, {{2681, -.125}, {2681, depth}}, {}, nullptr);
    };
    const auto upper = exchange(-.375);
    const auto crossing = exchange(750.);
    requireSimulationCondition(failures,
                               upper && upper->inventory->history.size() == 2 && crossing &&
                                   crossing->inventory->history.size() == 2 && !exchange(-.625),
                               "A raised column permits exchanges only within its actual support");
    if (upper) {
        const double gravity = raised.magmaOcean.layers.front().shell.gravityMetersPerSecondSquared;
        for (const auto& event : upper->inventory->history) {
            const double lift = world::computeVectorLength(event.recipientCenterMeters) -
                                world::computeVectorLength(event.sourceCenterMeters);
            requireSimulationNear(failures, "Work in the continued surface field",
                                  event.gravitationalEnergyChangeJoules,
                                  world::massKilograms(event.amount) * gravity * lift, 1.e-12, "J");
        }
    }
}

void checkPressureResponse(int& failures, const planet::PlanetState& initial) {
    const planet::MaterialTransfer request{{2681, 750.}, {2681, 100000.}};
    const planet::MaterialAction action = request;
    const auto first = planet::advancePlanet(initial, {0., 1.e-6}, nullptr, &action);
    requireSimulationCondition(failures, first && first->materials->flowOrigin.has_value(),
                               "A short observation samples the evolving contact");
    if (!first || !first->materials->flowOrigin) {
        return;
    }
    const auto& start = *first->materials->flowOrigin->inventory;
    const auto& grid = *initial.grid;
    const auto destination = world::probeCube(grid, grid.cellDirections[2681], 100000., {}).centerMeters;
    const auto owners = world::materialAtPoint(start, destination).owners;
    if (owners.size() != 1) {
        ++failures;
        return;
    }
    const auto& address = owners.front();
    const auto before = world::portionAt(start, address);
    const auto& inventory = *first->materials->inventory;
    const auto after = world::portionAt(inventory, address);
    const auto point = planet::pointMotion(*first->materials, destination);
    requireSimulationCondition(failures,
                               inventory.lastTransferInstant == std::pair{0., 0.} &&
                                   before.balance.mass == after.balance.mass &&
                                   after.balance.internalEnergy > before.balance.internalEnergy && point &&
                                   point->pressureAnomalyPascals < 0. && initial.materials->inventory->history.empty(),
                               "Exchange happens at the origin, followed by pressure work at fixed parcel mass");
    const auto sample = [&](double depth) {
        return planet::pointMotion(*first->materials,
                                   world::probeCube(grid, grid.cellDirections[2681], depth, {}).centerMeters);
    };
    const auto nearFace = sample(100000.065);
    const auto outside = sample(100001.);
    requireSimulationCondition(failures,
                               nearFace && outside && nearFace->pressurePascals < outside->pressurePascals &&
                                   nearFace->speedMetersPerSecond > outside->speedMetersPerSecond,
                               "Contact launches a local rarefaction in the surrounding material");
    const planet::MaterialTransfer adjacent{{2681, 100000.125}, {2681, 100010.}};
    requireSimulationCondition(
        failures, planet::applyMaterialTransfer(*first->materials, adjacent, first->clock, nullptr) != nullptr,
        "A second exchange with the moving stock is admissible at one microsecond");
    const auto continued = planet::advancePlanet(*first, {0., .001});
    const auto direct = planet::advancePlanet(initial, {0., .001}, nullptr, &action);
    requireSimulationCondition(failures,
                               continued && direct &&
                                   world::portionAt(*continued->materials->inventory, address).balance ==
                                       world::portionAt(*direct->materials->inventory, address).balance &&
                                   world::portionSupportCubicMeters(*continued->materials->inventory, address) ==
                                       world::portionSupportCubicMeters(*direct->materials->inventory, address),
                               "Intermediate observation leaves exact local work and deformation unchanged");
}

} // namespace

int runPlanetTransferTests() {
    int failures = 0;
    const auto state = planet::initializePlanet().value();
    checkRaisedStock(failures, state);
    checkPressureResponse(failures, state);
    pulses::checkSecondExchange(failures, state);
    const planet::MaterialAction shallow = planet::MaterialTransfer{{2681, .063}, {2681, 750.}};
    requireSimulationCondition(failures,
                               !planet::advancePlanet(state, {0., .1}, nullptr, &shallow) &&
                                   state.materials->inventory->history.empty(),
                               "Surface recession cannot silently truncate an insert");
    checkExchange(failures, state, {{2681, 1499.875}, {2681, 1500.125}});
    checkExchange(failures, state, {{2681, 1500., {world::voxelEdgeMeters, 13., 21., 37.}}, {2681, 1500.25}});
    return failures;
}
} // namespace derivean::simulation::test
