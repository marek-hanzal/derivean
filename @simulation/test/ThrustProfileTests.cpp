#include "SimulationTestSupport.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet-probe/fn/DescribeVolume.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "thrust-profile/fn/ThrustProfiles.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-interface-sector/fn/InterfaceSector.hpp"
#include "world-material/fn/Inventory.hpp"

#include <cmath>
#include <limits>
#include <memory>
#include <numeric>

namespace derivean::simulation::test {
namespace {

constexpr double radius = planet::planetReferenceRadiusMeters;
constexpr double reach = 8000.;
constexpr double sourceHeight = 15.125;
constexpr double hostHeight = 35.25;
constexpr double basalDisplacement = -420.;

// Integral of (1 - depth / R)^2 starting at the reference sphere, in m³/m².
double volumeDepth(double depth) {
    const double ratio = depth / radius;
    return depth * (1. - ratio + ratio * ratio / 3.);
}

void checkSection(int& failures, const planet::ThrustProfile& profile, const world::WorldGrid& grid) {
    const auto& stations = profile.stations;
    const auto& body = profile.body;
    const double hostArea = grid.cellAreasSquareMeters.at(body.hostCellIndex);
    constexpr double thickness = radius / 64.;
    const double stockDepth = volumeDepth(thickness - basalDisplacement) - volumeDepth(-hostHeight);
    const double portionDepth = stockDepth * (profile.massKilograms / profile.hostMassKilograms) *
                                (hostArea / profile.body.footprintSquareMeters);
    requireSimulationCondition(failures,
                               profile.bendRadiusMeters == thickness && profile.hostHeightMeters == hostHeight &&
                                   profile.sourceHeightMeters == sourceHeight && stations.size() == 17,
                               "Read the two current surfaces and original bend radius across the panel seam");
    // A planetary radius has 0.93 nm spacing. Allow eight spacings for inversion and differencing.
    constexpr double tolerance = 8.e-9;
    for (std::size_t index = 0; index < stations.size(); ++index) {
        const auto& station = stations[index];
        const double distance = reach * index / 16.;
        requireSimulationNear(failures, "Section distance from the entry edge", station.distanceMeters, distance,
                              tolerance, "m");
        requireSimulationNear(failures, "Reference depth of the bent upper boundary in volume coordinates",
                              volumeDepth(station.topDepthMeters),
                              volumeDepth(-sourceHeight) + distance * distance / (2. * thickness), tolerance, "m");
        requireSimulationNear(failures, "Stock per unit footprint at each station",
                              volumeDepth(station.bottomDepthMeters) - volumeDepth(station.topDepthMeters),
                              portionDepth, tolerance, "m");
        const auto position = world::interfacePosition(grid, body.hostCellIndex, station.direction).value();
        // Round trip through the unit ray and the tangent chart at the panel seam.
        const double projectedDistance = position.coveredAreaSquareMeters / body.footprintSquareMeters * reach;
        requireSimulationNear(failures, "Distance resolved from the station ray", projectedDistance, distance,
                              4. * world::projectionRoundoff * radius, "m");
        requireSimulationNear(failures, "Station ray", world::computeVectorLength(station.direction), 1.,
                              4. * std::numeric_limits<double>::epsilon(), "unit");
    }
}

void checkProbe(int& failures, const planet::PlanetMaterials& materials, const planet::ThrustProfile& profile) {
    const auto& grid = *materials.inventory->grid;
    const auto& body = profile.body;
    const auto source = planet::describeVolume(materials, grid.cellDirections.at(body.sourceCellIndex), 750.);
    const auto& entry = source.at("underthrusts").at(0);
    const auto& transfer = entry.at("transfer");
    requireSimulationCondition(
        failures,
        !source.contains("underthrustAtPoint") && entry.at("hostCellIndex") == body.hostCellIndex &&
            entry.at("hostSide") == body.hostSide && entry.at("sourceCellIndex") == body.sourceCellIndex &&
            entry.at("massCounts") == world::encodeCount(body.massCounts) && entry.at("stations").size() == 17 &&
            entry.at("normalForceNewtons") == body.normalForceNewtons &&
            entry.at("sourcePressurePascals") == profile.sourcePressurePascals &&
            entry.at("hostPressurePascals") == profile.hostPressurePascals,
        "A source sees the same oriented body and loads without owning its buried point");
    requireSimulationCondition(
        failures,
        transfer.at("massCounts") == "00000000000000001000000000000001" &&
            transfer.at("energyCounts") == "00000000000000004000000000000003" &&
            transfer.at("massKilograms") == 1024. && transfer.at("energyJoules") == 0x1p30 &&
            transfer.at("massFractionBits") == 50 && transfer.at("energyFractionBits") == 32 &&
            transfer.at("start").at("localSeconds") == 0.125 && transfer.at("durationSeconds") == 4.5 &&
            transfer.at("slidingMeters") == -2. && transfer.at("failureDepthMeters") == 500.,
        "Current transfer keeps its interval, signs and low bits below the precision of kilograms and joules");

    const auto& middle = entry.at("stations").at(8);
    const auto ray = sphere::computeDirectionFromGeographicDegrees(middle.at("latitudeDegrees").get<double>(),
                                                                   middle.at("longitudeDegrees").get<double>());
    const double top = middle.at("topDepthMeters");
    const double bottom = middle.at("bottomDepthMeters");
    const auto inside = planet::describeVolume(materials, ray, std::midpoint(top, bottom), 2, 1, {.yawDegrees = 25.});
    const auto& hit = inside.at("underthrustAtPoint");
    requireSimulationCondition(
        failures,
        inside.at("underthrusts") == source.at("underthrusts") && hit.at("hostCellIndex") == body.hostCellIndex &&
            hit.at("hostSide") == body.hostSide && hit.at("sourceCellIndex") == body.sourceCellIndex &&
            inside.at("materialProfile").at("specificInternalEnergyJoulesPerKilogram") ==
                entry.at("specificEnergyJoulesPerKilogram"),
        "Geographic re-probe inside the host survives private cuts and shares the host's current energy");
    const auto above = planet::describeVolume(materials, ray, top - 1.);
    const auto below = planet::describeVolume(materials, ray, bottom + 1.);
    requireSimulationCondition(
        failures,
        above.at("underthrusts") == below.at("underthrusts") && !above.contains("underthrustAtPoint") &&
            !below.contains("underthrustAtPoint"),
        "The same ray one metre outside either boundary has the column profile without a point hit");
}

} // namespace

int runThrustProfileTests() {
    int failures{};
    constexpr unsigned width = 10;
    const auto grid = world::buildWorldGrid(width, planet::referenceRadiiMeters, radius);
    auto inventory = std::make_shared<world::MaterialInventory>(planet::makeInitialInventory(grid, 42).value());
    const auto host = world::surfaceIndex(width, 0, width - 1, 4);
    const auto neighbors = world::surfaceNeighbors(*grid, host);
    const auto source = neighbors[1];
    const auto stock = [&](std::uint32_t cell) {
        const auto address = world::columnAddress(*grid, grid->transitionIntervals + 3, cell);
        return world::materialAt(*inventory, address).portions.front().balance;
    };
    const auto hostStock = stock(host);
    const auto sourceStock = stock(source);
    planet::PlanetMaterials materials{.inventory = inventory};
    const auto empty = planet::describeVolume(materials, grid->cellDirections.at(host), 750.);
    requireSimulationCondition(failures,
                               planet::thrustProfiles(materials, host).value().empty() &&
                                   !empty.contains("underthrusts") && !empty.contains("underthrustAtPoint") &&
                                   !planet::thrustProfiles({}, host) &&
                                   !planet::thrustProfiles(materials, grid->totalCellCount),
                               "A resolved empty column differs from an unavailable inventory or unknown cell");

    inventory->surfaceDisplacementsMeters.resize(grid->totalCellCount);
    inventory->basalDisplacementsMeters.resize(grid->totalCellCount);
    inventory->surfaceDisplacementsMeters[host] = hostHeight;
    inventory->surfaceDisplacementsMeters[source] = sourceHeight;
    inventory->basalDisplacementsMeters[host] = basalDisplacement;
    const double edge = world::interfaceSector(*grid, host, 1).value().edgeLengthMeters;
    const world::Underthrust body{host, 1, source, hostStock.mass / 10000, reach * edge, 2.e15};
    inventory->underthrusts = {body};
    auto flow = std::make_shared<planet::MantleFlow>();
    flow->start = {86400., 0.125};
    flow->durationSeconds = 4.5;
    flow->openingUnderthrusts = {body};
    flow->openingUnderthrusts.front().massCounts /= 2;
    const planet::ThrustTransfer transfer{.hostCellIndex = host,
                                          .hostSide = 1,
                                          .sourceCellIndex = source,
                                          .massCounts = (world::UnsignedCount{1} << 60u) + 1,
                                          .energyCounts = (world::UnsignedCount{1} << 62u) + 3,
                                          .shorteningMeters = 10.,
                                          .slidingMeters = -2.,
                                          .compressionPascals = 1.e8,
                                          .failureDepthMeters = 500.,
                                          .densityContrastKilogramsPerCubicMeter = 15.,
                                          .bendingResistanceNewtonsPerMeter = 3.e9};
    flow->thrustTransfers = {transfer};
    materials.mantleFlow = flow;
    const auto profile = planet::thrustProfiles(materials, host).value().at(0);
    requireSimulationCondition(
        failures,
        profile.body == body && profile.transfer == transfer &&
            profile.massKilograms == world::massKilograms({.mass = body.massCounts}) &&
            profile.hostMassKilograms == world::massKilograms(hostStock) &&
            profile.sourceMassKilograms == world::massKilograms(sourceStock) &&
            planet::thrustProfiles(materials, source).value().at(0).body == body &&
            planet::thrustProfiles(materials, 0).value().empty(),
        "Current host includes the subset once and both cells see its latest entry independent of the opening body");
    checkSection(failures, profile, *grid);
    checkProbe(failures, materials, profile);

    flow->thrustTransfers.front().sourceCellIndex = neighbors[0];
    const auto stale = planet::describeVolume(materials, grid->cellDirections.at(host), 5.);
    requireSimulationCondition(failures, !stale.at("underthrusts").at(0).contains("transfer"),
                               "An entry on the same side from a different source cannot supply the latest transfer");
    materials.mantleFlow.reset();
    const auto smaller = body.massCounts - 1;
    inventory->underthrusts = {{host, 0, neighbors[0], smaller, body.footprintSquareMeters, 3.e14},
                               body,
                               {host, 2, neighbors[2], smaller, body.footprintSquareMeters, 5.e14},
                               {neighbors[3], 2, host, smaller, body.footprintSquareMeters, 7.e14}};
    const auto ordered = planet::thrustProfiles(materials, host).value();
    requireSimulationCondition(failures,
                               ordered.size() == 4 && ordered.at(0).body == body && !ordered.at(0).transfer &&
                                   ordered.at(1).massKilograms == profile.massKilograms &&
                                   ordered.at(1).body.hostSide == 0 && ordered.at(2).body.hostSide == 2 &&
                                   ordered.at(3).body.hostCellIndex == neighbors[3],
                               "One count orders rounded ties before host and side, including outgoing entries");
    const auto& unequal = ordered.at(1);
    requireSimulationCondition(failures,
                               unequal.sourcePressurePascals == -3.e14 / grid->cellAreasSquareMeters.at(neighbors[0]) &&
                                   unequal.hostPressurePascals == 3.e14 / grid->cellAreasSquareMeters.at(host) &&
                                   unequal.hostPressurePascals != -unequal.sourcePressurePascals,
                               "One body's opposing loads use each column's own area, independent of other contacts");
    inventory->underthrusts.front().footprintSquareMeters = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures, !planet::thrustProfiles(materials, host),
                               "Reject an invalid local section instead of returning a partial profile list");
    return failures;
}

} // namespace derivean::simulation::test
