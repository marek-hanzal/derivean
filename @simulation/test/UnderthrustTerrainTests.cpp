#include "SimulationTestSupport.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "thrust-probe/fn/DescribeUnderthrusts.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-interface-sector/fn/InterfaceSector.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-underthrust/fn/UnderthrustSection.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-volume/fn/Volume.hpp"

#include <memory>
#include <numeric>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

constexpr double radius = planet::planetReferenceRadiusMeters;
constexpr std::uint32_t host = 27;

constexpr double baseDepth = radius / 64.;
// Sixteen binary64 spacings at planetary radius cover four radial
// boundaries, their inversions and the independent cubic differences.
constexpr double tolerance = 16. * 0x1p-30;

double primitive(double depth) {
    const double radial = radius - depth;
    return radial * radial * radial / (3. * radius * radius);
}

world::TerrainRift opening(world::Vector3Double middle, double transverseMeters) {
    // At the equator of the +X panel, offset the fracture across the station.
    const world::Vector3Double strike{0., 0., 1.};
    const auto offset = world::scaleVector(world::computeCrossProduct(strike, middle), transverseMeters / radius);
    const auto up = world::normalizeVector(world::subtractVectors(middle, offset));
    return {.frame = {world::scaleVector(up, radius), {world::computeCrossProduct(strike, up), strike, up}},
            .halfLengthMeters = 10.,
            .halfMouthMeters = 1.,
            .halfBaseMeters = 3.,
            .overlapMeters = 10.,
            .flankWidthMeters = 20.};
}

void checkStation(int& failures, const planet::PlanetMaterials& materials, world::Vector3Double middle,
                  const world::TerrainColumn& column, double expectedThickness) {
    const auto probe = [&](double depth) {
        nlohmann::json result;
        if (!planet::appendUnderthrusts(result, materials, host, world::scaleVector(middle, radius - depth))) {
            throw std::runtime_error("Unresolved profile across 143/27");
        }
        return result;
    };
    const auto gap = probe(7.5);
    const auto& stations = gap.at("underthrusts").at(0).at("stations");
    const auto& station = stations.at(8);
    const auto& spans = station.at("localSpans");
    requireSimulationCondition(failures,
                               !gap.contains("underthrustAtPoint") && spans.size() == 2 &&
                                   stations.at(1).at("localSpans").size() == 1,
                               "Only the station under the overhang splits into two occupied spans");
    requireSimulationNear(failures, "Outer span ends at the ceiling", spans.at(0).at("bottomDepthMeters"),
                          -column.ceilingHeightMeters, tolerance, "m");
    requireSimulationNear(failures, "Inner span starts at the floor", spans.at(1).at("topDepthMeters"),
                          -column.floorHeightMeters, tolerance, "m");
    double total = 0.;
    for (const auto& span : spans) {
        const double top = span.at("topDepthMeters"), bottom = span.at("bottomDepthMeters");
        total += primitive(top) - primitive(bottom);
        const auto inside = probe(std::midpoint(top, bottom));
        requireSimulationCondition(failures, inside.at("underthrustAtPoint").at("sourceCellIndex") == 143,
                                   "Both spans retain the crossing from 143");
    }
    const double cover = 200. * 200. / (2. * baseDepth);
    requireSimulationNear(failures, "Coarse bend below the initial surface",
                          primitive(0.) - primitive(station.at("topDepthMeters")), cover, tolerance, "m³/m²");
    requireSimulationNear(failures, "Bend below the raised lip",
                          primitive(-column.surfaceHeightMeters) - primitive(spans.at(0).at("topDepthMeters")), cover,
                          tolerance, "m³/m²");
    requireSimulationNear(failures, "Both spans together carry the marked fraction of the root", total,
                          expectedThickness, tolerance, "m³/m²");
}

} // namespace

int runUnderthrustTerrainTests() {
    int failures{};
    const auto grid = world::buildWorldGrid(7, planet::referenceRadiiMeters, radius);
    auto inventory = std::make_shared<world::MaterialInventory>(planet::makeInitialInventory(grid, 42).value());
    const auto root = world::columnAddress(*grid, grid->transitionIntervals + 3, host);
    const auto stock = world::materialAt(*inventory, root).portions.front().balance.mass;
    const auto edge = world::interfaceSector(*grid, host, 1).value().edgeLengthMeters;
    const double area = edge * 400.;
    inventory->underthrusts = {{host, 1, 143, stock / 1000000, area}};
    const auto middle = world::interfaceDirection(*grid, host, 1, area / 2.).value();
    const auto at = [&](double depth) {
        return world::underthrustAtPoint(*inventory, world::scaleVector(middle, radius - depth));
    };
    requireSimulationCondition(failures, at(7.5) == &inventory->underthrusts.front(),
                               "Before opening the rift, station 8 at 7.5 m contains rock from 143");
    const double capacity = primitive(0.) - primitive(baseDepth);
    const double thickness = capacity * grid->cellAreasSquareMeters.at(host) / area / 1000000.;
    const auto moveOpening = [&](double offset) {
        inventory->terrain = world::buildTerrain(*grid, {}, {opening(middle, offset)});
        if (!inventory->terrain) {
            throw std::runtime_error("Rejected test overhang");
        }
    };
    moveOpening(2.);
    const auto column = world::terrainColumn(*inventory->terrain, middle);
    requireSimulationCondition(failures, world::hasTerrainGap(column) && !world::terrainContains(column, -7.5),
                               "The overhang leaves station 8 at 7.5 m in the opening");
    requireSimulationCondition(failures, !at(7.5), "The opening cannot carry the origin from 143");
    checkStation(failures, {.inventory = inventory}, middle, column, thickness);
    requireSimulationCondition(failures, at(-1.) && at(thickness + 2.) && !at(thickness + 4.),
                               "Origin follows the raised roof and the lowered bottom without filling the gap");

    // A micrometre exceeds Cartesian projection roundoff at this radius.
    constexpr double offset = 1.e-6;
    const double ceiling = -column.ceilingHeightMeters, floor = -column.floorHeightMeters;
    requireSimulationCondition(
        failures, at(ceiling - offset) && !at(ceiling + offset) && !at(floor - offset) && at(floor + offset),
        "Origin stops at the ceiling and resumes at the floor to within one micrometre");

    for (double depth : {ceiling, floor}) {
        // Scaling to a position can round across the face. Both queries
        // must agree on rock at the same representable Cartesian point.
        const auto point = world::scaleVector(middle, radius - depth);
        const auto local = world::terrainColumn(*inventory->terrain, world::normalizeVector(point));
        const bool solid = world::terrainContains(local, world::computeVectorLength(point) - radius);
        requireSimulationCondition(failures, (at(depth) != nullptr) == solid,
                                   "At a gap face only the terrain decides point occupancy");
    }

    // A one-metre marked interval can lie entirely in the roof or
    // entirely below it. Only the latter skips the five-metre opening.
    auto thin = world::underthrustSection(*inventory, inventory->underthrusts.front()).value();
    thin.equivalentThicknessMeters = 1.;
    for (double cover : {2., 8.}) {
        thin.entryCoverMeters = cover;
        const auto local = world::underthrustColumn(thin, 0., column).value();
        const double top = radius - local.outer.topRadiusMeters;
        const double bottom = radius - local.outer.bottomRadiusMeters;
        const double skipped = cover == 2. ? 0. : primitive(ceiling) - primitive(floor);
        requireSimulationCondition(failures, !local.inner && (cover == 2. ? bottom < ceiling : top > floor),
                                   "A single marked interval remains within its rock layer");
        requireSimulationNear(failures, "Cover counts only the intervening rock",
                              primitive(-column.surfaceHeightMeters) - primitive(top) - skipped, cover, tolerance,
                              "m³/m²");
    }

    moveOpening(0.);
    requireSimulationCondition(failures, !at(7.5) && at(11.), "No origin in the open mouth above the new surface");
    // A ten-metre opening leaves 0.1 m of available cover at the base,
    // less than the 0.201 m bend at station 8. Keep the entire marked volume.
    constexpr double displacedDepth = baseDepth + 420.;
    inventory->basalDisplacementsMeters.resize(grid->totalCellCount);
    inventory->basalDisplacementsMeters[host] = baseDepth - displacedDepth;
    const double displacedCapacity = primitive(0.) - primitive(displacedDepth);
    auto& part = inventory->underthrusts.front();
    const auto claim = [&](double slack) {
        const double fraction = (1. - slack / displacedCapacity) * area / grid->cellAreasSquareMeters.at(host);
        part.massCounts = static_cast<world::QuantityCount>(static_cast<double>(stock) * fraction);
    };
    claim(10.1);
    const auto bed = world::terrainColumn(*inventory->terrain, middle);
    const auto section = world::underthrustSection(*inventory, part).value();
    const auto seated = world::underthrustColumn(section, 200., bed).value().outer;
    requireSimulationNear(failures, "Lower cap sits at the moving base", radius - seated.bottomRadiusMeters,
                          displacedDepth, tolerance, "m");
    requireSimulationNear(failures, "Contact with the base preserves the entire marked volume",
                          primitive(radius - seated.topRadiusMeters) - primitive(radius - seated.bottomRadiusMeters),
                          displacedCapacity - 10.1, tolerance, "m³/m²");
    requireSimulationCondition(failures,
                               at(displacedDepth - offset) && at(displacedDepth) && !at(displacedDepth + offset),
                               "The marked host stops at the lower stock");
    claim(9.9);
    requireSimulationCondition(failures, !world::validUnderthrusts(*inventory) && !at(20.),
                               "Reject a mark thicker than the remaining rock under the opening");
    inventory->terrain.reset();
    requireSimulationCondition(failures, world::validUnderthrusts(*inventory),
                               "The same mass and bend fit in the unbroken host");
    return failures;
}

} // namespace derivean::simulation::test
