#include "SimulationTestSupport.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-interface-sector/fn/InterfaceSector.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-underthrust/fn/UnderthrustSection.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-volume/fn/Partition.hpp"

#include <algorithm>
#include <limits>
#include <numeric>

namespace derivean::simulation::test {
namespace {

constexpr double reference = planet::planetReferenceRadiusMeters;
constexpr double originalThickness = reference / 64.;
constexpr double surface = reference + 75.25;
constexpr double base = reference - originalThickness - 22000.;
constexpr double entrance = reference - 24.75;
// W11, +X panel, last column of the middle row. Side 1 enters from +Y,
// side 2 from the preceding row on +X. These indices are independent of surfaceNeighbors.
constexpr std::uint32_t host = 65;
constexpr std::uint32_t acrossPanel = 357;
constexpr std::uint32_t alongPanel = 54;
constexpr double reach = 128000.;
constexpr auto invalid = std::numeric_limits<double>::quiet_NaN();

world::VolumeAddress upperRoot(const world::WorldGrid& grid) {
    return world::columnAddress(grid, grid.transitionIntervals + 3, host);
}

world::MaterialInventory inventoryWithBend() {
    const auto grid = world::buildWorldGrid(11, planet::referenceRadiiMeters, reference);
    auto inventory = planet::makeInitialInventory(grid, 42).value();
    inventory.surfaceDisplacementsMeters.resize(grid->totalCellCount);
    inventory.basalDisplacementsMeters.resize(grid->totalCellCount);
    inventory.surfaceDisplacementsMeters[host] = surface - reference;
    inventory.basalDisplacementsMeters[host] = -22000.;
    inventory.surfaceDisplacementsMeters[acrossPanel] = entrance - reference;
    inventory.surfaceDisplacementsMeters[alongPanel] = 100.;
    const auto mass = world::materialAt(inventory, upperRoot(*grid)).portions.front().balance.mass;
    const auto edge = [&](unsigned side) {
        return world::interfaceSector(*grid, host, side).value().edgeLengthMeters;
    };
    inventory.underthrusts = {{host, 1, acrossPanel, mass / 30, edge(1) * reach, 1.e13},
                              {host, 2, alongPanel, mass / 512, edge(2) * 35000., 0.}};
    return inventory;
}

// Primitive of (radius / reference)², evaluated directly on well-separated radii.
double primitiveMeters(double radius) {
    return radius * radius * radius / (3. * reference * reference);
}

void checkVolume(int& failures, const world::MaterialInventory& inventory, const world::UnderthrustSection& section) {
    const auto& grid = *inventory.grid;
    const auto& part = inventory.underthrusts.front();
    const double area = grid.cellAreasSquareMeters.at(host);
    const double expected = area * (primitiveMeters(surface) - primitiveMeters(base)) / 30.;
    // Each strip has the same analytic volume per area, even where the radial thickness changes.
    // Allow 16 binary64 roundings at planetary scale for the two inversions and primitives.
    constexpr double tolerance = 16. * reference * std::numeric_limits<double>::epsilon();
    requireSimulationNear(failures, "Entry 100 m below the displaced host", section.entryCoverMeters,
                          primitiveMeters(surface) - primitiveMeters(entrance), tolerance, "m");
    requireSimulationNear(failures, "Area-equivalent reach on side 1", section.reachMeters, reach, tolerance, "m");
    requireSimulationNear(failures, "Stock above base displaced by -22 km", section.equivalentThicknessMeters,
                          expected / part.footprintSquareMeters, tolerance, "m");
    for (const int strips : {1, 64}) {
        double integrated{};
        for (int strip = 0; strip < strips; ++strip) {
            const double distance = reach * (strip + .5) / strips;
            const auto span = world::underthrustSpan(section, distance).value();
            integrated += primitiveMeters(span.topRadiusMeters) - primitiveMeters(span.bottomRadiusMeters);
        }
        requireSimulationNear(failures, strips == 1 ? "One central strip" : "64 equal-area strips",
                              integrated * part.footprintSquareMeters / strips, expected,
                              tolerance * part.footprintSquareMeters, "m³");
    }
    const auto tip = world::underthrustSpan(section, section.reachMeters).value();
    requireSimulationNear(failures, "Top of the bend at 128 km",
                          primitiveMeters(entrance) - primitiveMeters(tip.topRadiusMeters),
                          reach * reach / (2. * originalThickness), tolerance, "m");
    requireSimulationCondition(failures,
                               world::underthrustSpan(section, 0.).value().topRadiusMeters == entrance &&
                                   tip.bottomRadiusMeters < reference - originalThickness &&
                                   tip.bottomRadiusMeters > base,
                               "Both endpoints are included and the tip extends into the displaced root");
}

void checkPoints(int& failures, world::MaterialInventory& inventory, const world::UnderthrustSection& section) {
    const auto& grid = *inventory.grid;
    const auto& first = inventory.underthrusts.front();
    const auto& other = inventory.underthrusts.back();
    const auto ray = [&](const world::Underthrust& part, double fraction) {
        return world::interfaceDirection(grid, host, part.hostSide, part.footprintSquareMeters * fraction).value();
    };
    const auto at = [&](world::Vector3Double direction, double radius) {
        return world::underthrustAtPoint(inventory, world::scaleVector(direction, radius));
    };
    const auto shallow = world::underthrustSection(inventory, other).value();
    const auto middle = world::underthrustSpan(shallow, shallow.reachMeters / 2.).value();
    const double shallowRadius = std::midpoint(middle.topRadiusMeters, middle.bottomRadiusMeters);
    requireSimulationCondition(failures,
                               shallow.entryCoverMeters == 0. && at(ray(other, .5), shallowRadius) == &other &&
                                   at(ray(first, .5), shallowRadius) == nullptr,
                               "Higher source enters at the surface and adjacent sides have distinct ownership");
    const auto tip = world::underthrustSpan(section, section.reachMeters).value();
    const auto tipRay = ray(first, 1.);
    requireSimulationCondition(failures,
                               at(tipRay, std::midpoint(tip.topRadiusMeters, tip.bottomRadiusMeters)) == &first,
                               "A round trip through Cartesian coordinates retains the closed tip");
    requireSimulationCondition(failures,
                               !at(tipRay, tip.topRadiusMeters) && at(tipRay, tip.bottomRadiusMeters) == &first,
                               "The outer stock owns a radial tie even after projection on the tip ray");
    constexpr double fraction = .995;
    const auto direction = ray(first, fraction);
    const auto span = world::underthrustSpan(section, fraction * section.reachMeters).value();
    // A micrometre exceeds Cartesian and angular reconstruction roundoff and is much smaller than a voxel.
    constexpr double offset = 1.e-6;
    const double radius = span.bottomRadiusMeters + offset;
    requireSimulationCondition(failures,
                               at(direction, radius) == &first && !at(direction, span.bottomRadiusMeters - offset) &&
                                   at(direction, span.topRadiusMeters - offset) == &first &&
                                   !at(direction, span.topRadiusMeters + offset),
                               "A deep probe resolves both boundaries from either side at 1 micrometre");
    requireSimulationCondition(failures,
                               !at(ray(first, 1.001), radius) && !at(grid.cellDirections[acrossPanel], radius) &&
                                   !world::underthrustAtPoint(inventory, {}) &&
                                   !world::underthrustAtPoint(inventory, {invalid, 0., radius}),
                               "The source, beyond the tip and invalid directions report no part");

    const auto sample = [&] {
        return world::sampleVolume(grid, inventory.partition, direction, reference - radius).value().address;
    };
    const auto root = upperRoot(grid);
    const auto physical = world::displacedOwner(inventory, sample(), radius);
    bool split = world::splitVolume(grid, inventory.partition, root, world::Division::Horizontal);
    for (unsigned level = 0; level < world::maximumRefinements; ++level) {
        for (const auto division : {world::Division::Depth, world::Division::Horizontal}) {
            split = split && world::splitVolume(grid, inventory.partition, sample(), division);
        }
    }
    const auto leaf = sample();
    requireSimulationCondition(
        failures,
        split && physical == root && world::baseVolume(leaf) != root && leaf.depthLevel == world::maximumRefinements &&
            world::materialAt(inventory, world::childVolume(root, world::Division::Horizontal, 1)).owner == root &&
            world::validUnderthrusts(inventory) && at(direction, radius) == &first &&
            at(ray(other, .5), shallowRadius) == &other,
        "The displaced owner retains both origins across the seam and 24 deep probe subdivisions");
}

void checkRejections(int& failures, const world::MaterialInventory& inventory, world::UnderthrustSection section) {
    auto candidate = inventory;
    const auto& grid = *inventory.grid;
    const auto original = inventory.underthrusts.front();
    auto& part = candidate.underthrusts.front();
    const auto rejects = [&](auto field, auto value) {
        part.*field = value;
        const bool rejected = !world::validUnderthrusts(candidate) && !world::underthrustSection(candidate, part);
        part = original;
        return rejected;
    };
    const auto boundary = world::interfaceSector(grid, host, original.hostSide).value().areaSquareMeters;
    const auto mass = world::materialAt(inventory, upperRoot(grid)).portions.front().balance.mass;
    requireSimulationCondition(failures,
                               rejects(&world::Underthrust::hostCellIndex, grid.totalCellCount) &&
                                   rejects(&world::Underthrust::hostSide, 4u) &&
                                   rejects(&world::Underthrust::sourceCellIndex, alongPanel) &&
                                   rejects(&world::Underthrust::sourceCellIndex, grid.totalCellCount),
                               "Reject unknown cells, radial faces and a source across the wrong side");
    requireSimulationCondition(
        failures,
        rejects(&world::Underthrust::massCounts, 0) && rejects(&world::Underthrust::massCounts, mass + 1) &&
            rejects(&world::Underthrust::massCounts, mass / 15) &&
            rejects(&world::Underthrust::footprintSquareMeters, std::nextafter(boundary, 2. * boundary)) &&
            rejects(&world::Underthrust::footprintSquareMeters, 0.) &&
            rejects(&world::Underthrust::footprintSquareMeters, invalid),
        "Reject empty, excessive or uncontained stocks and invalid footprints");
    requireSimulationCondition(
        failures,
        rejects(&world::Underthrust::normalForceNewtons, -1.) &&
            rejects(&world::Underthrust::normalForceNewtons, invalid) &&
            rejects(&world::Underthrust::normalForceNewtons, std::numeric_limits<double>::infinity()),
        "A normal reaction must be finite and nonnegative");
    part.massCounts = 1;
    const auto thin = world::underthrustSection(candidate, part).value();
    const auto cap = world::underthrustSpan(thin, 0.).value();
    requireSimulationCondition(failures,
                               world::validUnderthrusts(candidate) && thin.equivalentThicknessMeters > 0. &&
                                   cap.topRadiusMeters == cap.bottomRadiusMeters,
                               "One count keeps its claim without inflating a sub-resolution layer");
    part = original;
    std::ranges::reverse(candidate.underthrusts);
    requireSimulationCondition(failures, !world::validUnderthrusts(candidate), "Reject a reversed side index");
    candidate.underthrusts.front() = original;
    requireSimulationCondition(failures, !world::validUnderthrusts(candidate), "Reject duplicate ownership of a side");
    candidate.underthrusts = inventory.underthrusts;
    candidate.basalDisplacementsMeters[host] = 0.;
    requireSimulationCondition(failures, !world::validUnderthrusts(candidate), "The tip cannot cross the current base");
    candidate.basalDisplacementsMeters.pop_back();
    requireSimulationCondition(failures, !world::validUnderthrusts(candidate), "Reject a truncated basal field");
    candidate = inventory;
    candidate.surfaceDisplacementsMeters[acrossPanel] = invalid;
    requireSimulationCondition(failures, !world::validUnderthrusts(candidate), "Reject a nonfinite source height");
    candidate = inventory;
    const auto source = world::columnAddress(grid, grid.transitionIntervals + 3, acrossPanel);
    auto& block = world::writableBlock(candidate, source);
    const auto range = block.ranges.at(source.root[1] * grid.panelWidth + source.root[0]);
    block.portions.at(range.first).composition = 0;
    requireSimulationCondition(failures, !world::validUnderthrusts(candidate), "Reject a different source composition");
    candidate = inventory;
    candidate.blocks[0].clear();
    requireSimulationCondition(failures, !world::validUnderthrusts(candidate), "The host needs its actual stock");
    requireSimulationCondition(failures,
                               !world::underthrustSpan(section, -1.) && !world::underthrustSpan(section, invalid) &&
                                   !world::underthrustSpan(section, std::nextafter(section.reachMeters, 2. * reach)),
                               "A span exists only within the closed distance interval");
    section.radiusMeters = 0.;
    requireSimulationCondition(failures, !world::underthrustSpan(section, 0.), "Reject an invalid curvature radius");
}

} // namespace

int runUnderthrustSectionTests() {
    int failures{};
    world::MaterialInventory empty;
    empty.grid = world::buildWorldGrid(2, std::array{1., 2.}, 1.);
    requireSimulationCondition(failures, world::validUnderthrusts(empty), "A generic empty grid needs no mantle");
    auto inventory = inventoryWithBend();
    const auto section = world::underthrustSection(inventory, inventory.underthrusts.front());
    requireSimulationCondition(failures, section && world::validUnderthrusts(inventory),
                               "Two parts fit in one upper stock");
    if (section) {
        checkVolume(failures, inventory, *section);
        checkPoints(failures, inventory, *section);
        checkRejections(failures, inventory, *section);
    }
    return failures;
}

} // namespace derivean::simulation::test
