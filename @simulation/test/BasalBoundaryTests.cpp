#include "SimulationTestSupport.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-strata/fn/Strata.hpp"
#include "world-volume/fn/Volume.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

#include <chrono>

namespace derivean::simulation::test {
namespace {
using namespace world;
using planet::referenceRadiiMeters;
constexpr double base = referenceRadiiMeters[3];
constexpr double surface = planet::planetReferenceRadiusMeters;
constexpr double edge = .125;

MaterialInventory makeColumns(unsigned width) {
    auto grid = buildWorldGrid(width, referenceRadiiMeters, surface);
    auto inventory = makeInventory(grid, {{{"rock", 1}, "solid"}}, {{{{"silicate", 1.}}}}, {"start"}).value();
    inventory.basalDisplacementsMeters.resize(grid->totalCellCount);
    return inventory;
}

VolumeAddress fillLayer(MaterialInventory& inventory, unsigned column, unsigned layer) {
    const auto root = columnAddress(*inventory.grid, inventory.grid->transitionIntervals + layer, column);
    const MaterialContribution material{{"rock", 1}, {makeBalance(1., layer).value(), 0, 0, root}};
    if (!assignMaterial(inventory, root, std::array{material})) {
        throw std::runtime_error("Cannot fill test layer");
    }
    return root;
}

void checkBasalMotion(int& failures) {
    auto inventory = makeColumns(3);
    const auto& grid = *inventory.grid;
    const auto column = locateSurfaceCell(grid, {1., 0., 0.});
    const auto lower = fillLayer(inventory, column, 2);
    const auto upper = fillLayer(inventory, column, 3);
    for (double shift : {-.5, .5}) {
        inventory.basalDisplacementsMeters[column] = shift;
        const double cut = base + shift;
        requireSimulationCondition(failures,
                                   sphericalBounds(inventory, lower).upper[2] == cut &&
                                       sphericalBounds(inventory, upper).lower[2] == cut &&
                                       sphericalBounds(inventory, upper).upper[2] == surface &&
                                       displacedOwner(inventory, lower, cut) == upper &&
                                       specificInternalEnergyAtPoint(inventory, {cut - .01, 0., 0.}) == 2. &&
                                       specificInternalEnergyAtPoint(inventory, {cut, 0., 0.}) == 3.,
                                   "The shifted base alone moves its half-open radial cut");
        const auto cube = probeCube(grid, {1., 0., 0.}, surface - cut);
        const auto sample = sampleMaterial(inventory, {}, cube);
        requireSimulationCondition(failures, sample && sample->shares.size() == 2 && sample->contacts.size() == 1,
                                   "A voxel away from the reference cut straddles the moving base");
        const auto swept = sampleMaterial(inventory, {}, probeCube(grid, {1., 0., 0.}, surface - base));
        requireSimulationCondition(failures,
                                   swept && swept->geometry.parts.size() == 2 && swept->shares.size() == 1 &&
                                       swept->shares.front().region.owners ==
                                           std::vector{PortionAddress{shift > 0. ? lower : upper, 0}} &&
                                       swept->contacts.empty(),
                                   "One stock occupies both parts of a voxel swept past the reference cut");
    }
}

// Independently integrate the change in area along a ray using the original surface area.
double sweptVolume(double area, double radius, double shift) {
    return area * shift * (radius * radius + shift * (radius + shift / 3.)) / (surface * surface);
}

void checkVolumes(int& failures, MaterialInventory& inventory, unsigned column, double basal, double height) {
    const auto& grid = *inventory.grid;
    const auto lower = fillLayer(inventory, column, 2);
    const auto upper = fillLayer(inventory, column, 3);
    const auto exterior = columnAddress(grid, grid.transitionIntervals + 4, column);
    const double area = grid.cellAreasSquareMeters.at(column);
    const double lowerChange = sweptVolume(area, base, basal);
    const double outward = sweptVolume(area, surface, height);
    inventory.basalDisplacementsMeters[column] = basal;
    inventory.surfaceDisplacementsMeters[column] = height;
    requireSimulationCondition(failures,
                               validSurfaceDisplacements(inventory) &&
                                   radialDisplacementMeters(inventory, lower, false) == 0. &&
                                   radialDisplacementMeters(inventory, lower, true) == basal &&
                                   radialDisplacementMeters(inventory, upper, false) == basal &&
                                   radialDisplacementMeters(inventory, upper, true) == height &&
                                   radialDisplacementMeters(inventory, exterior, false) == height,
                               "Both owners use one common basal and surface radius with a stationary deep face");
    // Two factored integrals and a subtraction in binary64, allowing cancellation at the top.
    const double tolerance = 16. * std::numeric_limits<double>::epsilon() * (std::abs(lowerChange) + std::abs(outward));
    requireSimulationNear(failures, "Basal stock", surfaceVolumeChangeCubicMeters(inventory, lower), lowerChange,
                          tolerance, "m^3");
    requireSimulationNear(failures, "Upper stock", surfaceVolumeChangeCubicMeters(inventory, upper),
                          outward - lowerChange, tolerance, "m^3");
    requireSimulationNear(failures, "Exterior", surfaceVolumeChangeCubicMeters(inventory, exterior), -outward,
                          tolerance, "m^3");
    for (const auto& root : {lower, upper}) {
        const auto bounds = sphericalBounds(inventory, root);
        const double inner = bounds.lower[2], outer = bounds.upper[2];
        const double expected = area * (outer * outer * outer - inner * inner * inner) / (3. * surface * surface);
        // Subtracting the test's rounded cubes can lose up to a few ulps of a full sector.
        requireSimulationNear(failures, "Occupied sector", portionSupportCubicMeters(inventory, {root, 0}), expected,
                              4. * std::numeric_limits<double>::epsilon() * area * surface, "m^3");
    }
}

void checkSeam(int& failures, unsigned width, double sign) {
    auto inventory = makeColumns(width);
    const auto& grid = *inventory.grid;
    inventory.surfaceDisplacementsMeters.resize(grid.totalCellCount);
    const auto up = panelDirection(0, width, std::floor(width * .5) + .5, width);
    const auto across = normalizeVector({-1., 1., 0.});
    const MetricCube cube{scaleVector(up, base), {across, computeCrossProduct(up, across), up}, edge};
    const auto first = locateSurfaceCell(grid, subtractVectors(cube.centerMeters, across));
    const auto second = locateSurfaceCell(grid, addVectors(cube.centerMeters, across));
    const double left = sign * .0125, right = -sign * .025;
    checkVolumes(failures, inventory, first, left, .75);
    checkVolumes(failures, inventory, second, right, -.25);
    for (auto column : {first, second}) {
        const auto direction = grid.cellDirections[column];
        const auto point = scaleVector(direction, base);
        const auto expected = inventory.basalDisplacementsMeters[column] > 0. ? 2. : 3.;
        requireSimulationCondition(failures, specificInternalEnergyAtPoint(inventory, point) == expected,
                                   "The two sides of the panel seam select different stocks at equal depth");
    }
    const auto sample = sampleMaterial(inventory, {}, cube);
    requireSimulationCondition(failures,
                               first / (width * width) != second / (width * width) && sample &&
                                   sample->shares.size() == 4 && sample->contacts.size() == 5,
                               "Two radial contacts and three planar contacts across a panel seam");
    if (!sample) {
        return;
    }
    // The local tangent approximation is within 1 nm of the sphere over the entire probe.
    // Allow four more nm for rounding the planet-fixed centre and the displaced radii.
    constexpr double distanceTolerance = 5.e-9;
    double total = 0., step = 0.;
    for (const auto& share : sample->shares) {
        const auto root = std::get<VolumeAddress>(share.region.owners.at(0).owner);
        const double shift = root.block == first / (width * width) ? left : right;
        const double height = edge * .5 + (root.root[2] == grid.transitionIntervals + 2 ? shift : -shift);
        requireSimulationNear(failures, "Seam share", share.volumeCubicMeters, .5 * edge * edge * height,
                              edge * edge * distanceTolerance, "m^3");
        total += share.volumeCubicMeters;
    }
    for (const auto& contact : sample->contacts) {
        const auto owner = [&](std::size_t share) {
            return std::get<VolumeAddress>(sample->shares.at(share).region.owners.at(0).owner);
        };
        const auto from = owner(contact.first), to = owner(contact.second);
        if (from.block != to.block && from.root[2] != to.root[2]) {
            step += std::abs(computeDotProduct(contact.areaVectorSquareMeters, across));
        }
    }
    requireSimulationNear(failures, "Planar step between different layers", step, edge * std::abs(left - right),
                          edge * distanceTolerance, "m^2");
    requireSimulationNear(failures, "Voxel closure", total, edge * edge * edge, 1.e-9 * edge * edge * edge, "m^3");
}

void checkIndependentFaces(int& failures) {
    auto inventory = makeColumns(3);
    const auto& grid = *inventory.grid;
    const auto column = locateSurfaceCell(grid, {1., 0., 0.});
    const double thickness = surface - base;
    inventory.surfaceDisplacementsMeters.resize(grid.totalCellCount);
    checkVolumes(failures, inventory, column, 0., -.75 * thickness);
    const auto lower = columnAddress(grid, grid.transitionIntervals + 2, column);
    const double radius = surface - .75 * thickness;
    requireSimulationCondition(failures,
                               specificInternalEnergyAtPoint(inventory, {radius - .01, 0., 0.}) == 3. &&
                                   !specificInternalEnergyAtPoint(inventory, {radius, 0., 0.}) &&
                                   surfaceVolumeChangeCubicMeters(inventory, lower) == 0.,
                               "An allocated zero basal field pins the base even under a large surface shift");
    inventory.basalDisplacementsMeters.clear();
    requireSimulationCondition(failures,
                               validSurfaceDisplacements(inventory) &&
                                   radialDisplacementMeters(inventory, lower, true) == -.25 * thickness &&
                                   specificInternalEnergyAtPoint(inventory, {base - 1., 0., 0.}) == 3.,
                               "Without a basal field the original shared contraction moves the base");
}

void checkArchive(int& failures) {
    auto inventory = makeColumns(3);
    const auto& grid = *inventory.grid;
    const auto column = locateSurfaceCell(grid, {1., 0., 0.});
    inventory.surfaceDisplacementsMeters.resize(grid.totalCellCount);
    checkVolumes(failures, inventory, column, -.5, .25);
    const auto cube = probeCube(grid, {1., 0., 0.}, surface - base + .5);
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto directory = std::filesystem::current_path().filename() == "@simulation" ? "../.out" : ".out";
    const auto path = std::filesystem::path(directory) / ("basal-" + std::to_string(stamp));
    saveInventory(path, inventory);
    const auto invalid = [&](double basal, double height) {
        inventory.basalDisplacementsMeters[column] = basal;
        inventory.surfaceDisplacementsMeters[column] = height;
        bool rejected = false;
        try {
            saveInventory(path, inventory);
        } catch (const std::runtime_error&) {
            rejected = true;
        }
        requireSimulationCondition(failures,
                                   rejected && !validSurfaceDisplacements(inventory) &&
                                       !sampleMaterial(inventory, {}, cube) &&
                                       !specificInternalEnergyAtPoint(inventory, cube.centerMeters),
                                   "Invalid displacements cannot answer a query or replace the published generation");
    };
    invalid(referenceRadiiMeters[2] - base, 0.);
    invalid(std::nextafter(surface - base, 0.), 0.);
    invalid(surface - base, 0.);
    invalid(.125, base - surface);
    invalid(0., grid.outerRadiusMeters - surface);
    invalid(std::numeric_limits<double>::quiet_NaN(), 0.);
    invalid(0., std::numeric_limits<double>::infinity());
    inventory.basalDisplacementsMeters.pop_back();
    invalid(0., 0.);
    const auto restored = loadInventory(path, inventory.definitions, 1).first;
    const auto sample = sampleMaterial(restored, {}, cube);
    requireSimulationCondition(
        failures,
        restored.basalDisplacementsMeters.at(column) == -.5 && restored.surfaceDisplacementsMeters.at(column) == .25 &&
            sample && sample->contacts.size() == 1 && specificInternalEnergyAtPoint(restored, cube.centerMeters) == 3.,
        "A one-plane archive recovers both independent cuts and the contact");
    std::filesystem::remove(path);
}
} // namespace

int runBasalBoundaryTests() {
    int failures = 0;
    checkBasalMotion(failures);
    checkSeam(failures, 3, 1.);
    checkSeam(failures, 6, -1.);
    checkIndependentFaces(failures);
    checkArchive(failures);
    auto inventory = makeColumns(3);
    inventory.grid = buildWorldGrid(3, std::array{base, surface, surface + 1.}, surface);
    requireSimulationCondition(failures, !validSurfaceDisplacements(inventory), "The innermost face must stay fixed");
    inventory.grid = buildWorldGrid(3, std::array{base - 1., base, surface, surface + 1., surface + 2.}, surface);
    inventory.surfaceDisplacementsMeters.resize(inventory.grid->totalCellCount, 1.);
    requireSimulationCondition(failures, !validSurfaceDisplacements(inventory),
                               "Reject contact with the next exterior face");
    return failures;
}
} // namespace derivean::simulation::test
