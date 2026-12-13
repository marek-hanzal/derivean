#include "SimulationTestSupport.hpp"
#include "thermal-contact/fn/ThermalContacts.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <map>
#include <numbers>
#include <set>
#include <utility>

namespace derivean::simulation::test {
namespace {

// Four deliberately unequal shells in metres. The grid contains both polar seams and reversed edges.
constexpr std::array radii{4., 7., 10.5, 11.5, 12., 15.};
constexpr std::array centerRadii{5.5, 8.75, 11., 11.75};

void checkSingleCellPanels(int& failures) {
    const auto grid = world::buildWorldGrid(1, radii, 12.);
    const auto contacts = planet::thermalContacts(*grid);
    requireSimulationCondition(failures, contacts && contacts->size() == 66,
                               "Six columns have 48 lateral and 18 radial silicate contacts");
    if (!contacts) {
        return;
    }
    // One panel spans 4 pi / 6 steradians. Its edge joins two unit cube corners
    // with dot product 1/3. Adjacent axes at equal radius subtend a right angle.
    for (const auto& face : *contacts) {
        const auto layer = face.first / 6;
        if (face.first >= face.second || face.second >= 24) {
            requireSimulationCondition(failures, false, "Single cell panels reference only the 24 silicate volumes");
            return;
        }
        const auto outer = radii[layer + 1];
        const double expected = face.second / 6 == layer ? std::acos(1. / 3.) * (outer - radii[layer]) / std::sqrt(2.)
                                                         : (2. * std::numbers::pi / 3.) * outer * outer /
                                                               (centerRadii[layer + 1] - centerRadii[layer]);
        // Roundoff of normalization, angle evaluation and four solid angle contributions.
        const auto inputs = std::format("Single cell panels, face {} to {}", face.first, face.second);
        requireSimulationNear(failures, inputs.c_str(), face.areaOverDistanceMeters, expected, 2.e-14 * expected, "m");
    }
}

bool shareEdge(const world::WorldGrid& grid, std::size_t first, std::size_t second) {
    // Identify seams from Cartesian endpoints independently of panel permutations.
    const auto& corners = grid.cellPolygonCornerDirections[second];
    const auto shared = std::ranges::count_if(grid.cellPolygonCornerDirections[first], [&](const auto& start) {
        return std::ranges::any_of(corners, [&](const auto& end) {
            return world::computeVectorLength(world::subtractVectors(start, end)) < 1.e-14;
        });
    });
    return shared == 2;
}

void checkWorldFaces(int& failures) {
    constexpr unsigned width = 3;
    constexpr auto columns = world::surfaceCellCount(width);
    const auto grid = world::buildWorldGrid(width, radii, 12.);
    const auto contacts = planet::thermalContacts(*grid);
    requireSimulationCondition(failures, contacts && contacts->size() == 11 * columns,
                               "3 by 3 panels have 432 lateral and 162 radial silicate contacts");
    if (!contacts) {
        return;
    }
    const auto address = [&](std::size_t index) {
        return world::columnAddress(*grid, grid->transitionIntervals + index / columns, index % columns);
    };
    const auto center = [&](std::size_t index) {
        return world::scaleVector(grid->cellDirections[index % columns], centerRadii[index / columns]);
    };
    std::set<std::pair<std::size_t, std::size_t>> seen;
    std::map<std::pair<unsigned, unsigned>, unsigned> seamCounts;
    std::array<double, 3> sphereAreas{};
    for (const auto& contact : *contacts) {
        const auto [first, second, factor] = contact;
        const auto inputs = std::format("3 by 3 panels, face {} to {}", first, second);
        if (first >= second || second >= columns * centerRadii.size() || !seen.emplace(first, second).second) {
            requireSimulationCondition(failures, false, (inputs + " invalid or repeated silicate pair").c_str());
            return;
        }
        const auto source = address(first);
        const auto target = address(second);
        const auto faces = world::faceParts(*grid, {}, source);
        const auto matching = std::ranges::find(faces, target, &world::FacePart::neighbor);
        if (matching == faces.end()) {
            requireSimulationCondition(failures, false, (inputs + " absent from world faces").c_str());
            return;
        }
        if (source.block != target.block) {
            ++seamCounts[{source.block, target.block}];
            if (!shareEdge(*grid, first % columns, second % columns)) {
                requireSimulationCondition(failures, false, (inputs + " mismatched seam endpoints").c_str());
                return;
            }
        }
        const double distance = world::computeVectorLength(world::subtractVectors(center(first), center(second)));
        const double area = factor * distance;
        // The independent @world face quadrature uses the 2e-13 relative closure
        // budget in docs/architecture.md, including the sum over a complete sphere.
        requireSimulationNear(failures, inputs.c_str(), area, matching->areaSquareMeters,
                              2.e-13 * matching->areaSquareMeters, "m^2");
        if (first / columns != second / columns) {
            sphereAreas[first / columns] += area;
        }
    }
    const bool completeSeams = std::ranges::all_of(seamCounts, [](const auto& seam) {
        return seam.second == width * centerRadii.size();
    });
    requireSimulationCondition(failures, seamCounts.size() == 12 && completeSeams,
                               "All twelve panel seams span three edges in each of four shells");
    for (std::size_t index = 0; index < sphereAreas.size(); ++index) {
        const double radius = radii[index + 1];
        const double expected = 4. * std::numbers::pi * radius * radius;
        const auto inputs = std::format("Internal sphere at {} m", radius);
        requireSimulationNear(failures, inputs.c_str(), sphereAreas[index], expected, 2.e-13 * expected, "m^2");
    }
}

void checkInvalidGeometry(int& failures) {
    const auto grid = world::buildWorldGrid(2, radii, 12.);
    auto invalid = *grid;
    invalid.sphericalRadiiMeters[2] = 7.;
    requireSimulationCondition(failures, !planet::thermalContacts(invalid), "Reject a zero thickness silicate layer");
    invalid = *grid;
    invalid.planetRadiusMeters = 15.;
    requireSimulationCondition(failures, !planet::thermalContacts(invalid), "Reject missing exterior interval");
    invalid = *grid;
    invalid.cellPolygonCornerDirections.pop_back();
    requireSimulationCondition(failures, !planet::thermalContacts(invalid), "Reject incomplete panel corners");
    invalid = *grid;
    invalid.cellDirections[1] = invalid.cellDirections[0];
    requireSimulationCondition(failures, !planet::thermalContacts(invalid), "Reject coincident adjacent centers");
    invalid = *grid;
    invalid.cellAreasSquareMeters[0] = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures, !planet::thermalContacts(invalid), "Reject non-finite solid angle");
}

} // namespace

int runThermalContactTests() {
    int failures = 0;
    checkSingleCellPanels(failures);
    checkWorldFaces(failures);
    checkInvalidGeometry(failures);
    return failures;
}

} // namespace derivean::simulation::test
