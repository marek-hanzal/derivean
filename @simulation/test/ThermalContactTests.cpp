#include "SimulationTestSupport.hpp"
#include "thermal-contact/fn/ThermalContacts.hpp"
#include "thermal-evolution/fn/HeatInterval.hpp"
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
#include <numeric>
#include <set>
#include <utility>

namespace derivean::simulation::test {
namespace {

// Four deliberately unequal shells in metres. The grid contains both polar seams and reversed edges.
constexpr std::array radii{4., 7., 10.5, 11.5, 12., 15.};
constexpr std::array centerRadii{5.5, 8.75, 11., 11.75};

void checkSingleCellPanels(int& failures) {
    const auto grid = world::buildWorldGrid(1, radii, 12.);
    const auto contacts = planet::thermalContacts(*grid).value_or(std::vector<planet::ThermalContact>{});
    requireSimulationCondition(failures, contacts.size() == 66,
                               "Six columns have 48 lateral and 18 radial silicate contacts");
    // One panel spans 4 pi / 6 steradians. Its edge joins two unit cube corners
    // with dot product 1/3. Adjacent axes at equal radius subtend a right angle.
    for (const auto& face : contacts) {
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
    for (const auto& [first, second, firstSupport, secondSupport, factor, firstFraction, secondFraction] : *contacts) {
        const auto inputs = std::format("3 by 3 panels, face {} to {}", first, second);
        if (first >= second || second >= columns * centerRadii.size() || !seen.emplace(first, second).second ||
            firstSupport / columns != first / columns || secondSupport / columns != second / columns) {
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
        const auto sample = [&](std::size_t cell, std::size_t support, double fraction) {
            return world::addVectors(
                center(cell), world::scaleVector(world::subtractVectors(center(support), center(cell)), fraction));
        };
        const auto displacement = world::subtractVectors(sample(second, secondSupport, secondFraction),
                                                         sample(first, firstSupport, firstFraction));
        const auto vector = world::scaleVector(displacement, factor);
        const double area = world::computeVectorLength(vector);
        // The independent @world face quadrature uses the 2e-13 relative closure
        // budget in docs/architecture.md, including the sum over a complete sphere.
        requireSimulationNear(failures, inputs.c_str(), area, matching->areaSquareMeters,
                              2.e-13 * matching->areaSquareMeters, "m^2");
        if (first / columns != second / columns) {
            sphereAreas[first / columns] += area;
        } else {
            // A lateral wall is planar. All three Cartesian linear fields
            // must recover the matching component of its oriented area.
            const auto error = world::subtractVectors(vector, matching->outwardAreaVectorSquareMeters);
            requireSimulationNear(failures, inputs.c_str(), world::computeVectorLength(error), 0.,
                                  2.e-13 * matching->areaSquareMeters, "m^2");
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

constexpr std::array shell{4., 7., 8.};
constexpr double conductivity = 4.;
constexpr double capacity = planet::silicateHeatCapacityJoulesPerKilogramKelvin;

planet::SilicateColumnState solidShell(std::size_t count) {
    return {.massCounts = std::vector<world::QuantityCount>(count, world::makeBalance(1., 0.)->mass),
            .massKilograms = std::vector<double>(count, 1.),
            .energyCounts = std::vector<world::QuantityCount>(count),
            .temperatureKelvin = std::vector<double>(count),
            .meltMassFraction = std::vector<double>(count),
            .meltingIntervals = {planet::silicateMeltingInterval(0.).value()},
            .conductivityWattsPerMeterKelvin = conductivity};
}

void checkSphericalDiffusion(int& failures) {
    const auto grid = world::buildWorldGrid(world::planetPanelWidth, shell, shell[1]);
    const auto contacts = planet::thermalContacts(*grid);
    auto columns = solidShell(grid->totalCellCount);
    std::vector<double> field(grid->totalCellCount);
    constexpr double seconds = 2., amplitudeKelvin = 100.;
    auto& energy = columns.energyCounts;
    for (unsigned cell = 0; cell < grid->totalCellCount; ++cell) {
        const double sine = grid->cellDirections[cell].coordinateY;
        field[cell] = sine * sine;
        energy[cell] = world::makeBalance(1., capacity * (300. + amplitudeKelvin * field[cell])).value().internalEnergy;
    }
    const auto initial = energy;
    if (!contacts || !planet::diffuse(columns, *contacts, seconds)) {
        requireSimulationCondition(failures, false, "Cannot diffuse a 300 to 400 K spherical shell");
        return;
    }
    double squared = 0., maximum = 0.;
    unsigned reversed = 0;
    world::QuantityCount balance{};
    for (unsigned cell = 0; cell < grid->totalCellCount; ++cell) {
        // On the unit sphere d/ds [(1-s²) d/ds s²] = 2 - 6s² for s = sin(latitude).
        // Integrate over radius. The spherical area factor cancels the inverse radius squared.
        const double expected = 2. - 6. * field[cell];
        const auto change = energy[cell] - initial[cell];
        balance += change;
        const double solidAngle = grid->cellAreasSquareMeters[cell] / (shell[1] * shell[1]);
        const double scale = conductivity * amplitudeKelvin * seconds * (shell[1] - shell[0]) * solidAngle;
        const double actual = world::internalEnergyJoules({.internalEnergy = change}) / scale;
        const double error = actual - expected;
        reversed += expected * actual <= 0.;
        squared += error * error;
        maximum = std::max(maximum, std::abs(error));
    }
    requireSimulationCondition(failures, balance == 0, "Closed shell conserves every heat count");
    // Allow 0.1% of the peak curvature (4) overall and 2% at any corner.
    const double rootMeanSquare = std::sqrt(squared / grid->totalCellCount);
    requireSimulationNear(failures, "sin²(latitude) incorrect signs", reversed, 0., 0.5, "cells");
    requireSimulationNear(failures, "sin²(latitude) root mean square error", rootMeanSquare, 0., .004, "normalized");
    requireSimulationNear(failures, "sin²(latitude) maximum error", maximum, 0., .08, "normalized");
}

void checkMonotonicity(int& failures) {
    const auto grid = world::buildWorldGrid(4, shell, shell[1]);
    const auto contacts = planet::thermalContacts(*grid).value();
    auto columns = solidShell(grid->totalCellCount);
    const auto cold = world::makeBalance(1., capacity * 300.).value().internalEnergy;
    const auto hot = world::makeBalance(1., capacity * 400.).value().internalEnergy;
    // Excite each column of the linear update, including all seams, at
    // the explicit stability limit. Four rounded transfers cost at most two counts.
    std::vector<double> losses(grid->totalCellCount);
    for (const auto& face : contacts) {
        losses[face.first] += face.areaOverDistanceMeters * (1. - face.firstFraction);
        losses[face.second] += face.areaOverDistanceMeters * (1. - face.secondFraction);
    }
    const double seconds = capacity / (conductivity * std::ranges::max(losses));
    auto& energy = columns.energyCounts;
    for (unsigned cell = 0; cell < grid->totalCellCount; ++cell) {
        std::ranges::fill(energy, cold);
        energy[cell] = hot;
        const bool passed =
            planet::diffuse(columns, contacts, seconds) && std::ranges::min(energy) >= cold - 2 &&
            std::ranges::max(energy) <= hot + 2 &&
            std::accumulate(energy.begin(), energy.end(), world::QuantityCount{}) == cold * (energy.size() - 1) + hot;
        requireSimulationCondition(failures, passed,
                                   std::format("Bounded conservative pulse at cell {}", cell).c_str());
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
    checkSphericalDiffusion(failures);
    checkMonotonicity(failures);
    return failures;
}

} // namespace derivean::simulation::test
