#include "MaterialTransferChecks.hpp"
#include "SettledProfileChecks.hpp"
#include "SimulationTestSupport.hpp"
#include "formation/fn/BuildPreImpactState.hpp"
#include "magma/fn/LocalSilicate.hpp"
#include "magma/fn/ReferenceSilicate.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/AssemblePlanet.hpp"
#include "planet/fn/SolvePlanetInterior.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace derivean::simulation::test {

namespace {

void checkReferenceSilicate(int& failures, double specificEnthalpy, double expectedTemperature, double expectedMelt) {
    constexpr double massKilograms = 5.0;
    const auto cell = magma::evaluateReferenceSilicate(massKilograms, specificEnthalpy * massKilograms);
    requireSimulationCondition(failures, cell.has_value(), "Finite mass and reference enthalpy");
    if (cell) {
        requireSimulationNear(failures, "Temperature from enthalpy", cell->potentialTemperatureKelvin,
                              expectedTemperature, 1.0e-9, "K");
        requireSimulationNear(failures, "Equilibrium melt fraction", cell->meltFraction, expectedMelt, 1.0e-12, "1");
    }
}

void checkPressureMelting(int& failures) {
    // At 2.7 and 22.5 GPa the shallower fit includes the endpoint.
    const auto shallow = magma::meltingInterval(2.7e9);
    const auto middle = magma::meltingInterval(2.7e9 + 1);
    const auto transition = magma::meltingInterval(22.5e9);
    const auto deep = magma::meltingInterval(22.5e9 + 1);
    const auto base = magma::meltingInterval(140e9);
    if (!shallow || !middle || !transition || !deep || !base) {
        requireSimulationCondition(failures, false, "Peridotite pressure domain");
        return;
    }
    requireSimulationNear(failures, "Shallow solidus", shallow->solidusKelvin, 1709.59814, 1e-6, "K");
    requireSimulationNear(failures, "Herzberg solidus", middle->solidusKelvin, 1731.128192, 1e-6, "K");
    requireSimulationNear(failures, "Upper liquidus", transition->liquidusKelvin, 2624.7645, 1e-6, "K");
    requireSimulationNear(failures, "Lower liquidus", deep->liquidusKelvin, 2853.11575, 1e-6, "K");
    requireSimulationNear(failures, "Deep solidus", base->solidusKelvin, 4186.822, 1e-6, "K");
    requireSimulationCondition(failures, !magma::meltingInterval(-1) && !magma::meltingInterval(140e9 + 1),
                               "Reject extrapolation beyond peridotite pressure data");
    // Freezing half of the liquid releases 200 kJ/kg, raising temperature by 200 K.
    const auto partial = magma::equilibrateSilicate({1800, 2200}, 1800, 1.0);
    requireSimulationNear(failures, "Local phase", partial.meltFraction, 0.5, 1e-12, "1");
    requireSimulationNear(failures, "Latent heat", partial.temperatureKelvin, 2000, 1e-9, "K");
    requireSimulationCondition(failures,
                               magma::equilibrateSilicate(*base, 3000, 1).meltFraction == 0 &&
                                   magma::equilibrateSilicate(*base, 6000, 0).meltFraction == 1,
                               "Local phase limits");
}

void checkHorizontalSplit(int& failures, const planet::PlanetInterior& solution, const planet::PlanetAssembly& coarse) {
    const auto fine = planet::assemblePlanet(solution, 2 * coarse.grid->panelWidth);
    if (!fine || coarse.grid->sphericalRadiiMeters != fine->grid->sphericalRadiiMeters) {
        requireSimulationCondition(failures, false, "Horizontal refinement preserves every radial interval");
        return;
    }
    checkSettledProfile(failures, *fine);
    const auto count = coarse.grid->totalCellCount;
    std::vector<std::vector<std::size_t>> children(count);
    for (std::size_t cell = 0; cell < fine->grid->totalCellCount; ++cell) {
        const auto parent = world::locateSurfaceCell(*coarse.grid, fine->grid->cellDirections[cell]);
        if (parent >= count) {
            requireSimulationCondition(failures, false, "Every child lies on the parent grid");
            return;
        }
        children[parent].push_back(cell);
    }
    const auto portionAt = [](const planet::PlanetAssembly& assembly, std::size_t depth, std::uint32_t cell) {
        const auto radial = assembly.materials->magmaOcean.layers[depth].radialIndex;
        const auto address = world::columnAddress(*assembly.grid, radial, cell);
        return world::materialAt(*assembly.materials->inventory, address).portions.front();
    };
    double areaError = 0.0;
    double massError = 0.0;
    double heatError = 0.0;
    for (std::size_t parent = 0; parent < count; ++parent) {
        if (children[parent].size() != 4) {
            requireSimulationCondition(failures, false, "Four children cover a parent column");
            return;
        }
        double area = 0.0;
        for (auto child : children[parent]) {
            area += fine->grid->cellAreasSquareMeters[child];
        }
        areaError = std::max(areaError, std::abs(area / coarse.grid->cellAreasSquareMeters[parent] - 1.0));
        for (std::size_t depth = 0; depth < coarse.materials->magmaOcean.layers.size(); ++depth) {
            const auto& original = portionAt(coarse, depth, parent);
            const double originalMass = world::massKilograms(original.balance);
            double mass = 0.0;
            double heat = 0.0;
            for (auto child : children[parent]) {
                const auto& portion = portionAt(*fine, depth, child);
                mass += world::massKilograms(portion.balance);
                heat += world::enthalpyJoules(portion.balance);
            }
            massError = std::max(massError, std::abs(mass / originalMass - 1.0));
            heatError = std::max(heatError, std::abs(heat / world::enthalpyJoules(original.balance) - 1.0));
        }
    }
    // The independently integrated moments and element sums accumulate roundoff.
    // Keep a full order of magnitude inside the 1e-11 assembly budget.
    requireSimulationNear(failures, "Maximum parent area mismatch", areaError, 0.0, 1e-12, "relative");
    requireSimulationNear(failures, "Maximum parent mass mismatch", massError, 0.0, 1e-12, "relative");
    requireSimulationNear(failures, "Maximum parent enthalpy mismatch", heatError, 0.0, 1e-12, "relative");
}

} // namespace

int runMagmaMaterialTests() {
    int failures = 0;
    checkPressureMelting(failures);
    // Independent points on either side of the phase interval and at both boundaries.
    checkReferenceSilicate(failures, -100000.0, 1293.811, 0.0);
    checkReferenceSilicate(failures, 0.0, 1393.811, 0.0);
    checkReferenceSilicate(failures, 510343.0, 1704.154, 0.5);
    checkReferenceSilicate(failures, 1020686.0, 2014.497, 1.0);
    checkReferenceSilicate(failures, 4302677.21, 3600.0, 1.0);
    requireSimulationCondition(failures,
                               !magma::evaluateReferenceSilicate(0.0, 10.0) &&
                                   !magma::evaluateReferenceSilicate(1.0, -2.0e6) &&
                                   !magma::evaluateReferenceSilicate(1.0, std::numeric_limits<double>::quiet_NaN()),
                               "Reject zero mass, negative absolute temperature and invalid enthalpy");
    return failures;
}

int runMagmaOceanTests() {
    int failures = 0;
    const auto history = formation::buildPreImpactState(42, 5.9722e24);
    const auto solution = history ? planet::solvePlanetInterior(*history, 6) : std::nullopt;
    if (!solution) {
        requireSimulationCondition(failures, false, "Solve the coupled planet radius and gas partition");
        return failures;
    }
    constexpr std::uint32_t panelWidth = 3;
    const auto assembly = planet::assemblePlanet(*solution, panelWidth);
    if (!assembly) {
        requireSimulationCondition(failures, false, "Missing initial silicate inventory");
        return failures;
    }
    checkHorizontalSplit(failures, *solution, *assembly);
    checkMaterialTransfer(failures, *assembly, solution->retainedSilicate, 0,
                          assembly->materials->magmaOcean.layers.front().radialIndex);
    const auto& grid = *assembly->grid;
    const auto& materials = assembly->materials;
    const auto& ocean = materials->magmaOcean;
    const auto& gas = materials->atmosphere.elements;
    const auto& core = materials->liquidCore.elements;
    const double gasMass = std::accumulate(gas.begin(), gas.end(), 0.0);
    const double coreMass = std::accumulate(core.begin(), core.end(), 0.0);
    const double retainedMass = 4.0301e24 - gasMass;
    for (std::size_t index = 0; index < ocean.elements.size(); ++index) {
        const double silicate = history->target.silicateElements[index] + history->impactor.silicateElements[index];
        const double metal = history->target.metalElements[index] + history->impactor.metalElements[index];
        requireSimulationNear(failures, chemistry::elementNames[index], ocean.elements[index] + gas[index], silicate,
                              1e-11 * silicate, "kg");
        requireSimulationCondition(failures, core[index] == metal, "Metal inventory preserved across the origin");
    }
    bool valid = ocean.cells.size() == grid.totalCellCount;
    double netForce = 0.0;
    double absoluteForce = 0.0;
    double totalMass = 0.0;
    const auto& firstLayer = ocean.layers.front();
    double maximumDensityChange = 0.;
    double totalEnthalpy = 0.0;
    for (std::size_t index = 0; index < ocean.cells.size(); ++index) {
        const auto& cell = ocean.cells[index];
        totalMass += cell.silicateMassKilograms;
        totalEnthalpy += cell.enthalpyJoules;
        const auto& upper = firstLayer.cells[index];
        const auto address = world::columnAddress(grid, firstLayer.radialIndex, index);
        const auto topMass =
            world::massKilograms(world::materialAt(*materials->inventory, address).portions.front().balance);
        const double force = cell.upperLayerBuoyancyMetersPerSecondSquared * topMass;
        maximumDensityChange = std::max(maximumDensityChange, std::abs(upper.densityAnomalyKilogramsPerCubicMeter));
        netForce += force;
        absoluteForce += std::abs(force);
        valid &=
            std::abs(std::accumulate(cell.elements.begin(), cell.elements.end(), 0.0) / cell.silicateMassKilograms -
                     1.0) < 1e-13 &&
            std::abs(topMass / world::volumeCubicMeters(grid, address) / upper.bulkDensityKilogramsPerCubicMeter - 1.) <
                1.e-12;
    }
    requireSimulationCondition(failures, valid && maximumDensityChange > 0.,
                               "Local volume and composition close under nonuniform impact heating");
    requireSimulationNear(failures, "Silicate mass", totalMass / retainedMass, 1.0, 1.0e-11, "relative");
    requireSimulationNear(failures, "Liquid core", coreMass / 1.9421e24, 1.0, 1.0e-12, "relative");
    requireSimulationNear(failures, "Planet mass", (coreMass + totalMass + gasMass) / 5.9722e24, 1.0, 1.0e-11,
                          "relative");
    const auto& budget = solution->impactBudget;
    const double deposited = totalEnthalpy - retainedMass * budget.inheritedEnthalpyJoulesPerKilogram;
    requireSimulationNear(failures, "Heat deposited once", deposited / budget.mantleHeatingJoules, 1.0, 1e-11,
                          "relative");
    requireSimulationNear(failures, "Lateral buoyancy has no uniform component", netForce / absoluteForce, 0.0, 1e-11,
                          "relative");

    // Reverse the contact normal without changing any other input. The first
    // moment of heating reverses, while the global energy is invariant.
    auto reversed = *history;
    reversed.contactNormal = math::scaleVector(history->contactNormal, -1.0);
    const auto rotated = planet::solvePlanetInterior(reversed, 6);
    const auto opposite = rotated ? planet::assemblePlanet(*rotated, panelWidth) : std::nullopt;
    if (!opposite) {
        requireSimulationCondition(failures, false, "Reversed impact direction");
        return failures;
    }
    const auto& other = opposite->materials->magmaOcean;
    requireSimulationNear(failures, "Rotated contact energy", other.enthalpyJoules / totalEnthalpy, 1.0, 1e-11,
                          "relative");
    double moment = 0.0;
    for (std::size_t index = 0; index < ocean.cells.size(); ++index) {
        const double cosine = math::computeDotProduct(grid.cellDirections[index], history->contactNormal);
        moment += cosine * (ocean.cells[index].enthalpyJoules - other.cells[index].enthalpyJoules);
    }
    requireSimulationCondition(failures, moment > 0.0, "Heating follows the impact orientation");
    return failures;
}

} // namespace derivean::simulation::test
