#include "SimulationTestSupport.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "planet-material/fn/InitialPortions.hpp"
#include "shell-support/fn/ShellThickness.hpp"
#include "silicate-strength/fn/SilicateStrength.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <limits>

namespace derivean::simulation::test {
namespace {

using planet::shellThicknessesMeters;
using planet::shellThicknessMeters;

constexpr double surfaceMeters = planet::referenceRadiiMeters[4];
constexpr double interfaceMeters = planet::referenceRadiiMeters[3];
constexpr double bottomMeters = planet::referenceRadiiMeters[2];
constexpr int upperEnergyJoulesPerKilogram = 450000;
constexpr int lowerEnergyJoulesPerKilogram = 750000;

void setPairEnergy(world::MaterialInventory& inventory, unsigned layer, int joulesPerKilogram) {
    const auto& grid = *inventory.grid;
    const auto address = world::columnAddress(grid, grid.transitionIntervals + layer, 0);
    auto& block = world::writableBlock(inventory, address);
    for (const auto cell : {0, 1}) {
        auto& balance = block.portions.at(block.ranges.at(cell).first).balance;
        balance.internalEnergy = (balance.mass / planet::assembly::massCountsPerUnit) * joulesPerKilogram;
    }
}

// Independent midpoint sum of the held stress in two fully solid stocks (Fuchs B.2, Head Table 1).
// Evaluate the spherical pressure at each physical radius, including across the old interface.
double retainedMeters(const planet::HydrostaticProfile& profile, double surface, double boundary, int strips) {
    const auto integrate = [&](double inner, double outer, double energyJoulesPerKilogram) {
        const double spacing = (outer - inner) / strips;
        double retained{};
        for (int index = 0; index < strips; ++index) {
            const double radius = inner + (index + 0.5) * spacing;
            const double pressure = planet::sampleHydrostaticProfile(profile, radius).value().pressurePascals;
            const auto thermal = planet::silicateThermalState(energyJoulesPerKilogram, pressure).value();
            retained += planet::silicateStrength(thermal, pressure).value().retainedShearModulusPascals;
        }
        return spacing * retained / planet::intactShearModulusPascals;
    };
    return integrate(boundary, surface, upperEnergyJoulesPerKilogram) +
           integrate(bottomMeters, boundary, lowerEnergyJoulesPerKilogram);
}

void checkDisplacedStocks(int& failures, world::MaterialInventory inventory,
                          const planet::HydrostaticProfile& profile) {
    setPairEnergy(inventory, 3, upperEnergyJoulesPerKilogram);
    const auto stationary = shellThicknessesMeters(inventory, profile).value();
    auto& basal = inventory.basalDisplacementsMeters;
    basal.resize(inventory.grid->totalCellCount);
    requireSimulationCondition(failures, shellThicknessesMeters(inventory, profile) == stationary,
                               "Explicit and implicit zero basal displacements coincide exactly");

    // The initial lower stock is liquid. With a fixed surface, the entire
    // change of connected depth is the opposite of the face displacement.
    basal[0] = -0.125;
    basal[1] = 0.125;
    const auto isolated = shellThicknessesMeters(inventory, profile, 0.).value();
    for (const auto cell : {0, 1}) {
        requireSimulationCondition(failures, isolated.at(cell) == surfaceMeters - interfaceMeters - basal[cell],
                                   "One voxel of basal motion changes solid depth exactly above melt");
    }

    setPairEnergy(inventory, 2, lowerEnergyJoulesPerKilogram);
    // Move the face past a pressure fit boundary in each direction. Also clip both ends
    // of the second column's upper stock below the original reference surface.
    basal[0] = -40000.;
    basal[1] = 40000.;
    auto& heights = inventory.surfaceDisplacementsMeters;
    heights.resize(basal.size());
    heights[0] = 1250.;
    heights[1] = -1250.;
    const auto held = shellThicknessesMeters(inventory, profile).value();
    for (const auto cell : {0, 1}) {
        const double top = surfaceMeters + heights[cell];
        const double boundary = interfaceMeters + basal[cell];
        const double reference = retainedMeters(profile, top, boundary, 65536);
        // Keep midpoint refinement below a quarter of the 1 mm integration budget.
        requireSimulationNear(failures, "450/750 K, midpoint refinement from 16384 to 65536 strips per stock",
                              retainedMeters(profile, top, boundary, 16384), reference, 0.00025, "m");
        requireSimulationNear(failures, cell ? "450/750 K, raised base +40 km" : "450/750 K, root -40 km",
                              held.at(cell), reference, 0.001, "m");
        requireSimulationCondition(failures, shellThicknessMeters(inventory, profile, cell) == held.at(cell),
                                   "Map and single-column stress integrals coincide");
        requireSimulationCondition(failures, shellThicknessMeters(inventory, profile, cell, 0.) == top - bottomMeters,
                                   "At zero hold both solid stocks fill the same span exactly once");
    }

    // One energy, two different contact areas. The lower stock loses crystal contact
    // at the raised face and remains partially connected under the deep root.
    constexpr int partialEnergyJoulesPerKilogram = 2100000;
    setPairEnergy(inventory, 2, partialEnergyJoulesPerKilogram);
    const auto instant = shellThicknessesMeters(inventory, profile, 0.).value();
    for (const auto cell : {0, 1}) {
        const double boundary = interfaceMeters + basal[cell];
        const double pressure = planet::sampleHydrostaticProfile(profile, boundary).value().pressurePascals;
        const auto thermal = planet::silicateThermalState(partialEnergyJoulesPerKilogram, pressure).value();
        const double contact = std::max(0., 1. - thermal.meltMassFraction / 0.4);
        requireSimulationCondition(failures, cell ? contact == 0. : contact > 0. && contact < 1.,
                                   "The two pressures straddle the lower stock's disconnection");
        const double expected = surfaceMeters + heights[cell] - boundary + contact * (boundary - bottomMeters);
        // Only rounding of the contact fraction differs in this two-rectangle solution.
        requireSimulationNear(failures, cell ? "Raised, disconnected lower stock" : "Buried, partially connected root",
                              instant.at(cell), expected, 1.e-8, "m");
    }
}

void checkBoundaries(int& failures, world::MaterialInventory inventory, const planet::HydrostaticProfile& profile) {
    const auto count = inventory.grid->totalCellCount;
    const auto rejected = [&] {
        return !shellThicknessMeters(inventory, profile, 0) && !shellThicknessesMeters(inventory, profile);
    };
    for (auto* field : {&inventory.surfaceDisplacementsMeters, &inventory.basalDisplacementsMeters}) {
        field->resize(count - 1);
        requireSimulationCondition(failures, rejected(), "Reject an incomplete boundary field");
        field->resize(count);
        field->front() = std::numeric_limits<double>::quiet_NaN();
        requireSimulationCondition(failures, rejected() && shellThicknessMeters(inventory, profile, 1) == 0.,
                                   "Reject nonfinite geometry below liquid only in affected columns");
        field->clear();
    }
    inventory.basalDisplacementsMeters.resize(count);
    auto& shift = inventory.basalDisplacementsMeters.front();
    shift = bottomMeters - interfaceMeters;
    requireSimulationCondition(failures, rejected(), "Reject a lower stock collapsed onto the fixed boundary");
    inventory.surfaceDisplacementsMeters.resize(count);
    shift = 0.;
    inventory.surfaceDisplacementsMeters.front() = 0.5 * (surfaceMeters - interfaceMeters) + 1.;
    requireSimulationCondition(failures, rejected(), "Keep the surface displacement limit above a stationary root");
    inventory.surfaceDisplacementsMeters.front() = -0.5 * (surfaceMeters - interfaceMeters);
    shift = 0.5 * (surfaceMeters - interfaceMeters);
    requireSimulationCondition(failures, rejected(), "Reject a coincident surface and basal face");
    shift += 1.;
    requireSimulationCondition(failures, rejected(), "Reject an inverted upper stock");
}

} // namespace

int runBasalSupportTests() {
    int failures{};
    const auto grid = world::buildWorldGrid(10, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    const auto inventory = planet::makeInitialInventory(grid, std::nullopt).value();
    const auto profile = planet::deriveHydrostaticProfile(inventory).value();
    checkDisplacedStocks(failures, inventory, profile);
    checkBoundaries(failures, inventory, profile);
    return failures;
}

} // namespace derivean::simulation::test
