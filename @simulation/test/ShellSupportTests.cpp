#include "SimulationTestSupport.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "shell-support/fn/ShellThickness.hpp"
#include "world-balance/constant/Resolution.hpp"
#include "world-face/fn/Connectivity.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <algorithm>
#include <limits>

namespace derivean::simulation::test {
namespace {

using planet::shellThicknessesMeters;
using planet::shellThicknessMeters;

world::MaterialPortion& stock(world::MaterialInventory& inventory, std::uint32_t cell, std::uint32_t layer) {
    const auto& grid = *inventory.grid;
    const auto address = world::columnAddress(grid, grid.transitionIntervals + layer, cell);
    auto& block = world::writableBlock(inventory, address);
    const auto offset = address.root[0] + grid.panelWidth * address.root[1];
    return block.portions.at(block.ranges.at(offset).first);
}

void setEnergy(world::MaterialInventory& inventory, std::uint32_t cell, std::uint32_t layer, int joulesPerKilogram) {
    // Assembly masses are exact multiples of the shared energy and mass quantum.
    constexpr auto difference = static_cast<unsigned>(world::massFractionBits - world::internalEnergyFractionBits);
    auto& balance = stock(inventory, cell, layer).balance;
    balance.internalEnergy = (balance.mass / (world::UnsignedCount{1} << difference)) * joulesPerKilogram;
}

void checkConnectedPath(int& failures, world::MaterialInventory inventory, const planet::HydrostaticProfile& profile) {
    const auto& grid = *inventory.grid;
    const auto start = world::surfaceIndex(grid.panelWidth, 0, grid.panelWidth - 1, 4);
    const auto boundary = world::faceRegion(world::columnAddress(grid, grid.transitionIntervals + 3, start), 1);
    const auto across = world::touchingRoot(world::acrossFace(grid, boundary).value());
    const auto neighbor = world::surfaceIndex(grid.panelWidth, across.block, across.root[0], across.root[1]);
    requireSimulationCondition(failures, across.block != boundary.block, "Fixture crosses a panel edge");

    // The top two layers are solid. A molten third layer disconnects the cold bottom stock.
    for (const auto cell : {start, neighbor}) {
        setEnergy(inventory, cell, 3, 450000);
        setEnergy(inventory, cell, 2, 750000);
        setEnergy(inventory, cell, 0, 400000);
    }
    const auto before = stock(inventory, start, 3).balance;
    const auto map = shellThicknessesMeters(inventory, profile).value();
    const auto thickness = shellThicknessMeters(inventory, profile, start).value();
    requireSimulationCondition(
        failures,
        map.size() == grid.totalCellCount && map.at(start) == thickness && map.at(neighbor) == thickness &&
            shellThicknessMeters(inventory, profile, neighbor) == thickness &&
            std::ranges::count(map, 0.) == grid.totalCellCount - 2 && before == stock(inventory, start, 3).balance,
        "Only two cooled columns support rock, identical across the seam with unchanged counts");
    // Integrate Seager (1–2) with M(r)=A+B*r³. At the two outer faces the
    // pressures are 0 and 4.33247014072 GPa. Bower (14–15), Foley (5) and
    // Head (7) give the retained fractions below. Allow a micrometre for
    // rounding separate closed-form calculations through logs and powers.
    constexpr double toleranceMeters = 1.e-6;
    constexpr double expected = 99546.875 * 0.3371829989706805 + 298640.625 * 0.10274506451523646;
    requireSimulationNear(failures, "450/750 K over 4 MJ/kg melt, 100000 Julian years", thickness, expected,
                          toleranceMeters, "m");
    requireSimulationNear(failures, "Instantaneous response stops at 398187.5 m",
                          shellThicknessMeters(inventory, profile, start, 0.).value(), 398187.5, toleranceMeters, "m");
    requireSimulationNear(failures, "Ten times longer held strain in the same column",
                          shellThicknessMeters(inventory, profile, start, 10. * planet::supportDurationSeconds).value(),
                          1.89100777048, toleranceMeters, "m");

    setEnergy(inventory, start, 2, 400000);
    requireSimulationNear(failures, "A stronger second stock still transmits only the surface fraction",
                          shellThicknessMeters(inventory, profile, start).value(), 398187.5 * 0.3371829989706805,
                          toleranceMeters, "m");
    setEnergy(inventory, start, 1, 400000);
    requireSimulationNear(failures, "Cooling the only molten stock reconnects the column down to the core",
                          shellThicknessMeters(inventory, profile, start).value(), 2891000. * 0.3371829989706805,
                          toleranceMeters, "m");
    setEnergy(inventory, start, 1, 4000000);
    setEnergy(inventory, start, 3, 4000000);
    requireSimulationCondition(failures,
                               shellThicknessMeters(inventory, profile, start) == 0. &&
                                   shellThicknessMeters(inventory, profile, neighbor) == thickness,
                               "Reheating disconnects deeper solid material without affecting the opposite panel");
    setEnergy(inventory, start, 3, 450000);
    setEnergy(inventory, start, 2, 750000);
    requireSimulationCondition(failures, shellThicknessMeters(inventory, profile, start) == thickness,
                               "Restoring both energy stocks restores support exactly");

    inventory.surfaceDisplacementsMeters.resize(grid.totalCellCount);
    inventory.surfaceDisplacementsMeters[start] = 388.5;
    inventory.surfaceDisplacementsMeters[neighbor] = -19567.25;
    const auto shifted = shellThicknessesMeters(inventory, profile).value();
    requireSimulationNear(failures, "388.5 m uplift adds material at reference pressure zero", shifted.at(start),
                          64380.359728255, toleranceMeters, "m");
    requireSimulationNear(failures, "19567.25 m depression raises starting pressure in the 450 K stock",
                          shifted.at(neighbor), 65024.175736785, toleranceMeters, "m");
    requireSimulationCondition(failures,
                               shellThicknessMeters(inventory, profile, start) == shifted.at(start) &&
                                   shellThicknessMeters(inventory, profile, neighbor) == shifted.at(neighbor),
                               "Single and batch readings on both sides of a displaced seam match exactly");
}

void checkPartialMelt(int& failures, world::MaterialInventory inventory, const planet::HydrostaticProfile& profile) {
    // At zero pressure, u(0.4) = 1393810.61 + 0.4 * 1020686.39 J/kg.
    // Use adjacent whole J/kg values. Even 1e-14 rounding of the small
    // retained fraction changes the equivalent length by less than 1e-8 m.
    setEnergy(inventory, 0, 3, 1802085);
    requireSimulationNear(failures, "Just below disconnection at zero duration",
                          shellThicknessMeters(inventory, profile, 0, 0.).value(), 0.0404746781656, 1.e-8, "m");
    setEnergy(inventory, 0, 3, 1802086);
    requireSimulationCondition(failures, shellThicknessMeters(inventory, profile, 0, 0.) == 0.,
                               "Just above disconnection even the instantaneous response vanishes");
    setEnergy(inventory, 0, 3, 1800860);
    // An independent depth scan with the two-density spherical pressure,
    // Hirschmann Table 2, Nikolaou A4 and the Maxwell law finds an interior
    // minimum at 800.86 m. At 1/32 and 1/128 m spacing the prefix integrals
    // give 10.279748265 and 10.279748262 m. Using only the top gives 31.74 m.
    // Allow 4 mm for the half-metre trapezoids over a total variation <= 1/64.
    requireSimulationNear(failures, "1.800860 MJ/kg surface at 100 s, internal minimum",
                          shellThicknessMeters(inventory, profile, 0, 100.).value(), 10.279748262, 0.004, "m");
    requireSimulationCondition(failures, shellThicknessMeters(inventory, profile, 0) == 0.,
                               "The same partially molten stock relaxes over 100000 Julian years");
}

void checkUnavailable(int& failures, world::MaterialInventory inventory, planet::HydrostaticProfile profile) {
    const auto& grid = *inventory.grid;
    const double invalid = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures,
                               !shellThicknessMeters(inventory, profile, grid.totalCellCount) &&
                                   !shellThicknessesMeters(inventory, profile, -1.) &&
                                   !shellThicknessMeters(inventory, profile, 0, invalid) &&
                                   !shellThicknessesMeters({}, profile) && !shellThicknessesMeters(inventory, {}),
                               "Reject unknown columns, invalid durations and absent inputs");
    inventory.surfaceDisplacementsMeters.resize(grid.totalCellCount - 1);
    requireSimulationCondition(failures, !shellThicknessMeters(inventory, profile, 0),
                               "Reject incomplete displacement field");
    inventory.surfaceDisplacementsMeters.resize(grid.totalCellCount);
    inventory.surfaceDisplacementsMeters[0] = invalid;
    requireSimulationCondition(failures, !shellThicknessesMeters(inventory, profile), "Reject nonfinite surface");
    inventory.surfaceDisplacementsMeters.clear();
    auto broken = inventory;
    stock(broken, 0, 0).composition = 0;
    requireSimulationCondition(failures,
                               !shellThicknessMeters(broken, profile, 0) && !shellThicknessesMeters(broken, profile),
                               "A foreign recipe below a liquid top makes support unavailable");
    broken = inventory;
    broken.blocks[0][grid.transitionIntervals].reset();
    requireSimulationCondition(failures,
                               !shellThicknessMeters(broken, profile, 0) && !shellThicknessesMeters(broken, profile) &&
                                   shellThicknessMeters(broken, profile, grid.totalCellCount - 1) == 0.,
                               "A missing lower plane invalidates the affected column and full map");
    broken = inventory;
    broken.definitions.clear();
    requireSimulationCondition(failures,
                               !shellThicknessMeters(broken, profile, 0) && !shellThicknessesMeters(broken, profile),
                               "A missing catalog makes the recipe unavailable");
    profile.shells[1].outerPressurePascals += 1.e6;
    requireSimulationCondition(
        failures, !shellThicknessMeters(inventory, profile, 0) && !shellThicknessesMeters(inventory, profile),
        "Reject a discontinuous pressure profile even beneath liquid");
}

} // namespace

int runShellSupportTests() {
    int failures{};
    const auto grid = world::buildWorldGrid(10, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    const auto inventory = planet::makeInitialInventory(grid, std::nullopt).value();
    const auto profile = planet::deriveHydrostaticProfile(inventory).value();
    checkConnectedPath(failures, inventory, profile);
    checkPartialMelt(failures, inventory, profile);
    checkUnavailable(failures, inventory, profile);
    return failures;
}

} // namespace derivean::simulation::test
