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

// In-plane resultant in docs/architecture.md. Integrate Seager (1–2) with M(r) = A + B*r³.
// Take contact minima through stock faces, then sum the local Maxwell response at equal
// depth midpoints using Bower (14–15), Foley (5) and Head (Table 1). Refining
// 32768 to 131072 strips changed lengths by < 0.012 mm. Allow 1 mm for quadrature, 1 µm for analytic rounding.
constexpr double integralToleranceMeters = 1.e-3;
constexpr double analyticToleranceMeters = 1.e-6;

void checkPressure(int& failures, world::MaterialInventory inventory, planet::HydrostaticProfile profile) {
    // At 0 K viscosity is constant. Doubling the cold exponent scales it by 9611.582899, so
    // shortening the hold by this factor gives the same H = 99546.875 exp(-G t / viscosity).
    setEnergy(inventory, 0, 3, 0);
    requireSimulationNear(failures, "Cold limit, 0 K", shellThicknessMeters(inventory, profile, 0).value(),
                          98323.5367718, analyticToleranceMeters, "m");
    requireSimulationNear(
        failures, "Doubled cold exponent, 0 K",
        shellThicknessMeters(inventory, profile, 0, planet::supportDurationSeconds / 9611.582899082783).value(),
        99546.746934056, analyticToleranceMeters, "m");
    setEnergy(inventory, 0, 3, 450000);
    requireSimulationNear(failures, "450 K, 0 to 4.33247 GPa, 100000 Julian years",
                          shellThicknessMeters(inventory, profile, 0).value(), 52136.8787776, integralToleranceMeters,
                          "m");

    setEnergy(inventory, 0, 3, 700000);
    requireSimulationNear(failures, "Reheat to 700 K at the same pressure, still fully solid after 100000 Julian years",
                          shellThicknessMeters(inventory, profile, 0).value(), 6678.2244757, integralToleranceMeters,
                          "m");
    setEnergy(inventory, 0, 3, 450000);

    // Halve density and enclosed mass in the spherical reference alone. The
    // pressure gradient falls fourfold. A surface-only reading gives 33565.514 m
    // in both experiments since both surfaces are at zero pressure.
    for (auto& shell : profile.shells) {
        shell.referenceDensityKilogramsPerCubicMeter *= 0.5;
        shell.outerEnclosedMassKilograms *= 0.5;
        shell.outerPressurePascals *= 0.25;
    }
    requireSimulationNear(failures, "450 K, 0 to 1.08312 GPa, 100000 Julian years",
                          shellThicknessMeters(inventory, profile, 0).value(), 39478.976553, integralToleranceMeters,
                          "m");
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
    requireSimulationNear(failures, "450/750 K over 4 MJ/kg melt, 100000 Julian years", thickness, 132307.5158938,
                          integralToleranceMeters, "m");
    requireSimulationNear(failures, "Instantaneous response stops at 398187.5 m",
                          shellThicknessMeters(inventory, profile, start, 0.).value(), 398187.5,
                          analyticToleranceMeters, "m");
    requireSimulationNear(failures, "450/750 K at one million Julian years",
                          shellThicknessMeters(inventory, profile, start, 10. * planet::supportDurationSeconds).value(),
                          380.1163832, integralToleranceMeters, "m");

    setEnergy(inventory, start, 2, 400000);
    requireSimulationNear(failures, "Cooling the second stock to 400 K increases its own retained stress",
                          shellThicknessMeters(inventory, profile, start).value(), 293848.5255563,
                          integralToleranceMeters, "m");
    setEnergy(inventory, start, 1, 400000);
    requireSimulationNear(failures, "Cooling the gap to 400 K reconnects the column down to the core",
                          shellThicknessMeters(inventory, profile, start).value(), 2547370.6323462,
                          integralToleranceMeters, "m");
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
    requireSimulationNear(failures, "388.5 m uplift adds material at reference pressure zero",
                          shifted.at(start) - thickness, 388.5 * 0.3371829989706805, analyticToleranceMeters, "m");
    requireSimulationNear(failures, "19567.25 m depression raises starting pressure in the 450 K stock",
                          shifted.at(neighbor), 124778.5584078, integralToleranceMeters, "m");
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
    inventory.surfaceDisplacementsMeters.resize(inventory.grid->totalCellCount);
    inventory.surfaceDisplacementsMeters[0] = -19567.25;
    requireSimulationNear(failures, "At 1802086 J/kg the depressed surface has 0.208374394 contact at zero duration",
                          shellThicknessMeters(inventory, profile, 0, 0.).value(), 16665.7058962,
                          analyticToleranceMeters, "m");
    inventory.surfaceDisplacementsMeters.clear();

    setEnergy(inventory, 0, 3, 1800860);
    // Holding G at the limiting contact area instead of the local area in the
    // Maxwell exponent gives 292.806 m. Holding the full response gives 31.744 m.
    requireSimulationNear(failures, "1.800860 MJ/kg at 100 s, locally varying modulus and viscosity",
                          shellThicknessMeters(inventory, profile, 0, 100.).value(), 280.358855,
                          integralToleranceMeters, "m");
    // A residual below 1e-41 m is negligible. Allow four binary64 epsilons over the top stock.
    requireSimulationNear(failures, "1.800860 MJ/kg at 100000 Julian years, negligible residual support",
                          shellThicknessMeters(inventory, profile, 0).value(), 7.2e-42,
                          4. * std::numeric_limits<double>::epsilon() * 99546.875, "m");

    setEnergy(inventory, 0, 3, 1750000);
    requireSimulationNear(failures, "1.75 MJ/kg at 1000000 s, the surface relaxes while the interior carries shear",
                          shellThicknessMeters(inventory, profile, 0, 1.e6).value(), 11312.7296227,
                          integralToleranceMeters, "m");

    // Contact drops again at the next face. At zero duration the integral is
    // the sum of two rectangles, the second spanning both deeper stocks.
    setEnergy(inventory, 0, 3, 1550000);
    setEnergy(inventory, 0, 2, 2100000);
    setEnergy(inventory, 0, 1, 400000);
    constexpr double instantaneousMeters =
        99546.875 * 0.6174403040683241 + (1592750. - 99546.875) * 0.22129746709943676;
    requireSimulationNear(failures, "1.55/2.1/0.4 MJ/kg, a second partial melt limits the deeper solid",
                          shellThicknessMeters(inventory, profile, 0, 0.).value(), instantaneousMeters,
                          analyticToleranceMeters, "m");
    requireSimulationNear(failures, "1.55/2.1/0.4 MJ/kg, deeper solid still carries shear after 100000 Julian years",
                          shellThicknessMeters(inventory, profile, 0).value(), 233437.7782785, integralToleranceMeters,
                          "m");

    for (std::uint32_t layer = 0; layer < 4; ++layer) {
        setEnergy(inventory, 0, layer, 6000000);
    }
    requireSimulationCondition(failures,
                               shellThicknessMeters(inventory, profile, 0, 0.) == 0. &&
                                   shellThicknessMeters(inventory, profile, 0) == 0.,
                               "Fully liquid silicate at 6 MJ/kg has zero instantaneous and held support");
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
    checkPressure(failures, inventory, profile);
    checkConnectedPath(failures, inventory, profile);
    checkPartialMelt(failures, inventory, profile);
    checkUnavailable(failures, inventory, profile);
    return failures;
}

} // namespace derivean::simulation::test
