#include "SimulationTestSupport.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "silicate-strength/fn/CrystalContactFractions.hpp"
#include "thermal-evolution/fn/HeatInterval.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <array>
#include <cmath>
#include <format>
#include <numbers>
#include <numeric>
#include <vector>

namespace derivean::simulation::test {
namespace {

using namespace planet;

void checkContactLimits(int& failures) {
    constexpr double tinyMelt = 0x1p-60;
    const auto solid = crystalContactFractions(0.);
    const auto first = crystalContactFractions(tinyMelt);
    const auto last = crystalContactFractions(std::nextafter(0.4, 0.));
    requireSimulationCondition(failures, solid.connected == 1. && solid.open == 0. && first.open == 2.5 * tinyMelt,
                               "Open area survives a melt fraction smaller than one spacing at unity");
    requireSimulationCondition(failures, last.connected == 2.5 * 0x1p-54 && last.open == std::nextafter(1., 0.),
                               "One spacing below 0.4 melt retains the last crystal contacts");
    for (double fraction : {0.4, std::nextafter(0.4, 1.), 1.}) {
        const auto suspension = crystalContactFractions(fraction);
        requireSimulationCondition(failures, suspension.connected == 0. && suspension.open == 1.,
                                   "From 40% melt through pure liquid the whole area is available");
    }
}

// One cell per panel, 1 m spacing and mixing length. Prescribe viscosity
// separately to isolate the open area from the temperature dependence of drag.
constexpr unsigned width = 6;
constexpr unsigned basal = 2 * width;
constexpr unsigned surface = 3 * width;
constexpr std::array radii{1., 2., 3., 4., 5., 6.};

HydrostaticProfile testProfile() {
    return {{{5., 500000. * std::numbers::pi, 0., 3000.}}};
}

constexpr MantleResponse response{.dynamicViscosityPascalSeconds = 1000., .expansivityPerKelvin = 3.e-5};
constexpr auto responses = [] {
    std::array<MantleResponse, 4 * width> result{};
    result.fill(response);
    return result;
}();

// Uniform sphere. Analytic Stokes branch, Re < 1e-6 for all these drops.
// The full face area follows from the solid angle of a panel.
double fullConductance(double radiusMeters, double dropKelvin) {
    const double gravityMagnitude = 4000. * std::numbers::pi *
                                    gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                                    radiusMeters;
    const double speed = 3.e-5 * gravityMagnitude * dropKelvin / (18. * (1000. / 3000.));
    return 3.e6 * speed * (4. * std::numbers::pi / 6.) * radiusMeters * radiusMeters;
}

// At 0 Pa the dry interval spans 1393810.61 to 2414497 J/kg. These
// reservoirs give melt fractions 0, 0.1, 0.2, 0.399999, 0.400001 and 1.
constexpr std::array surfaceEnergy{1200000., 1495879.249, 1597947.888, 1802084.14531361, 1802086.18668639, 2450000.};
constexpr std::array openArea{0., 0.25, 0.5, 0.9999975, 1., 1.};

SilicateColumnState reservoirs() {
    SilicateColumnState columns;
    columns.meltingIntervals.assign(3, silicateMeltingInterval(36.e9).value());
    columns.meltingIntervals.push_back(silicateMeltingInterval(2.e9).value());
    columns.meltMassFraction.resize(4 * width);
    columns.temperatureKelvin.resize(4 * width);
    columns.conductivityWattsPerMeterKelvin = 4.;
    for (std::size_t index = 0; index < 4 * width; ++index) {
        const double mass = index < surface ? 1. : 2.;
        const double specificEnergy = index < surface ? 2500000. : surfaceEnergy[index - surface];
        const auto balance = world::makeBalance(mass, specificEnergy * mass).value();
        columns.massCounts.push_back(balance.mass);
        columns.massKilograms.push_back(mass);
        columns.energyCounts.push_back(balance.internalEnergy);
    }
    return columns;
}

void checkExchange(int& failures, const world::WorldGrid& grid, double seconds) {
    auto columns = reservoirs();
    const auto before = columns.energyCounts;
    std::array<double, width> opening{};
    std::vector<double> conductance;
    MantleFlow flow;
    if (!diffuse(columns, {}, seconds, opening) ||
        !mixingConductances(columns, grid, testProfile(), responses, opening, conductance) ||
        !transferMixingHeat(columns, conductance, seconds, &flow)) {
        requireSimulationCondition(failures, false, "Solve the six independent two-reservoir exchanges");
        return;
    }
    requireSimulationCondition(failures, columns.meltMassFraction[surface + 2] == 0. && conductance[basal + 2] > 0.,
                               "At 1597947.888 J/kg the 2 GPa midpoint is solid but the surface is 20% molten");
    for (unsigned cell = 0; cell < width; ++cell) {
        const auto description =
            std::format("Surface {} J/kg, area fraction {}, {} s", surfaceEnergy[cell], openArea[cell], seconds);
        const auto lower = basal + cell;
        const auto upper = surface + cell;
        const double expected = openArea[cell] * fullConductance(4., 2500. - columns.temperatureKelvin[upper]);
        // Roundoff in the phase inversion, panel geometry and Stokes arithmetic.
        requireSimulationNear(failures, description.c_str(), conductance[lower], expected, 2.e-14, "W/K");
        // q = C (u_lower - u_upper - q/1 kg - q/2 kg), including latent heat.
        const double coupling = seconds * expected / 1000.;
        const double expectedHeat = coupling * (2500000. - surfaceEnergy[cell]) / (1. + 1.5 * coupling);
        const auto heat = flow.outwardHeatCounts[lower];
        // Allow one heat quantum and binary64 arithmetic in both evaluations.
        requireSimulationNear(failures, description.c_str(), world::internalEnergyJoules({.internalEnergy = heat}),
                              expectedHeat, 0x1p-32 + 2.e-14 * expectedHeat, "J");
        requireSimulationCondition(failures,
                                   columns.energyCounts[lower] == before[lower] - heat &&
                                       columns.energyCounts[upper] == before[upper] + heat &&
                                       flow.outwardHeatCounts[upper] == 0 &&
                                       flow.outwardHeatCounts[width + cell] == 0 && flow.outwardHeatCounts[cell] == 0,
                                   description.c_str());
    }
}

void checkSubdividedArea(int& failures) {
    // At 4 m radius the horizontal bound still exceeds the 1 m mixing length.
    // Sum nine unequal areas per panel and compare with six analytic faces.
    const auto grid = world::buildWorldGrid(3, radii, 5.);
    const auto count = grid->totalCellCount;
    const std::vector<double> opening(count, surfaceEnergy[2]);
    const std::vector<MantleResponse> localResponses(4 * count, response);
    SilicateColumnState columns;
    columns.temperatureKelvin.assign(3 * count, 2500.);
    columns.temperatureKelvin.resize(4 * count, 1597.947888);
    std::vector<double> conductance;
    if (!mixingConductances(columns, *grid, testProfile(), localResponses, opening, conductance)) {
        requireSimulationCondition(failures, false, "Resolve half-open surface on 54 cells");
        return;
    }
    const double total = std::accumulate(conductance.begin() + 2 * count, conductance.end(), 0.);
    requireSimulationNear(failures, "54 areas at 20% surface melt", total,
                          6. * 0.5 * fullConductance(4., 2500. - 1597.947888), 1.e-13, "W/K");
}

void checkConduction(int& failures, const world::WorldGrid& grid) {
    auto columns = reservoirs();
    const auto before = columns.energyCounts;
    std::array<double, width> opening{};
    std::vector<double> conductance;
    // 4 W/(m K) * 2 m * 1300 K * 50 s = 520 kJ, enough to cross the
    // surface solidus during conduction. The interval started sealed.
    constexpr std::array contacts{ThermalContact{basal, surface, basal, surface, 2.}};
    if (!diffuse(columns, contacts, 50., opening) ||
        !mixingConductances(columns, grid, testProfile(), responses, opening, conductance)) {
        requireSimulationCondition(failures, false, "Conduct through a cold plate before mixing");
        return;
    }
    const auto conducted = world::makeBalance(1., 520000.).value().internalEnergy;
    requireSimulationCondition(failures,
                               columns.energyCounts[basal] == before[basal] - conducted &&
                                   columns.energyCounts[surface] == before[surface] + conducted,
                               "Fourier transfer uses the entire face and conserves 520 kJ exactly");
    requireSimulationCondition(failures,
                               opening[0] == 1200000. && conductance[basal] == 0. &&
                                   transferMixingHeat(columns, conductance, 50., nullptr) &&
                                   columns.energyCounts[surface] == before[surface] + conducted,
                               "No mixing through the initially solid face even after heating to 1460 kJ/kg");
    requireSimulationCondition(failures,
                               diffuse(columns, {}, 1., opening) &&
                                   mixingConductances(columns, grid, testProfile(), responses, opening, conductance) &&
                                   conductance[basal] > 0.,
                               "Exchange resumes at the next opening state");
}

void checkLocality(int& failures, const world::WorldGrid& grid) {
    auto columns = reservoirs();
    std::array<double, width> opening{};
    std::vector<double> conductance;
    if (!diffuse(columns, {}, 1., opening)) {
        requireSimulationCondition(failures, false, "Prepare opening temperatures");
        return;
    }
    columns.temperatureKelvin[0] = 2700.;
    columns.temperatureKelvin[width] = 2600.;
    auto exchange = [&] {
        return mixingConductances(columns, grid, testProfile(), responses, opening, conductance);
    };
    if (!exchange()) {
        requireSimulationCondition(failures, false, "Mix below the cold surface");
        return;
    }
    requireSimulationNear(failures, "Cold lid, layer 0/1", conductance[0], fullConductance(2., 100.), 2.e-15, "W/K");
    requireSimulationNear(failures, "Cold lid, layer 1/2", conductance[width], fullConductance(3., 100.), 2.e-15,
                          "W/K");
    auto expected = conductance;
    opening[0] = surfaceEnergy.back();
    requireSimulationCondition(failures, exchange(), "Change only the local opening input at fixed drag and gradient");
    requireSimulationNear(failures, "Full area at fixed 1300 K drop", conductance[basal], fullConductance(4., 1300.),
                          2.e-14, "W/K");
    expected[basal] = conductance[basal];
    requireSimulationCondition(failures, conductance == expected, "No other column or deeper face changes");
    opening[0] = surfaceEnergy.front();
    expected[basal] = 0.;
    requireSimulationCondition(failures, exchange() && conductance == expected, "Cooling restores the sealed face");
    opening[0] = NAN;
    requireSimulationCondition(
        failures, !exchange() && !mixingConductances(columns, grid, testProfile(), responses, {}, conductance),
        "Reject nonfinite or missing opening energy");
}

} // namespace

int runLidExchangeTests() {
    int failures{};
    const auto grid = world::buildWorldGrid(1, radii, 5.);
    checkContactLimits(failures);
    checkExchange(failures, *grid, 1.);
    checkExchange(failures, *grid, 500.);
    checkSubdividedArea(failures);
    checkConduction(failures, *grid);
    checkLocality(failures, *grid);
    return failures;
}

} // namespace derivean::simulation::test
