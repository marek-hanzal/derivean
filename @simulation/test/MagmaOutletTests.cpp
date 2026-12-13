#include "SimulationTestSupport.hpp"
#include "magma-outlet/fn/MagmaOutlets.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <limits>

namespace derivean::simulation::test {
namespace {

using planet::releaseMagmaOutlets;
using planet::reserveMagmaOutlets;
using planet::SilicateColumnState;
using world::MagmaAmount;
using world::MagmaInventory;
using world::MagmaOutlet;
using world::QuantityCount;

constexpr QuantityCount kilogram = world::UnsignedCount{1} << static_cast<unsigned>(world::massFractionBits);
constexpr QuantityCount joule = world::UnsignedCount{1} << static_cast<unsigned>(world::internalEnergyFractionBits);
constexpr MagmaAmount batch{8 * kilogram, 21'600'000 * joule};
constexpr MagmaOutlet narrow{0, 0, {1., 0., 0.}, 140., 0.2, batch};
constexpr MagmaOutlet hotWall{1, 1, {0., 1., 0.}, -30., 0.2, batch};
constexpr MagmaOutlet wide{0, 2, {0.9998, 0.01999899997499875, 0.}, 141., 2., batch};

SilicateColumnState columnsWithRock() {
    SilicateColumnState columns;
    columns.heightMeters = {140., -30., 10.};
    columns.massCounts.assign(6, 100 * kilogram);
    columns.massKilograms.assign(6, 100.);
    columns.energyCounts.assign(6, 30'000'000 * joule);
    columns.temperatureKelvin.assign(6, 300.);
    columns.temperatureKelvin[4] = 2500.;
    columns.energyCounts[4] = 290'000'000 * joule;
    columns.conductivityWattsPerMeterKelvin = 4.8;
    return columns;
}

void deliver(MagmaInventory& magma, const MagmaOutlet& outlet) {
    magma.outlets.push_back(outlet);
    magma.byCell.resize(3);
    auto& budget = magma.byCell[outlet.cellIndex];
    budget.delivered.mass += outlet.liquid.mass;
    budget.delivered.internalEnergy += outlet.liquid.internalEnergy;
    budget.extracted = budget.delivered;
}

bool sameStocks(const SilicateColumnState& first, const SilicateColumnState& second) {
    return first.massCounts == second.massCounts && first.energyCounts == second.energyCounts &&
           first.massKilograms == second.massKilograms && first.heightMeters == second.heightMeters;
}

void checkDeliveries(int& failures) {
    auto columns = columnsWithRock();
    const auto host = columns;
    MagmaInventory magma;
    deliver(magma, narrow);
    deliver(magma, hotWall);
    deliver(magma, wide);
    const auto arrived = magma;
    requireSimulationCondition(failures,
                               releaseMagmaOutlets(columns, magma, 0, 4000., 1.e15) && magma == arrived &&
                                   columns.massCounts[3] == 116 * kilogram && columns.massKilograms[3] == 116. &&
                                   columns.energyCounts[3] == 73'200'000 * joule && columns.massKilograms[4] == 108.,
                               "First arrival includes two distinct outlets in cell 0 without cooling either");
    const auto full = columns;
    columns.massKilograms[3] = 0.;
    requireSimulationCondition(failures,
                               reserveMagmaOutlets(columns, magma) && sameStocks(columns, host) && magma == arrived,
                               "Reserve every old batch from the top layer using only the two exact counts");

    // Simulate unrelated transport and radiation between reservation and release.
    columns.massCounts[3] -= kilogram;
    columns.massKilograms[3] = 99.;
    columns.energyCounts[3] -= 1;
    deliver(magma, narrow);
    const auto accounts = magma.byCell;
    auto expected = full;
    expected.massCounts[3] += batch.mass - kilogram;
    expected.massKilograms[3] = 123.;
    expected.energyCounts[3] += batch.internalEnergy - 1;
    const bool released = releaseMagmaOutlets(columns, magma, arrived.outlets.size(), 4000., 250'000.);
    requireSimulationCondition(failures, released && sameStocks(columns, expected) && magma.byCell == accounts,
                               "All original joules return once including wall heat, solids and new liquid");
    requireSimulationCondition(
        failures, magma.outlets.size() == 3 && magma.outlets.front() == hotWall && magma.outlets.back() == narrow,
        "Old 0.2 m batch freezes, warmer wall adds nothing, new 0.2 m batch stays intact");
    if (magma.outlets.size() != 3) {
        return;
    }
    const auto liquid = magma.outlets[1].liquid;
    auto survivor = wide;
    survivor.liquid = liquid;
    requireSimulationCondition(failures, magma.outlets[1] == survivor, "Partial freezing keeps the original location");

    // 2300 K to 300 K gives 1200 J/(kg K), hence 1e-6 m²/s. Integrating the Gaussian
    // kernel over both 2 m intervals by its power series gives 0.718394219583597604 retained.
    // Invert the dry 0 Pa interval at 2024146.12700063425 J/kg, then give only liquid
    // 400 kJ/kg of latent heat. Allow 32 binary64 epsilons of the starting mass and energy.
    constexpr double relativeTolerance = 32. * std::numeric_limits<double>::epsilon();
    requireSimulationNear(failures, "8 kg, 2 m, 250000 s, 300 K wall", world::massKilograms({.mass = liquid.mass}),
                          4.940483370220185, 8. * relativeTolerance, "kg");
    requireSimulationNear(failures, "8 kg, 2 m, 250000 s, 300 K wall",
                          world::internalEnergyJoules({.internalEnergy = liquid.internalEnergy}), 10'756'034.830859192,
                          21'600'000. * relativeTolerance, "J");

    requireSimulationCondition(failures,
                               reserveMagmaOutlets(columns, magma) &&
                                   columns.massCounts[3] == expected.massCounts[3] - batch.mass - liquid.mass &&
                                   columns.energyCounts[3] ==
                                       expected.energyCounts[3] - batch.internalEnergy - liquid.internalEnergy,
                               "Only the remaining liquid is protected on the next step");
    requireSimulationCondition(failures,
                               releaseMagmaOutlets(columns, magma, 3, 4000., 1.e15) && sameStocks(columns, expected) &&
                                   magma.byCell == accounts && magma.outlets.size() == 1 && magma.outlets[0] == hotWall,
                               "Long cooling returns both cold-wall batches to rock without changing gross delivery");
}

void checkShortInterval(int& failures) {
    auto columns = columnsWithRock();
    MagmaInventory magma;
    deliver(magma, wide);
    const auto accounts = magma.byCell;
    const auto host = columns;
    if (!releaseMagmaOutlets(columns, magma, 1, 4000., 1.) || magma.outlets.size() != 1) {
        requireSimulationCondition(failures, false, "A 2 m batch at 2300 K remains liquid after 1 s");
        return;
    }
    const auto liquid = magma.outlets.front().liquid;
    // At 1000 diffusion lengths the exponential tail is below binary64 range.
    // The fractional loss is 1/(1000 sqrt(pi)). Allow four energy roundoffs.
    requireSimulationNear(failures, "8 kg, 2 m, 1 s, 300 K wall",
                          world::internalEnergyJoules({.internalEnergy = liquid.internalEnergy}), 21'589'167.559995883,
                          2.e-8, "J");
    requireSimulationCondition(failures,
                               liquid.mass == batch.mass && reserveMagmaOutlets(columns, magma) &&
                                   columns.massCounts == host.massCounts && magma.byCell == accounts &&
                                   columns.energyCounts[3] ==
                                       host.energyCounts[3] + batch.internalEnergy - liquid.internalEnergy,
                               "The superheated liquid loses only energy, credited exactly to the wall");
}

void checkNoExchange(int& failures) {
    for (double seconds : {0., 1.}) {
        auto columns = columnsWithRock();
        MagmaInventory magma;
        auto separated = wide;
        // Sixteen energy counts on two mass counts give 2.097152 MJ/kg. At 1 s the loss
        // rounds to zero although the sheet has transferred a nonzero fraction.
        separated.liquid = seconds == 0. ? MagmaAmount{8 * kilogram + 1, 16'800'000 * joule + 1} : MagmaAmount{2, 16};
        deliver(magma, separated);
        const auto initial = magma;
        const auto host = columns;
        requireSimulationCondition(failures,
                                   releaseMagmaOutlets(columns, magma, 1, 4000., seconds) && magma == initial &&
                                       reserveMagmaOutlets(columns, magma) && sameStocks(columns, host),
                                   "Zero exchange preserves low count bits of previously separated liquid");
    }
}

void checkWarmWall(int& failures) {
    auto columns = columnsWithRock();
    columns.temperatureKelvin[3] = 1500.;
    MagmaInventory magma;
    auto separated = wide;
    separated.liquid.internalEnergy = 16'000'000 * joule;
    deliver(magma, separated);
    // At 1600 K the segregate is liquid. At equilibrium with the 1500 K wall, only
    // (1500 - solidus) / (1600 - solidus) remains. Diffusion spans over 1e11 widths.
    const bool cooled = releaseMagmaOutlets(columns, magma, 1, 4000., 1.e30);
    requireSimulationCondition(failures, cooled && magma.outlets.size() == 1, "The warm wall cannot freeze all liquid");
    if (cooled && magma.outlets.size() == 1) {
        const auto liquid = magma.outlets.front().liquid;
        requireSimulationNear(failures, "Equilibrium with 1500 K wall", world::massKilograms({.mass = liquid.mass}),
                              8. * (1500. - 1393.81061) / (1600. - 1393.81061), 1.e-10, "kg");
    }
}

void checkRejections(int& failures) {
    auto columns = columnsWithRock();
    MagmaInventory magma;
    deliver(magma, narrow);
    deliver(magma, wide);
    const auto initial = magma;
    const auto reject = [&](const char* description) {
        const auto before = columns;
        requireSimulationCondition(failures, !reserveMagmaOutlets(columns, magma) && sameStocks(columns, before),
                                   description);
    };
    columns.massCounts[3] = 2 * batch.mass;
    columns.energyCounts[3] = 2 * batch.internalEnergy + 1;
    reject("Two batches cannot exhaust host mass");
    columns = columnsWithRock();
    columns.energyCounts[3] = 2 * batch.internalEnergy;
    reject("Two batches cannot exhaust host energy");
    columns.massCounts[3] = 2 * batch.mass + 1;
    columns.energyCounts[3] = 2 * batch.internalEnergy + 1;
    const auto minimumHost = columns;
    requireSimulationCondition(failures,
                               reserveMagmaOutlets(columns, magma) && columns.massCounts[3] == 1 &&
                                   columns.energyCounts[3] == 1 && releaseMagmaOutlets(columns, magma, 2, 4000., 0.) &&
                                   columns.massCounts == minimumHost.massCounts &&
                                   columns.energyCounts == minimumHost.energyCounts,
                               "A positive host of one count in each channel survives a round trip");
    columns = columnsWithRock();
    columns.energyCounts[3] = std::numeric_limits<QuantityCount>::max() - batch.internalEnergy;
    const auto before = columns;
    requireSimulationCondition(
        failures, !releaseMagmaOutlets(columns, magma, 2, 4000., 1.) && sameStocks(columns, before) && magma == initial,
        "Energy overflow on a second delivery changes neither counts nor outlets");
    columns = columnsWithRock();
    magma.outlets[1].cellIndex = 3;
    reject("Invalid cell outside surface layer");
    magma = initial;
    magma.outlets[1].liquid.mass = std::numeric_limits<QuantityCount>::min();
    reject("An invalid signed mass is never negated");
    magma = initial;
    magma.outlets[1].widthMeters = 0.;
    reject("A liquid batch requires positive width");
    magma = initial;
    columns.massKilograms.pop_back();
    reject("Mismatched column lengths");
    columns = columnsWithRock();
    requireSimulationCondition(failures,
                               !releaseMagmaOutlets(columns, magma, 3, 4000., 1.) &&
                                   !releaseMagmaOutlets(columns, magma, 2, 0., 1.) &&
                                   !releaseMagmaOutlets(columns, magma, 2, 4000., -1.),
                               "Reject impossible batch count, zero density and reversed interval");
    columns.temperatureKelvin[3] = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures,
                               !releaseMagmaOutlets(columns, magma, 2, 4000., 1.) && magma == initial &&
                                   sameStocks(columns, columnsWithRock()),
                               "A missing wall reading cannot silently retain liquid");
}

} // namespace

int runMagmaOutletTests() {
    int failures{};
    checkDeliveries(failures);
    checkShortInterval(failures);
    checkNoExchange(failures);
    checkWarmWall(failures);
    checkRejections(failures);
    return failures;
}

} // namespace derivean::simulation::test
