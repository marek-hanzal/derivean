#include "SimulationTestSupport.hpp"
#include "radiogenic/fn/RadiogenicEnergy.hpp"
#include "thermal-exchange/fn/RadiateHeat.hpp"
#include "thermal-history/fn/ThermalInterval.hpp"

#include <cmath>
#include <format>
#include <limits>

namespace derivean::simulation::test {
namespace {

using namespace planet;

void checkConduction(int& failures) {
    constexpr auto initial = thermalCountsPerJoule * 2'000'000;
    auto first = initial;
    auto second = initial;
    // 4 W/(m K) through 3 m² and a 2 m path yields 6 W/K.
    requireSimulationCondition(failures,
                               conductHeat(1200., 800., 6., 1.25, first, second) &&
                                   first == initial - 3000 * thermalCountsPerJoule && first + second == 2 * initial,
                               "Isolated volumes at 1200 and 800 K exchange exactly 3000 J in 1.25 s");
    requireSimulationCondition(
        failures, conductHeat(800., 1200., 6., 1.25, first, second) && first == initial && second == initial,
        "Reversed thermal gradient reverses the counts");
    requireSimulationCondition(
        failures, conductHeat(1100., 1100., 6., 1.e15, first, second) && first == initial && second == initial,
        "A long isothermal contact transfers nothing");
    first = std::numeric_limits<world::QuantityCount>::max();
    requireSimulationCondition(failures,
                               !conductHeat(0., 1., 1., 1., first, second) &&
                                   first == std::numeric_limits<world::QuantityCount>::max() && second == initial,
                               "An unrepresentable transfer leaves both stocks untouched");
}

void checkRadiation(int& failures) {
    // Construct the incoming energy from a desired final temperature, independently of the solver.
    // The middle temperature is halfway between the measured-fit endpoints at zero pressure.
    constexpr double sigma = 5.670374419e-8;
    for (double temperature : {300., 1393.81061, 1704.153805, 2014.497, 3600.}) {
        const double melt = std::clamp((temperature - 1393.81061) / 620.68639, 0., 1.);
        const double stored = 2. * (1000. * temperature + 400000. * melt);
        for (double exposure : {1.e-5, 2., 1.e12}) {
            const double radiation = sigma * std::pow(temperature, 4.) * exposure;
            world::QuantityCount available{};
            world::QuantityCount emitted{};
            const bool valid = world::quantizeHeat(stored + radiation, available) &&
                               radiateHeat(world::makeBalance(2., 0.)->mass, exposure, available, emitted);
            requireSimulationCondition(failures, valid, "Finite positive input admits one radiative solution");
            if (!valid) {
                continue;
            }
            const auto context = std::format("2 kg at {} K, {} m² s", temperature, exposure);
            // Bound binary64 rounding in the polynomial, phase inversion and one count on each side.
            const auto check = [&](world::QuantityCount counts, double expected, const char* term) {
                requireSimulationNear(failures, (context + term).c_str(),
                                      world::internalEnergyJoules({.internalEnergy = counts}), expected,
                                      64. * std::numeric_limits<double>::epsilon() * expected + 0x1p-31, "J");
            };
            check(available - emitted, stored, " retained");
            check(emitted, radiation, " emitted");
        }
    }
}

void checkHistory(int& failures) {
    for (double sign : {-1., 1.}) {
        world::QuantityCount counts{};
        requireSimulationCondition(failures,
                                   world::quantizeHeat(sign * 0x1p-33, counts) && counts == 0 &&
                                       world::quantizeHeat(sign * 3 * 0x1p-33, counts) &&
                                       counts == (sign < 0 ? -2 : 2) &&
                                       world::quantizeHeat(sign * 5 * 0x1p-33, counts) &&
                                       counts == (sign < 0 ? -2 : 2) && !world::quantizeHeat(sign * 0x1p96, counts) &&
                                       !world::quantizeHeat(sign * std::numeric_limits<double>::infinity(), counts),
                                   "Pair flux rounds to even at half-count ties and rejects overflow");
    }
    ThermalAmount negative{};
    requireSimulationCondition(
        failures,
        addThermalCounts(negative, -1) && thermalJoules(negative) == -0x1p-32 &&
            negative == ThermalAmount{-1, thermalCountsPerJoule - 1},
        "One negative count survives projection from a signed whole joule and positive remainder");
    ThermalAmount lowest{};
    requireSimulationCondition(failures,
                               addThermalCounts(lowest, std::numeric_limits<world::QuantityCount>::min()) &&
                                   lowest.fractionalCounts == 0 && thermalJoules(lowest) == -0x1p95,
                               "The most negative count converts to whole joules without negation");
    ThermalAmount positive{1, 0};
    const auto maximum = std::numeric_limits<world::QuantityCount>::max();
    requireSimulationCondition(
        failures, addThermalCounts(positive, -1) && positive == ThermalAmount{0, thermalCountsPerJoule - 1},
        "Borrow exactly one count");
    requireSimulationCondition(failures, addThermalCounts(positive, 1) && positive == ThermalAmount{1, 0},
                               "Normalize exactly one carry");
    ThermalAmount full{maximum, thermalCountsPerJoule - 1};
    requireSimulationCondition(failures,
                               !addThermalCounts(full, 1) && full == ThermalAmount{maximum, thermalCountsPerJoule - 1},
                               "A global energy overflow cannot partially change its budget");
    const auto horizon = chronology::planetGenerationEnd;
    requireSimulationCondition(failures,
                               validThermalInterval({}, {0., 0.125}) &&
                                   !validThermalInterval({}, nextThermalAnchor({})) &&
                                   !validThermalInterval({1.}, {1.}) &&
                                   validThermalInterval(horizon, time::advanceSimulationClock(horizon, 0.125)) &&
                                   !validThermalInterval(horizon, time::advanceSimulationClock(horizon, -0.125)),
                               "Only the containing interval admits a partial thermal continuation");
}

} // namespace

int runThermalExchangeTests() {
    int failures = 0;
    checkConduction(failures);
    checkRadiation(failures);
    checkHistory(failures);
    // Sum mass fractions times specific deposited powers from McDonough et al. (2020), Table 3.
    // The integral below uses half-life * (2^(age/half-life) - 1) / ln(2), rounded to 1e-8 J/kg.
    requireSimulationNear(failures, "Long-lived heat in a kilogram of silicate",
                          planet::radiogenicJoulesPerKilogram({}, chronology::planetGenerationEnd.epochSeconds),
                          1566902.16983277, 1.e-8, "J/kg");
    requireSimulationNear(failures, "Present heat for one second per kilogram",
                          planet::radiogenicJoulesPerKilogram(chronology::planetGenerationEnd, 1.), 4.92059755e-12,
                          1.e-26, "J/kg");
    return failures;
}

} // namespace derivean::simulation::test
