#include "SimulationTestSupport.hpp"
#include "magma-outlet/fn/MagmaOutlets.hpp"
#include "magma-outlet/fn/SurfaceHost.hpp"
#include "thermal-evolution/fn/ConductionLimit.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <cmath>
#include <format>
#include <numbers>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::test {
namespace {

using world::MagmaAmount;
using world::QuantityCount;

// The fixtures use at most 26,214,400 mass counts. All products fit directly.
// Round exact positive ratios to nearest, ties to even.
constexpr QuantityCount nearestCount(QuantityCount numerator, QuantityCount denominator) {
    const auto whole = numerator / denominator;
    const auto twiceRemainder = 2 * (numerator % denominator);
    return whole + (twiceRemainder > denominator || (twiceRemainder == denominator && whole % 2));
}

// Solve for the solid complement. Losing a fraction of the segregate releases
// that fraction of L + c(T_liquidus - T_solidus) as both phases cool together.
// Charge latent heat only to liquid, then leave the solid its share of sensible heat.
constexpr MagmaAmount afterFreezing(MagmaAmount initial, QuantityCount heatLost, QuantityCount frozenNumerator,
                                    QuantityCount frozenDenominator) {
    const auto frozen = nearestCount(initial.mass * frozenNumerator, frozenDenominator);
    const auto liquid = initial.mass - frozen;
    const auto retained = initial.internalEnergy - heatLost;
    const auto latent = nearestCount(liquid * 400'000, 262'144);
    return {liquid, latent + nearestCount((retained - latent) * liquid, initial.mass)};
}

std::string counts(MagmaAmount amount) {
    return std::format("({:.0f} mass, {:.0f} energy) counts", world::wholeUnits(amount.mass),
                       world::wholeUnits(amount.internalEnergy));
}

void checkExposure(int& failures, MagmaAmount batch, double wallKelvin, double seconds, MagmaAmount expected) {
    const auto context = std::format("{} at 2 m, {} K wall, {} s", counts(batch), wallKelvin, seconds);
    world::MagmaInventory magma;
    magma.outlets.push_back({0, 0, {1., 0., 0.}, 0., 2., batch});
    magma.byCell.push_back({batch, batch});
    const auto opening = magma;

    // Low bits of the host are invisible in its binary64 projection.
    constexpr QuantityCount rockMass = (world::UnsignedCount{64} << static_cast<unsigned>(world::massFractionBits)) + 1;
    const QuantityCount rockEnergy = std::llround(64. * 1000. * wallKelvin * 0x1p32) + 1;
    planet::SilicateColumnState columns;
    columns.heightMeters = {0.};
    columns.massCounts = {rockMass + batch.mass};
    columns.massKilograms = {world::massKilograms({.mass = columns.massCounts.front()})};
    columns.energyCounts = {rockEnergy + batch.internalEnergy};
    columns.temperatureKelvin = {wallKelvin};
    columns.conductivityWattsPerMeterKelvin = 4.;
    const auto full = columns;
    requireSimulationCondition(failures,
                               planet::reserveMagmaOutlets(columns, magma) && magma == opening &&
                                   columns.massCounts.front() == rockMass && columns.energyCounts.front() == rockEnergy,
                               (context + " | isolate the opening liquid exactly").c_str());
    const bool released = planet::releaseMagmaOutlets(columns, magma, 1, 4000., seconds);
    requireSimulationCondition(failures,
                               released && columns.massCounts == full.massCounts &&
                                   columns.energyCounts == full.energyCounts &&
                                   columns.massKilograms == full.massKilograms && magma.byCell == opening.byCell,
                               (context + " | restore the full stock once, preserving gross delivery").c_str());
    const auto actual = magma.outlets.empty() ? MagmaAmount{} : magma.outlets.front().liquid;
    auto survivor = opening.outlets.front();
    survivor.liquid = expected;
    requireSimulationCondition(
        failures, magma.outlets.size() == 1 && magma.outlets.front() == survivor,
        std::format("{} | expected {}, actual {}", context, counts(expected), counts(actual)).c_str());
    requireSimulationCondition(failures,
                               planet::reserveMagmaOutlets(columns, magma) &&
                                   columns.massCounts.front() == rockMass + batch.mass - actual.mass &&
                                   columns.energyCounts.front() ==
                                       rockEnergy + batch.internalEnergy - actual.internalEnergy,
                               (context + " | next reservation leaves all solid and wall heat in the host").c_str());
}

constexpr MagmaAmount segregate{262'144, 2'000'000}; // 2^-32 kg, one energy count per J/kg, 1600 K.

void checkFirstHeatCount(int& failures) {
    // At 400 K the secant is 4000/3 J/(kg K), diffusivity 7.5e-7 m²/s.
    // The two edges of the 2 m sheet lose sqrt(1,920,000 t / pi) counts
    // (Delaney, 1986, eqs. 5–7, 12, integrated as in docs/architecture.md). Even at 100 s the exponential tail is below
    // binary64 range. At 0 Pa the heat down to solidus is 606189.39 J/kg.
    for (double seconds : {100., 1., 0.01, 0.0001, 0.00001}) {
        const QuantityCount lost = std::llround(std::sqrt(1'920'000. * seconds / std::numbers::pi));
        checkExposure(failures, segregate, 400., seconds, afterFreezing(segregate, lost, 100 * lost, 60'618'939));
    }

    // One count freezes only 0.43245 mass counts. The half-count threshold
    // is pi / 7,680,000 s, between 0.40 and 0.42 microseconds.
    constexpr MagmaAmount firstLoss{262'144, 1'999'999};
    checkExposure(failures, segregate, 400., 2.e-6, firstLoss);
    checkExposure(failures, segregate, 400., 4.2e-7, firstLoss);
    checkExposure(failures, segregate, 400., 4.e-7, segregate);
    checkExposure(failures, segregate, 400., 1.e-12, segregate);
    checkExposure(failures, segregate, 400., 0., segregate);
}

void checkSolidusLimit(int& failures) {
    // 100 energy counts per J/kg. Keep the wall 1000 K colder so the secant
    // stays at 1400 J/(kg K). At this time both edges together remove exactly
    // 40 kJ/kg to count precision (sheet argument 35/sqrt(pi), tail < 1e-168).
    constexpr double seconds = std::numbers::pi * 40'000. * 40'000. / 1'400'000.;
    constexpr QuantityCount mass = 26'214'400;
    constexpr QuantityCount loss = 4'000'000;
    constexpr QuantityCount atSolidus = 179'381'061; // c * 1393.81061 K + L
    for (int sensibleCounts : {1'000'000, 10'000, 100, 1}) {
        const MagmaAmount batch{mass, atSolidus + sensibleCounts};
        const double wallKelvin = 393.81061 + sensibleCounts / 100'000.;
        checkExposure(failures, batch, wallKelvin, seconds,
                      afterFreezing(batch, loss, loss, 40'000'000 + sensibleCounts));
    }
    // Isothermal freezing releases only L. Exactly one tenth solidifies.
    checkExposure(failures, {mass, atSolidus}, 393.81061, seconds, {23'592'960, 161'442'955});

    // With only two energy counts per J/kg the same initial energy rounds
    // down from 3587621.22 counts. The inferred temperature is 0.00011 K
    // below solidus. The interval still has zero width and loses 80000 counts.
    checkExposure(failures, {524'288, 3'587'621}, 393.8105, seconds, {471'859, 3'228'858});

    // Start 20 or 50 K above the original liquidus (2014.497 K). Only
    // the first sheet crosses it, with half the loss left for freezing.
    constexpr MagmaAmount crossing{mass, 243'449'700};
    checkExposure(failures, crossing, 1034.497, seconds, afterFreezing(crossing, loss, 2'000'000, 102'068'639));
    checkExposure(failures, {mass, 246'449'700}, 1064.497, seconds, {mass, 242'449'700});
}

void checkConductingMass(int& failures) {
    constexpr QuantityCount kilogram = world::UnsignedCount{1} << static_cast<unsigned>(world::massFractionBits);
    constexpr QuantityCount joule = world::UnsignedCount{1} << static_cast<unsigned>(world::internalEnergyFractionBits);
    planet::SilicateColumnState columns;
    columns.heightMeters = {0.};
    columns.massCounts = {32 * kilogram, 32 * kilogram};
    columns.massKilograms = {32., 32.};
    columns.energyCounts = {60'000'000 * joule, 60'000'000 * joule};
    columns.conductivityWattsPerMeterKelvin = 4.;
    world::MagmaInventory magma;
    magma.outlets.push_back({0, 0, {1., 0., 0.}, 0., 1., {8 * kilogram, 21'600'000 * joule}});
    const auto single = planet::surfaceHostStocks(columns, magma.outlets);
    requireSimulationCondition(failures, single && planet::hostSpecificEnergy(columns, *single, 0) == 1'600'000.,
                               "The closing wall excludes the held 21.6 MJ from the full 60 MJ");
    auto multiple = magma.outlets;
    multiple.push_back({0, 1, {0., 1., 0.}, 0., 1., {4 * kilogram, 8'400'000 * joule}});
    const auto pair = planet::surfaceHostStocks(columns, multiple);
    requireSimulationCondition(failures,
                               pair && planet::hostSpecificEnergy(columns, *pair, 0) == 1'500'000. &&
                                   columns.massCounts.back() == 32 * kilogram &&
                                   columns.energyCounts.back() == 60'000'000 * joule,
                               "Two outlets leave 30 MJ in 20 kg without changing the bulk used for geometry");
    multiple.back().liquid.mass = 24 * kilogram;
    requireSimulationCondition(failures, !planet::surfaceHostStocks(columns, multiple),
                               "Combined outlet claims cannot exhaust the wall");
    // At 2^48 s, k = 4 and unit face weight, A/d = 24000 / 2^50 m
    // consumes exactly the sensible capacity of the remaining 24 kg.
    const auto accepted = [&](double requirement) {
        const planet::ThermalContact face{0, 1, 0, 1, requirement * 0x1p-50, 0., 0.};
        auto stock = columns;
        std::vector<double> requirements;
        return planet::prepareConduction(stock, magma, std::span(&face, 1), requirements) &&
               stock.massKilograms.back() == 24.;
    };
    requireSimulationCondition(failures, accepted(24'000.), "24 kg conducting rock accepts exactly 24000 J/K");
    requireSimulationCondition(failures, !accepted(std::nextafter(24'000., 32'000.)),
                               "The first representable requirement above 24000 J/K exceeds the 24 kg host capacity");
    requireSimulationCondition(failures, !accepted(32'000.), "An 8 kg outlet cannot supply the missing 8000 J/K");
}

void checkWallTemperature(int& failures) {
    // Both endpoints are inside the freezing interval for this segregate.
    // The secant is 1000 + 400000 / (1600 - 1393.81061) = 2939.964 J/(kg K).
    // For 1 K of contrast over 100 s this gives sqrt(293.9964 / pi) = 9.674 counts.
    checkExposure(failures, segregate, 1599., 100., afterFreezing(segregate, 10, 1'000, 60'618'939));
    // A bulk inversion of 2 MJ/kg would give 1762.439 K and cool against
    // a 1700 K wall, although the isolated liquid is already colder.
    for (double wallKelvin : {1600., 1700., 2100.}) {
        checkExposure(failures, segregate, wallKelvin, 100., segregate);
    }
}

} // namespace

int runMagmaFractionTests() {
    int failures{};
    checkFirstHeatCount(failures);
    checkSolidusLimit(failures);
    checkWallTemperature(failures);
    checkConductingMass(failures);
    return failures;
}

} // namespace derivean::simulation::test
