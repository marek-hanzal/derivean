#include "SimulationTestSupport.hpp"
#include "magma-source/fn/SeparateMagma.hpp"
#include "world-balance/fn/Encoding.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <format>
#include <limits>
#include <string>

namespace derivean::simulation::test {
namespace {

using planet::separateMagma;
using planet::takeMagma;
using world::MagmaAmount;
using world::QuantityCount;

constexpr QuantityCount powerOfTwo(unsigned exponent) {
    return static_cast<QuantityCount>(world::UnsignedCount{1} << exponent);
}

std::string describe(MagmaAmount amount) {
    return std::format("0x{} mass counts, 0x{} energy counts", world::encodeCount(amount.mass),
                       world::encodeCount(amount.internalEnergy));
}

void checkAmount(int& failures, const std::string& context, MagmaAmount actual, MagmaAmount expected) {
    const auto details = std::format("{} | expected {}, actual {}", context, describe(expected), describe(actual));
    requireSimulationCondition(failures, actual == expected, details.c_str());
}

void checkPhaseBoundaries(int& failures) {
    // At 36 GPa, 2800 K and 3850 K bound the melting interval. For a kilogram
    // halfway through it, 3325 kJ warms both phases and 200 kJ melts half.
    constexpr auto kilogram = powerOfTwo(50);
    constexpr auto joule = powerOfTwo(32);
    constexpr MagmaAmount mixture{kilogram, 3'525'000 * joule};
    const auto source = separateMagma(mixture, 36.e9).value();
    requireSimulationCondition(
        failures, source.temperatureKelvin == 3325. && source.solidusKelvin == 2800. && source.meltMassFraction == 0.5,
        "36 GPa, 3.525 MJ/kg gives 3325 K, solidus 2800 K and 0.5 kg/kg melt");
    const auto liquid = source.liquid;
    checkAmount(failures, "Half a kilogram of liquid at 3325 K", liquid, {kilogram / 2, 1'862'500 * joule});
    checkAmount(failures, "Solid complement at 3325 K",
                {mixture.mass - liquid.mass, mixture.internalEnergy - liquid.internalEnergy},
                {kilogram / 2, 1'662'500 * joule});
    checkAmount(failures, "Exactly at onset, 36 GPa",
                separateMagma({kilogram, 2'800'000 * joule}, 36.e9).value().liquid, {});
    constexpr MagmaAmount complete{kilogram, 4'250'000 * joule};
    checkAmount(failures, "Exactly at completion, 36 GPa", separateMagma(complete, 36.e9).value().liquid, complete);
    checkAmount(failures, "Same mixture at 0 Pa", separateMagma(mixture, 0.).value().liquid, mixture);
    checkAmount(failures, "Same mixture at 140 GPa", separateMagma(mixture, 140.e9).value().liquid, {});
    checkAmount(failures, "Solid at zero energy", separateMagma({kilogram, 0}, 0.).value().liquid, {});
}

void checkSourceCounts(int& failures) {
    const auto check = [&](MagmaAmount retained, double pressure, MagmaAmount expected) {
        const auto context = std::format("Source {} at {} Pa", describe(retained), pressure);
        checkAmount(failures, context, separateMagma(retained, pressure).value().liquid, expected);
    };
    check({}, 36.e9, {});
    // One mass count either stays or leaves with every energy count.
    check({1, 7}, 0., {});
    check({1, 8}, 0., {1, 8});
    // One liquid count holds two latent counts. Round 5.5 up and 6.5 down.
    check({2, 13}, 0., {1, 8});
    check({2, 15}, 0., {1, 8});
    // The latent counts round from 1562.5 and 4687.5 to 1562 and 4688.
    check({2048, 27538}, 36.e9, {1024, 14550});
    check({6144, 82616}, 36.e9, {3072, 43652});

    // At 2^100 mass counts the phase fraction still rounds to exactly one half.
    // The low mass bits resolve opposing ties. Integer division of the sensible
    // remainder shifts the ideal half-stock energy by -6 and +8 counts.
    constexpr auto mass = powerOfTwo(100);
    constexpr auto energy = 3'525'000 * powerOfTwo(82);
    constexpr auto halfLiquidEnergy = 3'725'000 * powerOfTwo(81);
    check({mass + 1, energy + 1}, 36.e9, {mass / 2, halfLiquidEnergy - 6});
    check({mass + 3, energy + 1}, 36.e9, {mass / 2 + 2, halfLiquidEnergy + 8});
    // One binary64 step above onset at 36 GPa gives a fraction below 2^-51.
    check({powerOfTwo(49), 2'800'000 * powerOfTwo(31) + 1}, 36.e9, {});
}

void checkPartialMelting(int& failures) {
    // Seed 42, cell 264, 2608857088 to 2617245696 s. Exact radial face
    // and retained stock after withdrawals in the S13 balance study.
    // Independent integer fractions give 0.35381749791678402 kg/kg and
    // round mass, latent heat and the sensible share separately.
    constexpr QuantityCount block = 1'000'000'000'000'000'000;
    constexpr double pressurePascals = 10'706'013'002.247566;
    constexpr MagmaAmount face{3'881 * block + 74'564'769'786'363'904, 35'745 * block + 713'293'843'448'816'636};
    constexpr MagmaAmount extracted{1'373 * block + 192'091'735'317'327'689, 14'001 * block + 421'091'195'326'696'923};
    const auto source = separateMagma(face, pressurePascals).value();
    checkAmount(failures, "42/264 radial face", source.liquid, extracted);
    constexpr MagmaAmount retained{66'506'047'121'386'847 * block + 839'149'728'247'586'140,
                                   612'538'113'616'209'613 * block + 979'914'785'995'106'089};
    constexpr MagmaAmount available{23'531'003'188'824'830 * block + 798'806'185'715'853'659,
                                    239'928'183'629'899'106 * block + 195'088'364'870'552'441};
    checkAmount(failures, "42/264 retained layer 2", separateMagma(retained, pressurePascals).value().liquid,
                available);
    // Two binary64 steps at about 2.5 MJ/kg allow projection of each count ratio.
    const auto liquid = source.liquid;
    requireSimulationNear(failures, "42/264 liquid",
                          world::specificEnergyJoulesPerKilogram(liquid.internalEnergy, liquid.mass),
                          2'672'887.9030260064, 1.e-9, "J/kg");
    requireSimulationNear(
        failures, "42/264 solid",
        world::specificEnergyJoulesPerKilogram(face.internalEnergy - liquid.internalEnergy, face.mass - liquid.mass),
        2'272'887.9030260064, 1.e-9, "J/kg");
    checkAmount(failures, "42/264 one third rounded down in mass", takeMagma(liquid, liquid.mass / 3).value(),
                {457 * block + 730'697'245'105'775'896, 4'667 * block + 140'363'731'775'565'638});
}

void checkWithdrawals(int& failures) {
    checkAmount(failures, "Exhausted stock", takeMagma({}, 0).value(), {});
    constexpr MagmaAmount liquid{3, 32};
    checkAmount(failures, "Zero prefix", takeMagma(liquid, 0).value(), {});
    checkAmount(failures, "First of three paths", takeMagma(liquid, 1).value(), {1, 11});
    checkAmount(failures, "First two paths", takeMagma(liquid, 2).value(), {2, 21});
    checkAmount(failures, "All paths", takeMagma(liquid, 3).value(), liquid);
    checkAmount(failures, "Round 10.5 counts down", takeMagma({2, 21}, 1).value(), {1, 10});
    checkAmount(failures, "Round 11.5 counts up", takeMagma({2, 23}, 1).value(), {1, 12});
    constexpr auto maximum = std::numeric_limits<QuantityCount>::max();
    checkAmount(failures, "Half of the maximum energy with a wide numerator",
                takeMagma({maximum - 1, maximum}, maximum / 2).value(), {maximum / 2, maximum / 2 + 1});
    checkAmount(failures, "Full withdrawal near overflow", takeMagma({1, maximum}, 1).value(), {1, maximum});
    constexpr auto minimum = std::numeric_limits<QuantityCount>::min();
    requireSimulationCondition(failures, !takeMagma({}, 1) && !takeMagma(liquid, minimum) && !takeMagma(liquid, 4),
                               "Reject overdraw and negative requests without division or negation");
    requireSimulationCondition(failures, !takeMagma({2, 1}, 1) && !takeMagma({3, 1}, 2) && !takeMagma({1, 0}, 1),
                               "Reject a split that leaves nonempty liquid without energy");
    for (const MagmaAmount invalid : {MagmaAmount{0, 1}, MagmaAmount{minimum, 0}, MagmaAmount{1, minimum}}) {
        requireSimulationCondition(failures, !separateMagma(invalid, 0.) && !takeMagma(invalid, 0),
                                   ("Reject stock " + describe(invalid)).c_str());
    }
    for (const double pressure : {-1., 140.e9 + 1., std::numeric_limits<double>::quiet_NaN()}) {
        requireSimulationCondition(failures, !separateMagma(liquid, pressure) && !separateMagma({}, pressure),
                                   std::format("Reject pressure {} Pa even at zero mass", pressure).c_str());
    }
}

} // namespace

int runMagmaSourceTests() {
    int failures = 0;
    checkPhaseBoundaries(failures);
    checkSourceCounts(failures);
    checkPartialMelting(failures);
    checkWithdrawals(failures);
    return failures;
}

} // namespace derivean::simulation::test
