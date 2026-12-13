#include "SimulationTestSupport.hpp"
#include "lava-cooling/fn/CoolLava.hpp"

#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <tuple>

namespace derivean::simulation::test {
namespace {

using planet::coolLava;
using planet::LavaContact;

constexpr double solidus = 1393.81061;
constexpr double liquidus = 2014.497;
constexpr double radiation = 5.670374419e-8;

constexpr LavaContact sample(double initial, double ground) {
    return {1000. * initial + 400000., ground, 4.4515125158031594, 4354.7957452424707};
}

constexpr LavaContact hot = sample(2387.8535641268936, 292.5768648710157);
constexpr LavaContact marginal = sample(1395.371898372193, 281.20728485059237);
constexpr LavaContact intermediate = sample(1534.7443151250125, 292.5097011820129);

double excessFlux(double temperature, double ground) {
    return radiation * (std::pow(temperature, 4) - std::pow(ground, 4));
}

void checkLimits(int& failures) {
    constexpr double infinity = std::numeric_limits<double>::infinity();
    constexpr double unknown = std::numeric_limits<double>::quiet_NaN();
    for (const double invalid : {-1., infinity, unknown}) {
        const auto description = std::format("Reject {} as energy, ground, conductivity, density or duration", invalid);
        requireSimulationCondition(failures,
                                   !coolLava({invalid, 300., 4., 4000.}, 1.) &&
                                       !coolLava({2.e6, invalid, 4., 4000.}, 1.) &&
                                       !coolLava({2.e6, 300., invalid, 4000.}, 1.) &&
                                       !coolLava({2.e6, 300., 4., invalid}, 1.) && !coolLava(hot, invalid),
                                   description.c_str());
    }
    requireSimulationCondition(failures,
                               !coolLava({1000. * solidus, 300., 4., 4000.}, 1.) &&
                                   !coolLava({2.e6, std::nextafter(solidus, infinity), 4., 4000.}, 1.) &&
                                   !coolLava({2.e6, 300., 0., 4000.}, 1.) && !coolLava({2.e6, 300., 4., 0.}, 1.),
                               "Require some melt, solid ground, positive conductivity and positive density");

    const auto start = coolLava(sample(1500., 300.), 0.).value();
    requireSimulationCondition(failures,
                               start.skinTemperatureKelvin == 1500. && start.roofMeters == 0. &&
                                   start.floorMeters == 0. && start.emittedJoulesPerSquareMeter == 0. &&
                                   start.conductedJoulesPerSquareMeter == 0.,
                               "An isolated liquid at 1500 K carries its full latent heat at zero seconds");
    const auto equilibrium = coolLava(sample(solidus, solidus), 360.).value();
    requireSimulationCondition(
        failures,
        equilibrium == planet::LavaCooling{.skinTemperatureKelvin = solidus, .contactTemperatureKelvin = solidus},
        "At the solidus and zero contrast S05 covers all radiation");
    constexpr auto freezing = sample(solidus, 300.);
    const auto frozen = coolLava(freezing, 360.).value();
    requireSimulationCondition(
        failures,
        frozen.floorMeters > 0. && frozen.roofMeters > 0. &&
            frozen == coolLava({27. * 262144. / 4., 300., freezing.conductivityWattsPerMeterKelvin,
                                freezing.densityKilogramsPerCubicMeter},
                               360.),
        "A tagged liquid rounded to 27 energy counts for four mass counts freezes from the solidus");
}

void checkGround(int& failures) {
    // At 1500 K the contact is below the solidus, at 4700 K above the liquidus.
    // In each case one side crosses the entire interval and the other none.
    // Equating x(x + L/c) and (contrast - x)^2 gives the crossing side's change.
    for (const double initial : {1500., 4700.}) {
        const double contrast = initial - 300.;
        const double crossing = contrast * contrast / (2. * contrast + 400.);
        const double temperature = initial == 1500. ? initial - crossing : 300. + crossing;
        const double transfer = 2. * (contrast - crossing) * std::sqrt(4. * 4000. * 1000. * 90. / std::numbers::pi);
        const LavaContact input{initial * 1000. + 400000., 300., 4., 4000.};
        const auto first = coolLava(input, 90.).value();
        const auto second = coolLava(input, 360.).value();
        const auto description = std::format("{} K separated liquid, 300 K ground at 90 s", initial);
        // Few binary64 spacings for subtraction, the square root and the contact solve.
        requireSimulationNear(failures, description.c_str(), first.contactTemperatureKelvin, temperature, 3.e-12, "K");
        requireSimulationNear(failures, description.c_str(), first.conductedJoulesPerSquareMeter, transfer,
                              5.e-15 * transfer, "J/m²");
        requireSimulationNear(failures, "Additional conduction between 90 and 360 s",
                              second.conductedJoulesPerSquareMeter - first.conductedJoulesPerSquareMeter, transfer,
                              1.e-14 * transfer, "J/m²");
        requireSimulationCondition(failures,
                                   (first.floorMeters > 0.) == (temperature < solidus) &&
                                       first.contactTemperatureKelvin == second.contactTemperatureKelvin,
                                   description.c_str());
    }
}

void checkPartialMelting(int& failures) {
    // At 42/9765 both sides end within the same melting interval.
    // Their latent contributions are complementary, so the quadratic terms cancel.
    const double initial = hot.specificEnergyJoulesPerKilogram / 1000. - 400.;
    const double contrast = initial - hot.groundTemperatureKelvin;
    const double latentSlope = 400. / (liquidus - solidus);
    const double drop =
        contrast * (contrast + latentSlope * (initial - solidus)) / (2. * contrast + 400. + latentSlope * contrast);
    const auto contact = coolLava(hot, 360.).value();
    requireSimulationNear(failures, "42/9765 partial ground melting, 360 s, binary64 roundoff",
                          contact.contactTemperatureKelvin, initial - drop, 3.e-12, "K");

    // Hold thermal effusivity fixed. At the same flux, quartering conductivity
    // quarters the conductive length. The energy-limited depth scales with 1/density.
    auto denser = marginal;
    denser.conductivityWattsPerMeterKelvin /= 4.;
    denser.densityKilogramsPerCubicMeter *= 4.;
    auto scaled = coolLava(marginal, 360.).value();
    scaled.roofMeters /= 4.;
    scaled.floorMeters /= 4.;
    requireSimulationCondition(
        failures, scaled == coolLava(denser, 360.),
        "42/876 at 360 s, same heat but quarter depth on both fronts under exact power-of-two scaling");
}

void checkRadiation(int& failures) {
    // Prescribe an effective 2200 K surface in entirely superheated liquid.
    // The constant-capacity half-space integrates to 2 sqrt(k density c t / pi) times 200 K.
    const double mean = excessFlux(2200., 300.);
    const double seconds = 4. * 4. * 4000. * 1000. * 200. * 200. / (std::numbers::pi * mean * mean);
    const auto superheated = coolLava({2800000., 300., 4., 4000.}, seconds).value();
    requireSimulationNear(failures, "2400 K to effective 2200 K over 300 K ground, binary64 roundoff",
                          superheated.emittedJoulesPerSquareMeter, seconds * mean, 5.e-15 * seconds * mean, "J/m²");
    requireSimulationCondition(failures, superheated.roofMeters == 0., "No solid skin above the liquidus");
    for (const auto& contact : {marginal, intermediate, hot}) {
        for (const double duration : {1., 60., 360.}) {
            const double step = duration * 1.e-5;
            const auto before = coolLava(contact, duration - step).value();
            const auto after = coolLava(contact, duration + step).value();
            const auto current = coolLava(contact, duration).value();
            const double derivative =
                (after.emittedJoulesPerSquareMeter - before.emittedJoulesPerSquareMeter) / (2. * step);
            const auto description =
                std::format("{} J/kg over {} K ground, {} s", contact.specificEnergyJoulesPerKilogram,
                            contact.groundTemperatureKelvin, duration);
            // Centred difference truncation O(1e-10) plus cancellation of two nearby energies.
            requireSimulationNear(failures, description.c_str(),
                                  excessFlux(current.skinTemperatureKelvin, contact.groundTemperatureKelvin),
                                  derivative, derivative * 2.e-9, "W/m²");
        }
    }
}

void checkAgainstColumns(int& failures) {
    // Independent 0.25 m lava / 0.25 m rock enthalpy columns at 360 s.
    // 0.25 -> 0.125 mm changes heat by < 0.001 MJ/m² and depths by <= 0.125 mm.
    // These wider model tolerances exercise both heat paths (10%), skin (3%)
    // and linear front estimates (20% plus 1 mm for a newly formed crust).
    for (const auto& [location, input, emission, conduction, skin, roof, floor] :
         std::array{std::tuple{"42/9765", hot, 102.49008, 104.81798, 1345.074, 1.125, 0.},
                    std::tuple{"42/876", marginal, 41.27557, 64.27537, 1107.734, 17.625, 24.375},
                    std::tuple{"47/8024", intermediate, 49.70511, 70.04818, 1152.168, 11.875, 17.5}}) {
        const auto cooling = coolLava(input, 360.).value();
        const auto description = std::format("{} at 360 s", location);
        requireSimulationNear(failures, description.c_str(), cooling.emittedJoulesPerSquareMeter * 1.e-6, emission,
                              0.1 * emission, "MJ/m² emitted");
        requireSimulationNear(failures, description.c_str(), cooling.conductedJoulesPerSquareMeter * 1.e-6, conduction,
                              0.1 * conduction, "MJ/m² conducted");
        requireSimulationNear(failures, description.c_str(), cooling.skinTemperatureKelvin, skin, 0.03 * skin, "K");
        requireSimulationNear(failures, description.c_str(), cooling.roofMeters * 1000., roof, 1. + 0.2 * roof,
                              "mm roof");
        requireSimulationNear(failures, description.c_str(), cooling.floorMeters * 1000., floor, 1. + 0.2 * floor,
                              "mm floor");
        const auto required = [&](double depth, double temperature) {
            return input.densityKilogramsPerCubicMeter * depth *
                   (input.specificEnergyJoulesPerKilogram - 500. * (temperature + solidus));
        };
        // Include sensible cooling of the whole frozen profile. Allow roundoff in both volume and energy.
        requireSimulationCondition(failures,
                                   required(cooling.roofMeters, cooling.skinTemperatureKelvin) <=
                                           cooling.emittedJoulesPerSquareMeter * (1. + 5.e-15) &&
                                       required(cooling.floorMeters, cooling.contactTemperatureKelvin) <=
                                           cooling.conductedJoulesPerSquareMeter * (1. + 5.e-15) &&
                                       (cooling.floorMeters > 0.) == (floor > 0.),
                                   description.c_str());
    }
}

void checkPhaseCrossings(int& failures) {
    // At the first crystal and at full freezing with zero superheat,
    // respectively, mean energy deficits are c*drop/2 and (c*drop + L)/2.
    for (const auto& [contact, boundary, latentKelvin] :
         std::array{std::tuple{hot, liquidus, 0.}, std::tuple{intermediate, solidus, 400.}}) {
        const double drop = contact.specificEnergyJoulesPerKilogram / 1000. - 400. - boundary;
        const double flux = excessFlux(boundary, contact.groundTemperatureKelvin);
        const double crossing = 4000. * contact.densityKilogramsPerCubicMeter *
                                contact.conductivityWattsPerMeterKelvin * drop * (drop + latentKelvin) /
                                (std::numbers::pi * flux * flux);
        const auto before = coolLava(contact, crossing * (1. - 1.e-8)).value();
        const auto after = coolLava(contact, crossing * (1. + 1.e-8)).value();
        const auto description = std::format("Effective surface crosses {} K at {} s", boundary, crossing);
        // Over 2e-8 relative time the diffusion length changes by 1e-8.
        // Allow 1e-7 relative temperature and 1e-7 m to expose finite jumps.
        requireSimulationNear(failures, description.c_str(), after.skinTemperatureKelvin, before.skinTemperatureKelvin,
                              1.e-7 * boundary, "K");
        requireSimulationNear(failures, description.c_str(), after.roofMeters, before.roofMeters, 1.e-7, "m");
        requireSimulationCondition(failures,
                                   after.skinTemperatureKelvin <= before.skinTemperatureKelvin &&
                                       after.roofMeters >= before.roofMeters,
                                   description.c_str());
    }
}

} // namespace

int runLavaCoolingTests() {
    int failures = 0;
    checkLimits(failures);
    checkGround(failures);
    checkPartialMelting(failures);
    checkRadiation(failures);
    checkPhaseCrossings(failures);
    checkAgainstColumns(failures);
    return failures;
}

} // namespace derivean::simulation::test
