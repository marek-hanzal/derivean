#include "SimulationTestSupport.hpp"
#include "silicate-sample/fn/SampleSilicate.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Placement.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-material/fn/Inventory.hpp"

#include <array>
#include <cmath>
#include <limits>

namespace derivean::simulation::test {
namespace {

using planet::sampleSilicate;
using planet::SilicateThermalState;
constexpr world::VolumeAddress center{world::centerBlock, {1, 1, 1}};
constexpr std::array axes{world::Vector3Double{1., 0., 0.}, world::Vector3Double{0., 1., 0.},
                          world::Vector3Double{0., 0., 1.}};

world::MaterialInventory makeStock() {
    const auto grid = world::buildWorldGrid(3, std::array{100., 200.}, 200.);
    // The catalog and recipe indices deliberately differ.
    return world::makeInventory(grid, {{{"silicate", 1}, "dry"}, {{"metal", 1}, "metal"}, {{"silicate", 2}, "unknown"}},
                                {{{{"other", 1.}}}, {{{"silicate", 1.}}}, {{{"silicate", .9}, {"metal", .1}}}},
                                {"assembly"})
        .value();
}

world::MaterialContribution portion(double massKilograms, double energyJoules) {
    return {{"silicate", 1}, {world::makeBalance(massKilograms, energyJoules).value(), 1, 0, center}};
}

auto contrastingPortions() {
    // At 0 Pa the 0.5 MJ/kg solid is at 500 K and the 4.5 MJ/kg liquid at 4100 K.
    return std::array{portion(1., 500'000.), portion(3., 13'500'000.)};
}

void checkAtZeroPressure(int& failures, const char* inputs, const std::optional<SilicateThermalState>& reading,
                         double temperatureKelvin, double meltMassFraction) {
    requireSimulationCondition(failures, reading.has_value(), inputs);
    if (!reading) {
        return;
    }
    // Allow binary64 rounding in the two support volumes, density ratio and interpolation.
    constexpr double tolerance = 32. * std::numeric_limits<double>::epsilon();
    requireSimulationNear(failures, inputs, reading->temperatureKelvin, temperatureKelvin,
                          tolerance * temperatureKelvin, "K");
    requireSimulationNear(failures, inputs, reading->meltMassFraction, meltMassFraction, tolerance, "kg/kg");
}

void checkCommonSupport(int& failures) {
    auto mixed = makeStock();
    auto uniform = makeStock();
    const auto pair = contrastingPortions();
    const auto single = portion(4., 14'000'000.);
    requireSimulationCondition(failures,
                               world::assignMaterial(mixed, center, pair, true) &&
                                   world::assignMaterial(uniform, center, std::array{single}),
                               "Assemble two inventories with 4 kg and 14 MJ each");
    const auto view = world::materialAt(mixed, center);
    const auto point = world::materialAtPoint(mixed, {});
    const auto homogeneous = world::materialAt(uniform, center);
    const auto homogeneousPoint = world::materialAtPoint(uniform, {});
    checkAtZeroPressure(failures, "1 kg solid + 3 kg liquid, whole volume", sampleSilicate(view, 0.), 3200., .75);
    checkAtZeroPressure(failures, "1 kg solid + 3 kg liquid, shared point", sampleSilicate(mixed, point, 0.), 3200.,
                        .75);
    checkAtZeroPressure(failures, "4 kg at 3.5 MJ/kg, whole volume", sampleSilicate(homogeneous, 0.), 3100., 1.);
    checkAtZeroPressure(failures, "4 kg at 3.5 MJ/kg, point", sampleSilicate(uniform, homogeneousPoint, 0.), 3100., 1.);

    const auto direct = planet::silicateThermalState(3'500'000., 36.e9);
    const auto exact = [&](const std::optional<SilicateThermalState>& reading) {
        return direct && reading && reading->temperatureKelvin == direct->temperatureKelvin &&
               reading->meltMassFraction == direct->meltMassFraction && reading->solidusKelvin == 2800. &&
               reading->liquidusKelvin == 3850.;
    };
    requireSimulationCondition(
        failures, exact(sampleSilicate(homogeneous, 36.e9)) && exact(sampleSilicate(uniform, homogeneousPoint, 36.e9)),
        "One portion at 36 GPa retains the exact thermal reading on both paths");
    requireSimulationCondition(failures, !sampleSilicate(view, -1.) && !sampleSilicate(mixed, point, 140.e9 + 1.),
                               "Out-of-range pressure invalidates the entire reading");
    requireSimulationCondition(failures,
                               view.portions.size() == 2 && homogeneous.portions.size() == 1 &&
                                   view.portions[0].balance == pair[0].portion.balance &&
                                   view.portions[1].balance == pair[1].portion.balance &&
                                   homogeneous.portions[0].balance == single.portion.balance,
                               "Sampling preserves every balance count");
}

void checkLocalSupport(int& failures) {
    auto inventory = makeStock();
    requireSimulationCondition(failures, world::assignMaterial(inventory, center, contrastingPortions()),
                               "Two separate portions awaiting placement");
    requireSimulationCondition(failures,
                               !sampleSilicate(world::materialAt(inventory, center), 0.) &&
                                   !sampleSilicate(inventory, world::materialAtPoint(inventory, {}), 0.),
                               "No reading for unlocated portions");
    const world::MaterialLayout layout{
        {}, axes, {}, {{{-.5, 0., 0.}, 1., {{0}}}, {{.5, 0., 0.}, 1., {{0, 1}}}, {{2., 0., 0.}, 2., {{1}}}}};
    requireSimulationCondition(failures, world::assignLayout(inventory, center, layout),
                               "Place the shared cubic metre between two single-owner patches");
    const auto at = [&](double coordinateMeters) {
        return sampleSilicate(inventory, world::materialAtPoint(inventory, {coordinateMeters, 0., 0.}), 0.);
    };
    // Supports are 1 + 1 and 1 + 8 m³. Local densities 1/2 and 3/9 kg/m³ give weights 3/5 and 2/5.
    checkAtZeroPressure(failures, "Cold left patch at -1 m", at(-1.), 500., 0.);
    checkAtZeroPressure(failures, "Shared lower wall at 0 m", at(0.), 1940., .4);
    checkAtZeroPressure(failures, "Shared patch just below 1 m", at(std::nextafter(1., 0.)), 1940., .4);
    checkAtZeroPressure(failures, "Hot right patch at 1 m", at(1.), 4100., 1.);
    requireSimulationCondition(failures, !at(3.) && !at(std::nextafter(-1., -2.)),
                               "Both outer edges open onto empty background");
}

void checkCoverage(int& failures) {
    const auto absent = [&](const world::MaterialInventory& inventory, const char* description) {
        requireSimulationCondition(failures,
                                   !sampleSilicate(world::materialAt(inventory, center), 0.) &&
                                       !sampleSilicate(inventory, world::materialAtPoint(inventory, {}), 0.),
                                   description);
    };
    auto empty = makeStock();
    absent(empty, "Missing stock has no reading");
    requireSimulationCondition(failures, world::assignMaterial(empty, center, {}), "Declare empty root");
    absent(empty, "Empty space has no reading");

    const world::MovingPart moving{{portion(3., 13'500'000.)}, {{}, axes, {}, {{{}, 1., {{0}}}}}, {}, {}};
    requireSimulationCondition(failures, world::assignPart(empty, {1, 1}, moving), "Place a moving owner in the void");
    checkAtZeroPressure(failures, "Moving portion in empty root",
                        sampleSilicate(empty, world::materialAtPoint(empty, {}), 0.), 4100., 1.);

    const auto reject = [&](const world::MaterialContribution& other, const char* description) {
        auto stock = makeStock();
        const std::array contributions{portion(1., 500'000.), other};
        requireSimulationCondition(failures, world::assignMaterial(stock, center, contributions, true),
                                   "Assemble a mixture with one unsupported portion");
        absent(stock, description);
    };
    auto unknown = portion(3., 13'500'000.);
    unknown.portion.composition = 0;
    reject(unknown, "Unknown recipe invalidates both readings");
    unknown.portion.composition = 2;
    reject(unknown, "Non-pure mixture has no dry silicate reading");
    unknown.portion.composition = 1;
    unknown.identity.version = 2;
    reject(unknown, "Unrecognized silicate version");
    unknown.identity = {"metal", 1};
    reject(unknown, "Silicate recipe cannot turn a metal identity into silicate");
    reject(portion(1., -1.), "A negative portion energy cannot hide in a positive total");
    unknown.portion.composition = empty.compositions.size();
    requireSimulationCondition(failures, !planet::isDrySilicate(empty, {"silicate", 1}, unknown.portion),
                               "Missing recipe index has no match");
}

} // namespace

int runSilicateSampleTests() {
    int failures = 0;
    checkCommonSupport(failures);
    checkLocalSupport(failures);
    checkCoverage(failures);
    return failures;
}

} // namespace derivean::simulation::test
