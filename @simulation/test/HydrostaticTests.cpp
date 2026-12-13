#include "SimulationTestSupport.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-archive/fn/InventoryCheckpoint.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-volume/fn/Volume.hpp"

#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

namespace derivean::simulation::test {
namespace {

using planet::deriveHydrostaticProfile;
using planet::sampleHydrostaticProfile;

// CODATA nominal value (docs/credits.md). Test arithmetic separately from measurement uncertainty.
constexpr double gravitationalConstant = 6.67430e-11;
constexpr double massScaleKilograms = 6. * 1024.;
constexpr double densityKilogramsPerCubicMeter = 3. * massScaleKilograms / (4. * std::numbers::pi);

world::MaterialInventory sphere(double coreMultiple, double outerMultiple) {
    // One column per panel, one Cartesian root. By symmetry the six transitions
    // share the difference between the exact sphere and cube volumes equally.
    const auto grid = world::buildWorldGrid(1, std::array{2., 3., 4., 8.}, 4.);
    auto inventory = world::makeInventory(grid, {{{"solid", 1}, "solid"}}, {{{{"solid", 1.}}}}, {"origin"}).value();
    const auto assign = [&](world::VolumeAddress address, double massKilograms) {
        const world::MaterialContribution portion{{"solid", 1},
                                                  {world::makeBalance(massKilograms, 0.).value(), 0, 0, address}};
        if (!world::assignMaterial(inventory, address, std::span{&portion, massKilograms > 0. ? 1u : 0u})) {
            throw std::runtime_error("Cannot assign the four-metre hydrostatic fixture");
        }
    };
    const double sideMeters = 2. * grid->centerHalfWidthMeters;
    const double cubeMass = coreMultiple * densityKilogramsPerCubicMeter * sideMeters * sideMeters * sideMeters;
    assign({world::centerBlock}, cubeMass);
    for (std::uint32_t panel = 0; panel < 6; ++panel) {
        assign({panel}, (8. * coreMultiple * massScaleKilograms - cubeMass) / 6.);
        assign({panel, {0, 0, 1}}, 19. * massScaleKilograms / 6.);
        assign({panel, {0, 0, 2}}, 37. * outerMultiple * massScaleKilograms / 6.);
        assign({panel, {0, 0, 3}}, 0.);
    }
    return inventory;
}

void checkSample(int& failures, const planet::HydrostaticProfile& profile, const char* model, double radiusMeters,
                 planet::HydrostaticSample expected) {
    char inputs[128];
    std::snprintf(inputs, sizeof(inputs), "%s at radius %.17g m", model, radiusMeters);
    const auto actual = sampleHydrostaticProfile(profile, radiusMeters).value();
    // Up to five occupied intervals with binary64 projections and products
    // plus the original cube split. Expected zeros must be exact.
    const auto check = [&](double measured, double reference, const char* units) {
        const double tolerance = reference == 0. ? std::numeric_limits<double>::denorm_min()
                                                 : 32. * std::numeric_limits<double>::epsilon() * reference;
        requireSimulationNear(failures, inputs, measured, reference, tolerance, units);
    };
    check(actual.enclosedMassKilograms, expected.enclosedMassKilograms, "kg");
    check(actual.gravityMetersPerSecondSquared, expected.gravityMetersPerSecondSquared, "m/s²");
    check(actual.pressurePascals, expected.pressurePascals, "Pa");
    check(actual.referenceDensityKilogramsPerCubicMeter, expected.referenceDensityKilogramsPerCubicMeter, "kg/m³");
}

void checkHomogeneousSphere(int& failures) {
    const auto profile = deriveHydrostaticProfile(sphere(1., 1.)).value();
    constexpr double massKilograms = 64. * massScaleKilograms;
    constexpr double surfaceGravity = gravitationalConstant * massKilograms / 16.;
    constexpr double centralPressure =
        3. * gravitationalConstant * massKilograms * massKilograms / (8. * std::numbers::pi * 256.);
    for (double radius : {0., 0x1p-600, 0.5, 1., 2., 2.5, 3., 3.5, 4. - 0x1p-36}) {
        const double ratio = radius / 4.;
        checkSample(failures, profile, "Homogeneous", radius,
                    {massKilograms * ratio * ratio * ratio, surfaceGravity * ratio,
                     centralPressure * (1. - ratio) * (1. + ratio), densityKilogramsPerCubicMeter});
    }
    for (double radius : {4., 5., 8.}) {
        checkSample(failures, profile, "Vacuum", radius,
                    {massKilograms, gravitationalConstant * massKilograms / (radius * radius), 0., 0.});
    }
    for (double invalid : {-1., std::nextafter(8., 9.), std::numeric_limits<double>::quiet_NaN(),
                           std::numeric_limits<double>::infinity()}) {
        requireSimulationCondition(failures, !sampleHydrostaticProfile(profile, invalid), "Reject an invalid radius");
    }
    requireSimulationCondition(failures, !sampleHydrostaticProfile({}, 1.), "An absent profile has no reading");
}

void checkLayeredSphere(int& failures, const planet::HydrostaticProfile& profile) {
    // With r in metres and mass in multiples of the fixture scale, the three
    // regions enclose 2r³, r³+8 and 3r³-46. Pressure drops follow by differencing
    // the primitives 2r², r²/2-8/r and 9r²/2+138/r, starting with P(4) = 0.
    const auto check = [&](double radius, double mass, double pressure, double density) {
        const double kilograms = massScaleKilograms * mass;
        checkSample(failures, profile, "Layered", radius,
                    {kilograms, radius == 0. ? 0. : gravitationalConstant * kilograms / (radius * radius),
                     pressure * gravitationalConstant * massScaleKilograms * densityKilogramsPerCubicMeter,
                     density * densityKilogramsPerCubicMeter});
    };
    check(0., 0., 191. / 6., 2.);
    check(1., 2., 179. / 6., 2.);
    check(2., 16., 143. / 6., 1.);
    check(2.5, 23.625, 2629. / 120., 1.);
    check(3., 35., 20., 3.);
    check(3.5, 82.625, 669. / 56., 3.);
    check(4., 146., 0., 0.);
    check(8., 146., 0., 0.);
}

void checkReferencePlanet(int& failures) {
    const auto grid = world::buildWorldGrid(10, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    const auto profile = deriveHydrostaticProfile(planet::makeInitialInventory(grid, 42).value()).value();
    // Three uniform regions with the PREM midpoint ratio and exact scenario masses.
    // Independent decimal integral for m(r) = A r³ + B, A = 4πρ/3. Subtract
    // Gρ(A r²/2 - B/r) at the endpoints of each interval. B vanishes in the core.
    constexpr double basalDensity = 4451.51251580316;
    constexpr double surfaceDensity = 4354.795745242469;
    checkSample(failures, profile, "Centre", 0., {0., 0., 328189579827.64948, 10994.902006367591});
    checkSample(failures, profile, "Core boundary", 3'480'000.,
                {1.940965e24, 10.697072515771568, 123542500352.95486, basalDensity});
    checkSample(failures, profile, "Compensation radius", 5'972'812.5,
                {5.1282560521262062e24, 9.59439649298009, 17110145255.246136, basalDensity});
    checkSample(failures, profile, "One metre below interface", 6'271'452.125,
                {5.754518579547568e24, 9.765140531389163, 4245137402.182704, basalDensity});
    checkSample(failures, profile, "Silicate interface", 6'271'453.125,
                {5.754520779704983e24, 9.765141150793626, 4245093932.536031, surfaceDensity});
    checkSample(failures, profile, "Surface", 6'371'000., {5.9722e24, 9.820302293385644, 0., 0.});
}

void checkCuts(int& failures, const world::MaterialInventory& inventory, const planet::HydrostaticProfile& profile) {
    const auto& grid = *inventory.grid;
    const double toleranceMeters = world::projectionRoundoff * grid.outerRadiusMeters;
    for (double boundary : {2., 3., 4.}) {
        for (double offset : {-2., -1., 0., 1., 2.}) {
            const double radius = boundary + offset * toleranceMeters;
            const auto sample = sampleHydrostaticProfile(profile, radius).value();
            for (const auto& direction : grid.cellDirections) {
                const auto volume = world::sampleVolume(grid, {}, direction, 4. - radius).value();
                const auto material = world::materialAt(inventory, volume.address);
                const double density =
                    material.portions.empty()
                        ? 0.
                        : world::massKilograms(material.portions.front().balance) / volume.volumeCubicMeters;
                // Include transition quadrature and spherical polygon area error.
                char inputs[128];
                std::snprintf(inputs, sizeof(inputs), "Cut %.17g m, radius %.17g m, panel %u", boundary, radius,
                              volume.address.block);
                requireSimulationNear(failures, inputs, sample.referenceDensityKilogramsPerCubicMeter, density,
                                      densityKilogramsPerCubicMeter * 1.e-12, "kg/m³");
            }
        }
    }
}

void checkWideSum(int& failures) {
    auto inventory = sphere(1., 1.);
    for (std::uint32_t panel = 0; panel < 6; ++panel) {
        for (std::uint32_t plane = 0; plane < 3; ++plane) {
            if (!world::replaceMaterial(inventory, {panel, {0, 0, plane}}, {})) {
                throw std::runtime_error("Cannot clear the wide mass control");
            }
        }
    }
    // Four contributions fill 2^128 counts exactly. The next is half a binary64
    // spacing at 2^78 kg. A single extra count breaks the tie towards the larger mass.
    const world::VolumeAddress center{world::centerBlock};
    std::vector<world::MaterialContribution> portions;
    for (double kilograms : {0x1p76, 0x1p76, 0x1p76, 0x1p76, 0x1p25, 0x1p-50}) {
        portions.push_back({{"solid", 1}, {world::makeBalance(kilograms, 0.).value(), 0, 0, center}});
    }
    if (!world::replaceMaterial(inventory, center, portions)) {
        throw std::runtime_error("Cannot assign the wide mass control");
    }
    const auto profile = deriveHydrostaticProfile(inventory).value();
    requireSimulationNear(failures, "2^128 + 2^75 + 1 mass counts, radius 2 m",
                          sampleHydrostaticProfile(profile, 2.)->enclosedMassKilograms, std::nextafter(0x1p78, 0x1p79),
                          0x1p25, "kg");
}

void checkStock(int& failures) {
    auto inventory = sphere(2., 3.);
    const auto original = deriveHydrostaticProfile(inventory).value();
    checkLayeredSphere(failures, original);
    checkCuts(failures, inventory, original);
    const world::VolumeAddress centre{world::centerBlock};
    auto& owner = world::writableBlock(inventory, centre);
    owner.portions.front().balance.mass += world::makeBalance(massScaleKilograms, 0.).value().mass;
    const auto perturbed = deriveHydrostaticProfile(inventory).value();
    checkSample(failures, perturbed, "Extra central stock", 4.,
                {147. * massScaleKilograms, gravitationalConstant * 147. * massScaleKilograms / 16., 0., 0.});
    requireSimulationCondition(failures,
                               sampleHydrostaticProfile(perturbed, 0.)->pressurePascals >
                                   sampleHydrostaticProfile(original, 0.)->pressurePascals,
                               "Extra central mass increases central pressure");
    owner.ranges.front().state = world::MaterialState::Unavailable;
    requireSimulationCondition(failures, !deriveHydrostaticProfile(inventory), "Reject a missing central owner");
    inventory = sphere(1., 1.);
    inventory.blocks[5][3].reset();
    requireSimulationCondition(failures, !deriveHydrostaticProfile(inventory), "A missing exterior is not vacuum");
    requireSimulationCondition(failures, !deriveHydrostaticProfile({}), "Reject a missing grid");
}

} // namespace

int runHydrostaticTests() {
    int failures = 0;
    checkHomogeneousSphere(failures);
    checkReferencePlanet(failures);
    checkStock(failures);
    checkWideSum(failures);
    return failures;
}

int runHydrostaticArchiveTests() {
    int failures = 0;
    auto directory = std::filesystem::current_path();
    if (directory.filename() == "@simulation") {
        directory = directory.parent_path();
    }
    directory /= ".out/simulation";
    std::filesystem::create_directories(directory);
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto path = directory / ("hydrostatics-" + std::to_string(stamp) + ".world");
    {
        const auto stored = world::saveInventory(path, sphere(2., 3.), {}, 1);
        const auto profile = deriveHydrostaticProfile(*stored).value();
        world::evictStoredBlocks(*stored);
        checkLayeredSphere(failures, profile);
        const auto residency = world::blockResidency(*stored);
        requireSimulationCondition(failures, residency.reads == 25 && residency.stored == 25 && !residency.cached,
                                   "One read per plane on assembly and no reads on sampling");
    }
    std::filesystem::remove(path);
    return failures;
}

} // namespace derivean::simulation::test
