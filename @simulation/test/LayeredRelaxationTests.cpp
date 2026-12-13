#include "SimulationTestSupport.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "isostatic-transfer/fn/IsostaticTransfer.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <cmath>
#include <format>
#include <numbers>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using namespace planet;

constexpr unsigned width = 7;
constexpr unsigned count = world::surfaceCellCount(width);
constexpr unsigned center = width * width / 2;
constexpr unsigned top = 3 * count;
constexpr double radius = planetReferenceRadiusMeters;
constexpr double wavelength = 2. * std::numbers::pi * radius / width;

// Solve the six continuity and traction conditions for the two exponential
// bases at kD=7/64 independently at 90 decimal digits. The three supplied
// coefficients are Fhh - Fhb, Fhb and Fbb - Fhb in the relief contract.
void checkPulse(int& failures, const world::WorldGrid& grid, const MantleNetwork& network, double upperViscosity,
                double lowerViscosity, double upperResponse, double common, double basalResponse) {
    constexpr double duration = 0.125;
    constexpr double loadMeters = 16.;
    const double upperDensity = network.densityKilogramsPerCubicMeter;
    const double lowerDensity = network.basalDensityKilogramsPerCubicMeter;
    const double gravity = network.gravityMetersPerSecondSquared;
    SilicateColumnState columns;
    columns.heightMeters.resize(count);
    columns.heightMeters[center] = loadMeters;
    columns.basalDisplacementsMeters.resize(count);
    MantleWorkspace workspace;
    auto& responses = workspace.responses;
    responses.resize(top, {lowerDensity, 0., lowerViscosity});
    responses.resize(4 * count, {upperDensity, 0., upperViscosity});
    if (!requestReliefTransfer(grid, network, columns, responses, duration, workspace)) {
        throw std::runtime_error("Rejected a pressure pulse under a viscous lid");
    }
    const auto face = network.edgeBySide[center][1];
    const double halfChord = std::sin(std::numbers::pi / (4. * width));
    const double geometry = std::atan(halfChord) / halfChord;
    // Expand the two-cut displacement through second order in time.
    // The largest modal exponent here is below 9e-12. Higher terms change
    // either stock by less than 1e-20 of its leading-order transfer.
    const double step = duration * radius / (2. * width * upperViscosity);
    const double surfaceWeight = upperDensity * gravity;
    const double basalWeight = (lowerDensity - upperDensity) * network.basalGravityMetersPerSecondSquared;
    const double surfaceLoad = surfaceWeight * (upperResponse + common);
    const double basalLoad = basalWeight * common;
    const double displacement = step * surfaceWeight * loadMeters;
    const double upper = upperResponse - 0.5 * step * (upperResponse * surfaceLoad - basalResponse * basalLoad);
    const double lower = common - 0.5 * step * (common * surfaceLoad + (common + basalResponse) * basalLoad);
    const auto check = [&](double density, double response, double actual, const char* stock) {
        const double expected = geometry * density * displacement * wavelength * wavelength * response / 32.;
        const auto label = std::format("{} at {} over {} Pa s", stock, upperViscosity, lowerViscosity);
        // The small kD amplifies rounding in sinh(kD) - kD and cosh(kD) - 1 by up to 510.
        requireSimulationNear(failures, label.c_str(), actual, expected, 3.e-12 * expected, "kg");
    };
    check(upperDensity, upper, workspace.surfaceKilograms[face], "Upper");
    check(lowerDensity, lower, workspace.basalKilograms[face], "Basal");
}

} // namespace

int runLayeredRelaxationTests() {
    int failures{};
    const auto grid = world::buildWorldGrid(width, referenceRadiiMeters, radius);
    const auto inventory = makeInitialInventory(grid, std::nullopt).value();
    const auto network = buildMantleNetwork(*grid, deriveHydrostaticProfile(inventory).value());
    checkPulse(failures, *grid, *network, 6.52e23, 0.0102, 0.02734374456811714, 4596.5734139378665,
               0.02734374456811714);
    checkPulse(failures, *grid, *network, 1.e21, 1.e23, 0.0009110065502574116, 0.009941451170267741,
               5.846357543477636e-5);
    checkPulse(failures, *grid, *network, 1.e21, 1.e21, 0.00556267701413001, 0.99443732298586999, 0.004821698019662133);
    return failures;
}

} // namespace derivean::simulation::test
