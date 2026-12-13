#include "SimulationTestSupport.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "isostatic-transfer/fn/IsostaticTransfer.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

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
    columns.meltMassFraction.resize(4 * count);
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

void checkOpenSurface(int& failures) {
    // A long-wave deep load in homogeneous melt projects directly onto
    // the free-surface solution, even on a shorter relaxation stencil.
    constexpr unsigned panelWidth = 31;
    constexpr unsigned peak = panelWidth * panelWidth / 2;
    constexpr double acceleration = 0.001;
    const auto grid = world::buildWorldGrid(panelWidth, referenceRadiiMeters, radius);
    const auto inventory = makeInitialInventory(grid, std::nullopt).value();
    auto network = *buildMantleNetwork(*grid, deriveHydrostaticProfile(inventory).value());
    const double density = network.densityKilogramsPerCubicMeter;
    network.basalDensityKilogramsPerCubicMeter = density;
    SilicateColumnState columns;
    const auto cells = grid->totalCellCount;
    columns.meltMassFraction.resize(4 * cells);
    columns.heightMeters.resize(cells);
    columns.basalDisplacementsMeters.resize(cells);
    MantleWorkspace workspace;
    workspace.plate.sections.resize(cells);
    auto& responses = workspace.responses;
    responses.resize(4 * cells, {density, 0., 1.e21});
    for (unsigned cell = 0; cell < cells; ++cell) {
        responses[cell].buoyancyMetersPerSecondSquared =
            acceleration * world::computeDotProduct(grid->cellDirections[peak], grid->cellDirections[cell]);
    }
    if (!requestReliefTransfer(*grid, network, columns, responses, 1.e8, workspace)) {
        throw std::runtime_error("Rejected a degree-one mantle load");
    }
    const auto wall = network.edgeBySide[peak][1];
    const double inward = network.edges[wall].first == peak ? -1. : 1.;
    const double inflow = inward * (workspace.surfaceKilograms[wall] + workspace.basalKilograms[wall]);
    requireSimulationCondition(failures, inflow > 0., "Long-wave support raises the light side of a homogeneous melt");

    // Degree one has kR=sqrt(2). Integrate Eksinchol et al., Appendix A (2)
    // from the outer to the inner edge of the deepest silicate stock.
    const double waveNumber = std::sqrt(2.) / radius;
    const auto primitive = [&](double radialPosition) {
        const double depth = waveNumber * (radius - radialPosition);
        return (2. + depth) * std::exp(-depth) / waveNumber;
    };
    const double target = (primitive(referenceRadiiMeters[1]) - primitive(referenceRadiiMeters[0])) * acceleration /
                          network.gravityMetersPerSecondSquared;
    const auto& column = workspace.plate.exchange[peak];
    // Allow one squared angular spacing for the degree-one gradient (BuoyancyLoadTests).
    const double angle = std::numbers::pi / (2. * panelWidth);
    requireSimulationNear(failures, "Melt support uses depth from the free surface", column.upperSupportMeters, target,
                          target * angle * angle, "m");
    requireSimulationNear(failures, "No independent basal load in melt", column.basalLoadPascals, 0., 1.e-12, "Pa");
}

} // namespace

int runLayeredRelaxationTests() {
    int failures{};
    checkOpenSurface(failures);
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
