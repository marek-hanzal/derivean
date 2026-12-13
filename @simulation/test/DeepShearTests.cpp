// 259 lines. One spherical forcing fixture follows the same two modes from deep shear to both wall requests.
#include "SimulationTestSupport.hpp"
#include "buoyancy-load/fn/BuoyancyLoad.hpp"
#include "buoyancy-spectrum/fn/BuoyancySpectrum.hpp"
#include "buoyancy-spectrum/schema/ShearWorkspace.hpp"
#include "isostatic-transfer/fn/IsostaticTransfer.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace derivean::simulation::test {
namespace {

using namespace planet;

constexpr double radius = planetReferenceRadiusMeters;
constexpr double lid = radius - referenceRadiiMeters[3];
constexpr double density = 4000.;
constexpr double basalDensity = 4400.;
constexpr double gravity = 10.;
constexpr double amplitude = 0.001;
constexpr double shortFraction = 0.02;

MantleNetwork testNetwork(const world::WorldGrid& grid) {
    MantleNetwork network{.basalDensityKilogramsPerCubicMeter = basalDensity,
                          .basalGravityMetersPerSecondSquared = gravity,
                          .densityKilogramsPerCubicMeter = density,
                          .gravityMetersPerSecondSquared = gravity};
    for (unsigned cell = 0; cell < grid.totalCellCount; ++cell) {
        const auto neighbors = world::surfaceNeighbors(grid, cell);
        for (unsigned side = 0; side < neighbors.size(); ++side) {
            const auto other = neighbors[side];
            if (other > cell) {
                const auto back = world::surfaceNeighbors(grid, other);
                const auto opposite = std::ranges::find(back, cell) - back.begin();
                network.edges.push_back({cell, other, side, static_cast<unsigned>(opposite)});
            }
        }
    }
    network.spectrum = prepareBuoyancySpectrum(grid, network.edges);
    if (!network.spectrum) {
        throw std::runtime_error(std::format("Rejected deep spectrum W={}", grid.panelWidth));
    }
    return network;
}

// DLMF 14.10.3 and 14.30.1,8,11–12. A tilted zonal harmonic has unit mean
// square after scaling by sqrt(2l+1), with -R² Laplacian eigenvalue l(l+1).
double positiveDegreeHarmonic(unsigned degree, double cosine) {
    double previous = 1., current = cosine;
    for (unsigned order = 2; order <= degree; ++order) {
        const double next = ((2. * order - 1.) * cosine * current - (order - 1.) * previous) / order;
        previous = current;
        current = next;
    }
    return std::sqrt(2. * degree + 1.) * current;
}

struct Work {
    double shearMeters;
    double viscosityFactor;
    double totalMeters;
};

// Integrate the virtual vertical speeds against a uniform body force (Squires et al., A4).
// Below the base, x = k z increases inward. The unit basal solution is (1+x)exp(-x)
// plus slope times x exp(-x). For a unit surface speed at fixed base only the slope
// term remains (Eksinchol et al., Appendix A (2) and Bertin et al., B4–B5).
Work referenceWork(unsigned layer, double waveNumber, double viscosityRatio) {
    const double nearDepth = referenceRadiiMeters[3] - referenceRadiiMeters[layer + 1];
    const double farDepth = referenceRadiiMeters[3] - referenceRadiiMeters[layer];
    if (waveNumber == 0.) {
        return {-(farDepth * farDepth - nearDepth * nearDepth) / (2. * lid), 1., farDepth - nearDepth};
    }
    const auto integral = [&](double offset) {
        const auto remaining = [&](double depth) {
            const double argument = waveNumber * depth;
            return (offset + argument) * std::exp(-argument);
        };
        return (remaining(nearDepth) - remaining(farDepth)) / waveNumber;
    };
    const double depth = waveNumber * lid;
    const double sine = std::sinh(depth), cosine = std::cosh(depth);
    const double slope = depth / (sine * sine);
    const double factor = 1. / (1. + viscosityRatio * (cosine / sine - slope));
    // Traction continuity multiplies both slopes by the same factor. Their
    // sum before scaling is (1-cosh(kD)) kD / sinh²(kD) = -kD/(1+cosh(kD)).
    return {-cosine * slope * integral(1.), factor, integral(2.) - factor * depth * integral(1.) / (1. + cosine)};
}

void checkConstant(int& failures, const world::WorldGrid& grid, const MantleNetwork& network) {
    // At k=0 the surface mode tends to -z/D. The two deeper layers have
    // opposite drives. Varying shallow inputs must not enter either output.
    const auto count = grid.totalCellCount;
    std::vector<MantleResponse> responses(4 * count, {density, 0., 1.e21});
    for (unsigned cell = 0; cell < count; ++cell) {
        responses[cell].buoyancyMetersPerSecondSquared = amplitude;
        responses[count + cell].buoyancyMetersPerSecondSquared = -amplitude;
        responses[2 * count + cell].buoyancyMetersPerSecondSquared = amplitude * grid.cellDirections[cell].coordinateX;
        responses[3 * count + cell].buoyancyMetersPerSecondSquared = amplitude * grid.cellDirections[cell].coordinateY;
    }
    ShearWorkspace workspace;
    if (!projectDeepShear(grid, *network.spectrum, responses, workspace) || workspace.projected.size() != count) {
        throw std::runtime_error(std::format("Rejected constant deep layers W={}", grid.panelWidth));
    }
    for (unsigned layer : {0u, 1u}) {
        const double expected = (layer == 0 ? amplitude : -amplitude) * referenceWork(layer, 0., 0.).shearMeters;
        const double actual = workspace.projected.front()[layer];
        const auto label = std::format("W={} layer {} constant", grid.panelWidth, layer);
        // Allow roundoff of the first depth moment, but no lateral pressure drop.
        requireSimulationNear(failures, label.c_str(), actual, expected, 1.e-12 * std::abs(expected), "m²/s²");
        const bool constant = std::ranges::all_of(workspace.projected, [&](const auto& pair) {
            return pair[layer] == actual;
        });
        requireSimulationCondition(failures, constant, (label + " has zero gradient").c_str());
    }
}

void checkMixedWaves(int& failures, const world::WorldGrid& grid, const MantleNetwork& network, unsigned layer) {
    const auto count = grid.totalCellCount;
    const auto label = std::format("W={} layer {} normalized P3 + 0.02 P24", grid.panelWidth, layer);
    constexpr double viscosityRatio = 8.;
    MantleWorkspace workspace;
    auto& responses = workspace.responses;
    responses.resize(3 * count, {basalDensity, 0., viscosityRatio * 1.e21});
    responses.resize(4 * count, {density, 0., 1.e21});
    const auto axis = world::normalizeVector({0.31, 0.56, 0.77});
    std::vector<double> longWave(count), shortWave(count);
    for (unsigned cell = 0; cell < count; ++cell) {
        const double cosine = world::computeDotProduct(grid.cellDirections[cell], axis);
        longWave[cell] = amplitude * positiveDegreeHarmonic(3, cosine);
        shortWave[cell] = amplitude * shortFraction * positiveDegreeHarmonic(24, cosine);
        responses[layer * count + cell].buoyancyMetersPerSecondSquared = longWave[cell] + shortWave[cell];
    }
    ShearWorkspace shear;
    if (!projectDeepShear(grid, *network.spectrum, responses, shear) || shear.projected.size() != count) {
        throw std::runtime_error("Rejected deep projection " + label);
    }
    SilicateColumnState columns;
    columns.meltMassFraction.resize(4 * count);
    columns.heightMeters.resize(count);
    columns.basalDisplacementsMeters.resize(count);
    // Saturate both modes for one request. The volume sum cancels the basal
    // load, leaving exactly 1/16 of the local surface head difference per wall.
    if (!requestReliefTransfer(grid, network, columns, responses, 1.e17, workspace)) {
        throw std::runtime_error("Rejected mixed deep buoyancy " + label);
    }
    std::vector<double> volume(count);
    for (std::size_t index = 0; index < network.edges.size(); ++index) {
        const auto& edge = network.edges[index];
        const double transfer =
            workspace.surfaceKilograms.at(index) / density + workspace.basalKilograms.at(index) / basalDensity;
        volume[edge.first] -= transfer;
        volume[edge.second] += transfer;
    }

    // Only the viscosity multiplier and total retain the layer's measured second moment.
    const auto waveNumbers = buoyancyWaveNumbersPerMeter(grid, responses).value();
    const auto single = referenceWork(layer, waveNumbers[layer], viscosityRatio);
    const double broad = referenceWork(layer, std::sqrt(12.) / radius, 0.).shearMeters;
    const double narrow = referenceWork(layer, std::sqrt(600.) / radius, 0.).shearMeters;
    const double scale = basalDensity * single.viscosityFactor / (density * gravity);
    const double angle = std::numbers::pi / (2. * grid.panelWidth);
    const double constant = referenceWork(layer, 0., 0.).shearMeters;
    double shortPower{}, shortWork{}, meanError{};
    double headError{}, couplingError{}, curvatureError{}, totalError{}, basalError{};
    for (unsigned cell = 0; cell < count; ++cell) {
        const auto& exchange = workspace.plate.exchange.at(cell);
        const double area = grid.cellAreasSquareMeters[cell];
        const double longHead = scale * broad * longWave[cell];
        const double shortHead = scale * narrow * shortWave[cell];
        const double projected = shear.projected[cell][layer];
        const double curvature = 16. * volume[cell] / (angle * angle * area);
        const double total =
            basalDensity * single.totalMeters * (longWave[cell] + shortWave[cell]) / (density * gravity);
        columns.heightMeters[cell] = -total;
        responses[layer * count + cell].buoyancyMetersPerSecondSquared = 0.;
        const auto weightedSquare = [&](double error) {
            return error * error * area / grid.totalSurfaceAreaSquareMeters;
        };
        // Opposite parity cancels P3 in this area-weighted P24 coefficient.
        shortPower += area * shortWave[cell] * shortWave[cell];
        shortWork += area * shortWave[cell] * projected;
        meanError += area * (projected - constant * (longWave[cell] + shortWave[cell]));
        headError += weightedSquare(exchange.upperSupportMeters - (longHead + shortHead));
        couplingError += weightedSquare(exchange.upperSupportMeters - scale * projected);
        curvatureError += weightedSquare(curvature - 12. * longHead - 600. * shortHead);
        totalError += weightedSquare(exchange.dynamicSupportMeters - total);
        basalError +=
            weightedSquare(exchange.upperSupportMeters - exchange.basalLoadPascals / (density * gravity) - total);
    }
    // Estimate the spatial tolerance from a centred second difference with angular spacing
    // pi/(2W). Skew walls change the local error, so this is a budget for one mode.
    const double resolved = 2. * std::sin(0.5 * angle * std::sqrt(600.)) / (angle * radius);
    const double shift = referenceWork(layer, resolved, 0.).shearMeters - narrow;
    requireSimulationNear(failures, (label + " short-wave gain").c_str(), shortWork / shortPower, narrow,
                          std::abs(shift), "m");
    // The projected area mean must see G(0) even in the presence of higher degrees.
    requireSimulationNear(failures, (label + " area mean").c_str(), meanError / grid.totalSurfaceAreaSquareMeters, 0.,
                          1.e-12 * std::abs(constant * amplitude), "m²/s²");
    const double longScale = std::abs(scale * broad * amplitude);
    // ShearSeriesTests uses 1% of the zero-frequency gain. Also require an error
    // smaller than the unattenuated short signal on the long-wave scale.
    const double fullScale = std::abs(scale * constant * amplitude);
    requireSimulationNear(failures, (label + " upper support").c_str(), std::sqrt(headError), 0.,
                          std::min(0.01 * fullScale, shortFraction * longScale), "m");
    // A factor 600/12 brings a 2% input up to unit curvature. Limit the error to
    // 1/50 of this unattenuated scale. The walls alone cost 0.12% and 0.33% at W=42.
    requireSimulationNear(failures, (label + " requested volume curvature").c_str(), std::sqrt(curvatureError), 0.,
                          0.02 * 12. * longScale, "m");
    // Allow roundoff in the thin-lid slopes and cancellation of opposing loads.
    requireSimulationNear(failures, (label + " upper coupling").c_str(), std::sqrt(couplingError), 0.,
                          1.e-12 * longScale, "m");
    requireSimulationNear(failures, (label + " total").c_str(), std::sqrt(totalError), 0., 1.e-12 * longScale, "m");
    requireSimulationNear(failures, (label + " basal reaction").c_str(), std::sqrt(basalError), 0., 1.e-12 * longScale,
                          "m");

    // With equal gravity and capped modes the summed wall mass depends only on the total
    // pressure drop. Apply it as height alone to check the opposite basal reaction.
    MantleWorkspace control;
    if (!requestReliefTransfer(grid, network, columns, responses, 1.e17, control)) {
        throw std::runtime_error("Rejected total load control " + label);
    }
    double residual{};
    for (std::size_t wall = 0; wall < network.edges.size(); ++wall) {
        const double error =
            workspace.surfaceKilograms.at(wall) + workspace.basalKilograms.at(wall) - control.surfaceKilograms.at(wall);
        residual += error * error;
    }
    const double wallScale = density * radius * radius * angle * angle * longScale / 16.;
    requireSimulationNear(failures, (label + " opposite wall transfers").c_str(),
                          std::sqrt(residual / network.edges.size()), 0., 1.e-12 * wallScale, "kg");
}

} // namespace

int runDeepShearTests() {
    int failures{};
    for (unsigned width : {1u, 2u, 7u, 15u, 31u, 42u}) {
        const auto grid = world::buildWorldGrid(width, referenceRadiiMeters, radius);
        const auto network = testNetwork(*grid);
        checkConstant(failures, *grid, network);
        if (width == 42) {
            checkMixedWaves(failures, *grid, network, 0);
            checkMixedWaves(failures, *grid, network, 1);
        }
    }
    return failures;
}

} // namespace derivean::simulation::test
