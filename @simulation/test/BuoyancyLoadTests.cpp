#include "SimulationTestSupport.hpp"
#include "buoyancy-load/fn/BuoyancyLoad.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {
namespace {

using namespace planet;

constexpr double radius = planetReferenceRadiusMeters;
constexpr double rounding = std::numeric_limits<double>::epsilon();

void checkHarmonics(int& failures) {
    // Dunster, NIST DLMF 14.30.1, 8, 11–12. For a tilted zonal
    // harmonic P_l the mean square is 1/(2l+1), the eigenvalue
    // l(l+1)/R². Orthogonality adds the powers in a superposition.
    const auto axis = world::normalizeVector({2., -3., 5.});
    constexpr std::array eigenvalues{2., 20., (2. / 3. + 4. * 20. / 9.) / (1. / 3. + 4. / 9.), 0.5};
    constexpr std::array names{"degree 1", "degree 4", "degree 1 + twice degree 4", "constant + degree 1"};
    ColumnValues previousErrors{};
    for (unsigned width : {10u, 20u, 40u}) {
        const auto grid = world::buildWorldGrid(width, referenceRadiiMeters, radius);
        const auto count = grid->totalCellCount;
        std::vector<MantleResponse> responses(mantleLayers * count);
        for (unsigned cell = 0; cell < count; ++cell) {
            const double first = world::computeDotProduct(grid->cellDirections[cell], axis);
            const double square = first * first;
            const double fourth = (35. * square * square - 30. * square + 3.) / 8.;
            responses[cell].buoyancyMetersPerSecondSquared = first;
            responses[count + cell].buoyancyMetersPerSecondSquared = fourth;
            responses[2 * count + cell].buoyancyMetersPerSecondSquared = first + 2. * fourth;
            responses[3 * count + cell].buoyancyMetersPerSecondSquared = 1. + first;
        }
        const auto measured = buoyancyWaveNumbersPerMeter(*grid, responses).value();
        for (unsigned layer = 0; layer < mantleLayers; ++layer) {
            const double expected = std::sqrt(eigenvalues[layer]) / radius;
            const auto description = std::format("W={}, {}", width, names[layer]);
            // Opposite differences cancel first order truncation in
            // the interior. First order seam cells cover O(1/W) area.
            const double angle = std::numbers::pi / (2. * width);
            // The one-dimensional difference has leading relative
            // error (degree * angle)² / 24. Allow a full angle² for
            // degrees through four and require near-quadratic decay.
            const double tolerance = expected * angle * angle;
            requireSimulationNear(failures, description.c_str(), measured[layer], expected, tolerance, "1/m");
            const double error = std::abs(measured[layer] / expected - 1.);
            if (width > 10) {
                const auto refinement = std::format("{} relative error on doubling width", description);
                requireSimulationNear(failures, refinement.c_str(), error, 0., previousErrors[layer] / 3., "relative");
            }
            previousErrors[layer] = error;
        }
    }
}

void checkPanelCorners(int& failures) {
    // W=2 has 24 equivalent corners. Directions are permutations
    // of (1, ±t, ±t) normalized, with t=tan(pi/8). All neighbours
    // are equally distant. A pair can cross zero, one or two seams.
    const auto grid = world::buildWorldGrid(2, referenceRadiiMeters, radius);
    const double tangent = std::sqrt(2.) - 1.;
    const double square = tangent * tangent;
    const double adjacentCosine = 1. / (1. + 2. * square);
    // Sum over unit impulses on all cells, then use symmetry. Each
    // pair sees differences (-1,-1), (1,0) and (0,1). Their powers
    // along the bisector and its perpendicular sum to 3 and 1.
    const auto pairPower = [&](double cosine) {
        return 3. / (1. + cosine - 2. * adjacentCosine * adjacentCosine) + 1. / (1. - cosine);
    };
    // With one seam the neighbours are proportional to (1,-t,t)
    // and (t,t,1). With two seams they are (t,1,t) and (t,t,1).
    const double interior = pairPower((1. - 2. * square) * adjacentCosine);
    const double oneSeam = pairPower((2. * tangent - square) * adjacentCosine);
    const double twoSeams = pairPower(adjacentCosine);
    const double expected = std::sqrt((interior + 2. * oneSeam + twoSeams) / 4.) / radius;
    const auto count = grid->totalCellCount;
    std::vector<MantleResponse> responses(mantleLayers * count);
    // An impulse at each corner also probes the two neighbours on
    // the other panels. Extreme powers of two cancel from the quotient.
    constexpr std::array exponents{-1074, -975, 975, 1023};
    for (unsigned panel = 0; panel < 6; ++panel) {
        for (unsigned corner = 0; corner < 4; ++corner) {
            const auto index = corner * count + 4 * panel + corner;
            responses[index].buoyancyMetersPerSecondSquared = std::scalbn(1., exponents[corner]);
        }
        const auto measured = buoyancyWaveNumbersPerMeter(*grid, responses).value();
        for (unsigned corner = 0; corner < 4; ++corner) {
            const auto description = std::format("W=2 corner impulse, panel {}, corner {}", panel, corner);
            // Allow rounding of the independent angular geometry and five cell contributions.
            requireSimulationNear(failures, description.c_str(), measured[corner], expected, 32. * rounding * expected,
                                  "1/m");
            responses[corner * count + 4 * panel + corner].buoyancyMetersPerSecondSquared = 0.;
        }
    }
}

void checkLongWaves(int& failures) {
    const auto grid = world::buildWorldGrid(5, referenceRadiiMeters, radius);
    const auto count = grid->totalCellCount;
    std::vector<MantleResponse> responses(mantleLayers * count);
    for (unsigned cell = 0; cell < count; ++cell) {
        responses[count + cell].buoyancyMetersPerSecondSquared = -0.001;
    }
    const auto waves = buoyancyWaveNumbersPerMeter(*grid, responses);
    requireSimulationCondition(failures, waves == ColumnValues{},
                               "Constant and zero fields have exact zero wave number");
    constexpr double top = radius - referenceRadiiMeters[1];
    constexpr double bottom = radius - referenceRadiiMeters.front();
    constexpr double thickness = bottom - top;
    requireSimulationCondition(failures, buoyancyDepthMeters(top, thickness, 0.) == thickness,
                               "Zero wave number gives full layer thickness");
    for (double scaledDepth : {1.e-20, 1.e-12, 1.e-8, 1.e-5}) {
        const double waveNumber = scaledDepth / bottom;
        // Integrate 1 - (kz)²/2. The neglected cubic term is at most
        // 1e-15/3 of the thickness. Allow a further six rounding units.
        const double expected =
            thickness * (1. - waveNumber * waveNumber * (top * top + top * bottom + bottom * bottom) / 6.);
        const auto description = std::format("Deepest layer at k={} 1/m", waveNumber);
        requireSimulationNear(failures, description.c_str(), buoyancyDepthMeters(top, thickness, waveNumber), expected,
                              8. * rounding * thickness, "m");
    }
    responses.front().buoyancyMetersPerSecondSquared = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures, !buoyancyWaveNumbersPerMeter(*grid, responses),
                               "Reject invalid buoyancy in empty layer");
    responses.front().buoyancyMetersPerSecondSquared = 0.;
    responses.pop_back();
    requireSimulationCondition(failures, !buoyancyWaveNumbersPerMeter(*grid, responses),
                               "Reject missing buoyancy sample");
}

} // namespace

int runBuoyancyLoadTests() {
    int failures{};
    checkHarmonics(failures);
    checkPanelCorners(failures);
    checkLongWaves(failures);
    return failures;
}

} // namespace derivean::simulation::test
