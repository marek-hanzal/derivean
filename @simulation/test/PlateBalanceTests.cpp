#include "SimulationTestSupport.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "plate-balance/fn/PlateBalance.hpp"
#include "surface-strain/schema/SurfaceStrainGeometry.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

void checkTwoWalls(int& failures) {
    planet::SurfaceStrainGeometry geometry;
    auto& stencil = geometry.stencils.emplace_back();
    stencil.edges[1] = 1;
    stencil.weightsPerKilogram[0] = {99., -37., 26., 0., 0., 1.};
    stencil.weightsPerKilogram[1] = {55., 24., -3., 0., 0., -2.};
    std::array resistance{planet::PlateResistance{.shearShear = 3.}};
    std::array drag{1., 4.}, request{2., -1.}, correction{9., 9.};
    planet::PlateBalanceWorkspace workspace;
    const auto solve = [&] {
        return solvePlateBalance(geometry, resistance, drag, request, correction, workspace);
    };
    // Shear rate = first - 2 second. Direct inversion of [[4,-6],[-6,16]] against [-12,24].
    // Two conjugate directions in exact arithmetic. Allow binary64 roundoff in both updates.
    requireSimulationCondition(failures, solve(), "Solve rank-one shear with independent rotation weights");
    requireSimulationNear(failures, "First wall, drag 1 and shear resistance 3", correction[0], -12. / 7., 1.e-14,
                          "kg/s");
    requireSimulationNear(failures, "Second wall, drag 4 and shear resistance 3", correction[1], 6. / 7., 1.e-14,
                          "kg/s");
    request[1] = 1.;
    requireSimulationCondition(failures, solve() && correction == std::array{0., 0.},
                               "Exact rigid mode needs no correction after a nonzero solve");
    request[1] = -1.;
    resistance[0] = {};
    requireSimulationCondition(failures, solve() && correction == std::array{0., 0.},
                               "Disconnected material leaves both signed requests intact");
    // Independent diagonal problems with S = D in both channels. The same half correction must
    // survive on each side of the contrast, even though their dissipation differs by 26 decades.
    stencil.weightsPerKilogram[0] = {0., 0., 0., 1.e-20, 0., 0.};
    stencil.weightsPerKilogram[1] = {0., 0., 0., 0., 1.e-20, 0.};
    resistance[0] = {.eastEast = 1.e15, .northNorth = 1.e41};
    drag = {1.e-25, 10.};
    requireSimulationCondition(failures, solve(), "Independent weak and stiff walls with matching drags");
    requireSimulationNear(failures, "Weak wall at 1e-25 W/(kg/s)²", correction[0], -1., 1.e-14, "kg/s");
    requireSimulationNear(failures, "Stiff wall at 10 W/(kg/s)²", correction[1], 0.5, 1.e-14, "kg/s");
    resistance[0] = {1., 0.8, 0.8, 1., -0.8, 1.};
    requireSimulationCondition(failures, !solve(), "Reject negative determinant despite positive pair minors");
    resistance[0] = {.northShear = NAN};
    requireSimulationCondition(failures, !solve(), "Refuse a nonfinite coefficient on a zero diagonal");
    resistance[0] = {.eastEast = 3.};
    drag[0] = 0.;
    requireSimulationCondition(failures, !solve(), "Reject a missing drag constraint");
    drag[0] = 1.;
    request[0] = NAN;
    requireSimulationCondition(failures, !solve(), "Reject a nonfinite requested rate");
    request[0] = 2.;
    requireSimulationCondition(failures, !solvePlateBalance(geometry, resistance, drag, request, {}, workspace),
                               "Require one correction per mantle edge");
    stencil.edges[1] = 2;
    requireSimulationCondition(failures, !solve(), "Reject a stencil pointing beyond the last wall");
}

void checkSeparatedRates(int& failures) {
    planet::SurfaceStrainGeometry geometry;
    geometry.stencils.resize(2);
    auto& strong = geometry.stencils[0];
    strong.edges[1] = 1;
    strong.weightsPerKilogram[0][3] = 1.e-20;
    strong.weightsPerKilogram[1][4] = 1.e-20;
    auto& weak = geometry.stencils[1];
    weak.edges[0] = 2;
    weak.edges[1] = 3;
    weak.weightsPerKilogram[0][5] = 1.e-20;
    weak.weightsPerKilogram[1][5] = -2.e-20;
    const std::array resistance{planet::PlateResistance{.eastEast = 1.e41, .northNorth = 1.e41},
                                planet::PlateResistance{.shearShear = 3.e15}};
    const std::array drag{10., 10., 1.e-25, 4.e-25}, request{2., -1., 2., -1.};
    std::array<double, 4> correction{};
    planet::PlateBalanceWorkspace workspace;
    requireSimulationCondition(failures, solvePlateBalance(geometry, resistance, drag, request, correction, workspace),
                               "Two separate regions with a 26-decade difference in drag");
    // Uniform scaling cancels from the two-wall solution. The strong diagonal part converges in
    // one step and dominates the work norm. The weak pair must still meet the rate tolerance.
    requireSimulationNear(failures, "First weak wall beside independent stiff material", correction[2], -12. / 7.,
                          2.e-8, "kg/s");
    requireSimulationNear(failures, "Second weak wall beside independent stiff material", correction[3], 6. / 7., 2.e-8,
                          "kg/s");
}

// Independent local assembly by pairs of walls. The production solve never constructs these entries.
std::vector<double> directLoad(const planet::SurfaceStrainGeometry& geometry,
                               std::span<const planet::PlateResistance> resistance, std::span<const double> rates) {
    std::vector<double> load(rates.size());
    for (std::size_t cell = 0; cell < resistance.size(); ++cell) {
        const auto& stencil = geometry.stencils[cell];
        const auto [east, coupling, eastShear, north, northShear, shear] = resistance[cell];
        const double matrix[3][3]{
            {east, coupling, eastShear}, {coupling, north, northShear}, {eastShear, northShear, shear}};
        for (unsigned first = 0; first < stencil.edges.size(); ++first) {
            for (unsigned second = 0; second < stencil.edges.size(); ++second) {
                double entry = 0.;
                for (unsigned row = 0; row < 3; ++row) {
                    for (unsigned column = 0; column < 3; ++column) {
                        entry += stencil.weightsPerKilogram[first][row + 3] * matrix[row][column] *
                                 stencil.weightsPerKilogram[second][column + 3];
                    }
                }
                load[stencil.edges[first]] += entry * rates[stencil.edges[second]];
            }
        }
    }
    return load;
}

void checkSphere(int& failures) {
    const auto grid = world::buildWorldGrid(7, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    const auto inventory = planet::makeInitialInventory(grid, std::nullopt).value();
    const auto network = planet::buildMantleNetwork(*grid, planet::deriveHydrostaticProfile(inventory).value());
    if (!network || !network->strain) {
        throw std::runtime_error("Missing surface strain stencils");
    }
    const auto& geometry = *network->strain;
    const auto edges = network->edges.size();
    std::vector<planet::PlateResistance> resistance;
    for (std::size_t cell = 0; cell < geometry.stencils.size(); ++cell) {
        // Positive definite tensor with both shear couplings, a 26-decade contrast and holes.
        const double scale = cell % 5 == 0 ? 0. : (cell % 3 == 0 ? 1.e15 : 1.e41);
        resistance.push_back({2. * scale, scale, -0.2 * scale, 2. * scale, 0.1 * scale, 2. * scale});
    }
    planet::PlateBalanceWorkspace workspace;
    std::vector<double> request(edges), drag(edges), correction(edges);
    for (std::size_t edge = 0; edge < edges; ++edge) {
        const auto& wall = network->edges[edge];
        const auto& corners = grid->cellPolygonCornerDirections[wall.first];
        constexpr std::array<unsigned, 4> starts{3, 1, 0, 2};
        const auto start = starts[wall.firstSide];
        // The stream function for rigid rotation is proportional to the projection on its axis.
        const auto chord = world::subtractVectors(corners[(start + 1) % 4], corners[start]);
        request[edge] = world::computeDotProduct(chord, {1.e5, -2.e5, 3.e5});
        drag[edge] = 1.;
    }
    const auto solve = [&] {
        if (!solvePlateBalance(geometry, resistance, drag, request, correction, workspace)) {
            throw std::runtime_error("Plate balance rejected the seven-wide sphere");
        }
    };
    solve();
    double rotationError = 0.;
    for (double rate : correction) {
        rotationError = std::max(rotationError, std::abs(rate));
    }
    // Binary64 differentiation of a projected axis across a panel seam at a 1e5 kg/s rate scale.
    requireSimulationNear(failures, "Rigid rotation across seams and three-panel corners", rotationError, 0., 1.e-9,
                          "kg/s");

    // Manufacture an exact optimum q, then obtain the necessary input q0 = q + D⁻¹ S q.
    std::vector<double> target(edges);
    for (std::size_t edge = 0; edge < edges; ++edge) {
        target[edge] = 1.e4 * (static_cast<int>(edge % 17) - 8);
        constexpr std::array levels{0.01, 0.1, 1., 10., 100., 1.e3};
        drag[edge] = levels[edge % levels.size()];
    }
    const auto load = directLoad(geometry, resistance, target);
    for (std::size_t edge = 0; edge < edges; ++edge) {
        request[edge] = target[edge] + load[edge] / drag[edge];
    }
    solve();
    const auto replay = correction;
    solve();
    requireSimulationCondition(failures, replay == correction, "Reusing scratch storage reproduces every correction");
    double errorWatts = 0., referenceWatts = 0.;
    for (std::size_t edge = 0; edge < edges; ++edge) {
        const double expected = -load[edge] / drag[edge];
        const double error = correction[edge] - expected;
        errorWatts += error * error * drag[edge];
        referenceWatts += expected * expected * drag[edge];
        request[edge] += correction[edge];
    }
    const auto balancedLoad = directLoad(geometry, resistance, request);
    double boundWatts = 0., imbalanceSquared = 0., expectedSquared = 0.;
    for (std::size_t edge = 0; edge < edges; ++edge) {
        const double residual = balancedLoad[edge] + correction[edge] * drag[edge];
        boundWatts += residual * residual / drag[edge];
        const double imbalance = residual / drag[edge];
        const double expected = -load[edge] / drag[edge];
        imbalanceSquared += imbalance * imbalance;
        expectedSquared += expected * expected;
    }
    // The solver targets 1e-8 relative to its computed correction. Allow 0.1% for the independent
    // assembly, rounding of the manufactured request and normalization by the known solution.
    requireSimulationNear(failures, "26-decade mixed shell, error against manufactured correction",
                          std::sqrt(errorWatts / referenceWatts), 0., 1.001e-8, "relative drag norm");
    requireSimulationNear(failures, "Independently assembled stationarity residual, drag 0.01 to 1000",
                          std::sqrt(boundWatts / referenceWatts), 0., 1.001e-8, "relative drag norm bound");
    requireSimulationNear(failures, "Independent rate imbalance, drag 0.01 to 1000",
                          std::sqrt(imbalanceSquared / expectedSquared), 0., 1.001e-8, "relative rate norm");
}

} // namespace

int runPlateBalanceTests() {
    int failures{};
    checkTwoWalls(failures);
    checkSeparatedRates(failures);
    checkSphere(failures);
    return failures;
}

} // namespace derivean::simulation::test
