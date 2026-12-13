// 298 lines. One circulation fixture checks pressure, the normal drive and the resulting closed face rates.
#include "SimulationTestSupport.hpp"
#include "mantle-circulation/fn/CirculationBalance.hpp"
#include "mantle-circulation/fn/MantleCirculation.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <numeric>

namespace derivean::simulation::test {
namespace {

using planet::MantleResponse;

void checkPressure(int& failures) {
    // At 1 m³/s, u = 0.25 m/s. Integrating across 2 m and 3 m gives
    // viscous loss 18 Pa and inertial loss 16 Pa per leg. Four legs lose 136 Pa.
    const auto leg = planet::circulationLeg({4., 0., 2.}, {8., 0., 4.}, 2., 3., 4., 2., 0.);
    for (double sign : {1., -1.}) {
        std::array legs{leg, leg, leg, leg};
        legs[0].buoyancyHeadPascals = sign * 145.;
        legs[2].buoyancyHeadPascals = -sign * 9.;
        const auto balance = planet::balanceCirculation(legs).value();
        requireSimulationNear(failures, "136 Pa net drive, two materials in series",
                              balance.volumeRateCubicMetersPerSecond, sign, 1.e-14, "m³/s");
        requireSimulationNear(failures, "Four 18 Pa viscous and 16 Pa inertial losses at 1 cubic metre per second",
                              balance.resistancePascalsPerVolumeRate, 136., 1.e-12, "Pa s/m³");
        constexpr std::array expected{0., 111., 77., 34., 0.};
        for (std::size_t node = 0; node < expected.size(); ++node) {
            const auto description = std::format("Pressure at node {}, drive {} Pa", node, sign * 136.);
            requireSimulationNear(failures, description.c_str(), balance.pressurePascals[node], sign * expected[node],
                                  1.e-12, "Pa");
        }
    }
}

constexpr std::array radii{4.e6, 5.e6, 5.7e6, 5.9e6, 6.e6, 7.e6};

// On a one-cell panel a side spans acos(1/3), and its plane bisects
// orthogonal radial axes. A quarter panel subtends pi/6 steradians.
// Integrate the stress per unit distance at trial speeds and bisect on
// dissipated pressure independently of the production quadratic.
double referenceRate(double lowerViscosity, double upperViscosity) {
    constexpr double density = 4000.;
    const double radialArea = std::numbers::pi / 6. * 5.e6 * 5.e6;
    const auto loss = [&](double rate) {
        const auto gradient = [](double speed, double width, double viscosity) {
            return (18. * viscosity * speed / width + 16. * density * speed * speed) / width;
        };
        const auto lateral = [&](double center, double height, double viscosity) {
            const double area = height * center * std::acos(1. / 3.);
            return center * std::sqrt(2.) * gradient(rate / area, height, viscosity);
        };
        const auto radial = [&](double thickness, double viscosity) {
            return thickness * gradient(rate / radialArea, std::sqrt(radialArea), viscosity);
        };
        // Both half-thicknesses occur twice. The return through layer
        // zero has the whole side, layer one has half its height.
        return radial(1.e6, lowerViscosity) + radial(7.e5, upperViscosity) + lateral(4.5e6, 1.e6, lowerViscosity) +
               lateral(5.35e6, 3.5e5, upperViscosity);
    };
    double lower = 0., upper = 1.e16;
    constexpr double drive = density * 0.01 * 5.e5;
    // 112 halvings give a bracket below 2e-18 m³/s or adjacent doubles.
    for (unsigned iteration = 0; iteration < 112; ++iteration) {
        const double trial = std::midpoint(lower, upper);
        if (loss(trial) > drive) {
            upper = trial;
        } else {
            lower = trial;
        }
    }
    return std::midpoint(lower, upper);
}

void checkPerturbation(int& failures) {
    const auto grid = world::buildWorldGrid(1, radii, 6.e6);
    const auto columns = grid->totalCellCount;
    const auto measure = [&](double lower, double upper) {
        std::vector<MantleResponse> responses(columns * 4, {4000., 0., upper});
        std::fill_n(responses.begin(), columns, MantleResponse{4000., 0., lower});
        responses[0].buoyancyMetersPerSecondSquared = 0.01;
        const auto motions = planet::mantleCirculation(*grid, responses).value();
        const double expected = referenceRate(lower, upper);
        const double rate = motions[0].outwardVolumeRateCubicMetersPerSecond[5] / 4.;
        const auto description = std::format("Cell 0 at +0.01 m/s², viscosities {} and {} Pa s", lower, upper);
        // Solid angle, projected distances, pressure root and four shared faces.
        requireSimulationNear(failures, description.c_str(), rate, expected, 3.e-14 * expected, "m³/s");
        const auto outward = [&](unsigned cell) {
            return world::computeDotProduct(grid->cellDirections[cell], motions[cell].velocityMetersPerSecond);
        };
        requireSimulationCondition(failures, outward(0) > 0. && outward(1) == 0. && outward(2) < 0.,
                                   "Light column rises, adjacent column sinks, opposite panel stays still");
        return rate;
    };
    const double liquid = measure(0.1, 0.1);
    const double intermediate = measure(1.e10, 1.e10);
    const double restricted = measure(0.1, 1.e21);
    const double solid = measure(1.e21, 1.e21);
    const double stiff = measure(2.e21, 2.e21);
    requireSimulationCondition(failures, liquid > intermediate && intermediate > restricted && restricted > solid,
                               "A viscous return path limits even a liquid ascending limb");
    requireSimulationNear(failures, "Double both solid viscosities", stiff / solid, 0.5, 1.e-14, "ratio");
}

void checkStationary(int& failures) {
    const auto grid = world::buildWorldGrid(2, radii, 6.e6);
    std::vector<MantleResponse> responses;
    for (double acceleration : {-0.057, 0.14, 0., -0.02}) {
        responses.insert(responses.end(), grid->totalCellCount, MantleResponse{4197.6, acceleration, 0.4});
    }
    const auto stationary = planet::mantleCirculation(*grid, responses).value();
    requireSimulationCondition(
        failures,
        std::ranges::all_of(stationary,
                            [](const auto& motion) {
                                return world::computeVectorLengthSquared(motion.velocityMetersPerSecond) == 0. &&
                                       motion.outwardVolumeRateCubicMetersPerSecond == std::array<double, 6>{};
                            }),
        "A depth-only buoyancy profile is held exactly by pressure throughout all six panels");
    responses[0].dynamicViscosityPascalSeconds = 0.;
    requireSimulationCondition(failures, !planet::mantleCirculation(*grid, responses), "Reject zero viscosity");
    responses[0] = {4000., std::numeric_limits<double>::quiet_NaN(), 1.};
    requireSimulationCondition(failures, !planet::mantleCirculation(*grid, responses), "Reject non-finite buoyancy");
    responses[0] = {4000., 0., 1.};
    responses[0].buoyancyMetersPerSecondSquared = std::numeric_limits<double>::max();
    requireSimulationCondition(failures, !planet::mantleCirculation(*grid, responses), "Reject pressure overflow");
    responses[0].buoyancyMetersPerSecondSquared = 0.;
    auto broken = *grid;
    broken.cellPolygonCornerDirections.pop_back();
    requireSimulationCondition(failures, !planet::mantleCirculation(broken, responses), "Reject missing face geometry");
    broken = *grid;
    broken.sphericalRadiiMeters[2] = radii[1];
    requireSimulationCondition(failures, !planet::mantleCirculation(broken, responses), "Reject zero thickness");
    responses.pop_back();
    requireSimulationCondition(failures, !planet::mantleCirculation(*grid, responses),
                               "Reject missing surface response");
}

// In the viscous limit the lateral flux is proportional to the negative
// normal derivative of the integrated head. On a unit sphere the negative
// Laplacian of y² - 1/3 is six times itself. Independent small-angle check
// with two equally thick shells, a square patch and one loop per side.
void checkZonalFlow(int& failures, unsigned width) {
    constexpr double radius = 5.e6, thickness = 1.e6, density = 4000., acceleration = 0.01, viscosity = 1.e21;
    constexpr std::array boundaries{radius - thickness, radius, radius + thickness, radius + 2. * thickness};
    const auto grid = world::buildWorldGrid(width, boundaries, radius + thickness);
    const auto columns = grid->totalCellCount;
    const auto field = [&](unsigned cell) {
        const double sine = grid->cellDirections[cell].coordinateY;
        return sine * sine - 1. / 3.;
    };
    std::vector<MantleResponse> responses(2 * columns, {density, 0., viscosity});
    for (unsigned cell = 0; cell < columns; ++cell) {
        responses[cell].buoyancyMetersPerSecondSquared = responses[cell + columns].buoyancyMetersPerSecondSquared =
            acceleration * field(cell);
    }
    const auto motions = planet::mantleCirculation(*grid, responses).value();
    const double solidAngle = 4. * std::numbers::pi / columns;
    const double area = solidAngle * radius * radius;
    // After factoring out 18 times viscosity, the two radial limbs have
    // area A/4 and the two side widths are less than the shell thickness.
    const auto side = [&](double midpoint) {
        return 1. / (thickness * solidAngle * midpoint * midpoint);
    };
    const double resistance =
        18. * viscosity *
        (32. * thickness / (area * area) + side(radius - thickness / 2.) + side(radius + thickness / 2.));
    // The discrete divergence contributes 6 times the solid angle.
    // Divide by the true area and average with the sealed lower face.
    const double speed = 6. * density * acceleration * thickness / (2. * radius * radius * resistance);
    double squaredError = 0., maximumError = 0.;
    for (unsigned cell = 0; cell < columns; ++cell) {
        const double radial =
            world::computeDotProduct(grid->cellDirections[cell], motions[cell].velocityMetersPerSecond);
        const double error = radial / speed - field(cell);
        squaredError += error * error;
        maximumError = std::max(maximumError, std::abs(error));
    }
    // A one-sided quadratic reconstruction at a panel corner loses one
    // order after taking the divergence. Its area fraction is O(angle²).
    const auto description = std::format("Width {}, quadratic latitude forcing, amplitude {} m/s", width, speed);
    requireSimulationNear(failures, description.c_str(), std::sqrt(squaredError / columns), 0., solidAngle,
                          "relative root mean square");
    requireSimulationNear(failures, description.c_str(), maximumError, 0., std::sqrt(solidAngle), "relative peak");
}

void checkColumns(int& failures, unsigned width) {
    const auto grid = world::buildWorldGrid(width, radii, 6.e6);
    const auto columns = grid->totalCellCount;
    std::vector<MantleResponse> responses(columns * 4, {4000., 0., 1.e21});
    // A tilted linear field gives a known normal slope even where the
    // centre-to-centre difference has the opposite sign.
    const auto axis = world::normalizeVector({1., 2., 3.});
    const auto peak = world::locateSurfaceCell(*grid, axis);
    const auto trough = world::locateSurfaceCell(*grid, world::scaleVector(axis, -1.));
    // Height-weighted forcing differences across the three internal
    // spheres alternate +, -, +. The two tubes on an interior side reinforce.
    for (unsigned cell = 0; cell < columns; ++cell) {
        const double projection = world::computeDotProduct(grid->cellDirections[cell], axis);
        responses[cell].buoyancyMetersPerSecondSquared = 0.01 * projection;
        responses[columns + cell].buoyancyMetersPerSecondSquared = -0.005 * projection;
        responses[3 * columns + cell] = {3900., 0.02 * projection, 0.1};
        responses[2 * columns + cell].dynamicViscosityPascalSeconds = 0.2;
    }
    const auto motions = planet::mantleCirculation(*grid, responses).value();
    bool reciprocal = true;
    bool correctSigns = true;
    double maximumImbalance = 0., maximumVelocityError = 0.;
    unsigned seams = 0;
    for (unsigned index = 0; index < motions.size(); ++index) {
        const auto cell = index % columns, layer = index / columns;
        const auto address = world::columnAddress(*grid, grid->transitionIntervals + layer, cell);
        const auto faces = world::faceParts(*grid, {}, address);
        const auto& rates = motions[index].outwardVolumeRateCubicMetersPerSecond;
        if (layer < 3 && (cell == peak || cell == trough)) {
            const bool shouldRise = (cell == trough) == (layer == 1);
            correctSigns &= shouldRise ? rates[5] > 0. : rates[5] < 0.;
        }
        double sum = 0., maximumRate = 0.;
        for (const auto& face : faces) {
            const double rate = rates[face.side];
            maximumRate = std::max(maximumRate, std::abs(rate));
            sum += rate;
            if ((face.side == 4 && layer == 0) || (face.side == 5 && layer == 3)) {
                reciprocal &= rate == 0.;
                continue;
            }
            const auto target = face.neighbor.value();
            const auto neighbor = world::surfaceIndex(width, target.block, target.root[0], target.root[1]);
            const auto other = (target.root[2] - grid->transitionIntervals) * columns + neighbor;
            reciprocal &= rate == -motions.at(other).outwardVolumeRateCubicMetersPerSecond[face.neighborSide];
            if (face.side < 4) {
                seams += address.block != target.block;
                const double slope =
                    world::computeDotProduct(face.outwardAreaVectorSquareMeters, axis) / face.areaSquareMeters;
                const bool shouldExit = layer % 2 == 0 ? slope > 0. : slope < 0.;
                correctSigns &= shouldExit ? rate > 0. : rate < 0.;
            }
        }

        // Independent local normals from the planes through each angular midpoint.
        const auto radial = grid->cellDirections[cell];
        const auto velocity = motions[index].velocityMetersPerSecond;
        const double speed = world::computeVectorLength(velocity);
        if (!(speed > 0. && maximumRate > 0.)) {
            requireSimulationCondition(failures, false, "Missing velocity or rates under nonzero forcing");
            return;
        }
        maximumImbalance = std::max(maximumImbalance, std::abs(sum) / maximumRate);
        const auto checkProjection = [&](unsigned side, world::Vector3Double normal) {
            const double expected =
                0.5 * (rates[side + 1] / faces[side + 1].areaSquareMeters - rates[side] / faces[side].areaSquareMeters);
            const double actual = world::computeDotProduct(velocity, world::normalizeVector(normal));
            maximumVelocityError = std::max(maximumVelocityError, std::abs(actual - expected) / speed);
        };
        checkProjection(
            0, world::orientVector(address.block, 1., 0., -world::tangentCoordinate(address.root[0] + 0.5, width)));
        checkProjection(
            2, world::orientVector(address.block, 0., 1., -world::tangentCoordinate(address.root[1] + 0.5, width)));
        checkProjection(4, radial);
    }
    const auto description = std::format("Width {}, 4 shells, {} directed panel joins", width, seams);
    requireSimulationCondition(
        failures, reciprocal && correctSigns && seams == 2 * 12 * width * 4,
        (description + ", every shared face has opposite signed flow and closed boundaries").c_str());
    // Four additions on each radial face, then summation over six faces.
    requireSimulationNear(failures, description.c_str(), maximumImbalance, 0.,
                          16. * std::numeric_limits<double>::epsilon(), "of local peak rate");
    // Match the independent world quadrature's relative area tolerance.
    requireSimulationNear(failures, description.c_str(), maximumVelocityError, 0., 2.e-13, "of local speed");
}

} // namespace

int runMantleLoopRatesTests();

int runMantleCirculationTests() {
    int failures = runMantleLoopRatesTests();
    checkPressure(failures);
    checkStationary(failures);
    checkPerturbation(failures);
    checkZonalFlow(failures, 16);
    checkZonalFlow(failures, 32);
    for (unsigned width : {1u, 2u, 3u, 7u}) {
        checkColumns(failures, width);
    }
    return failures;
}

} // namespace derivean::simulation::test
