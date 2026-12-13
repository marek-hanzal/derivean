// 879 lines. One equal-density fixture follows both interface loads through relaxation, seams and joint bounds.
#include "SimulationTestSupport.hpp"
#include "buoyancy-spectrum/fn/BuoyancySpectrum.hpp"
#include "free-surface/fn/FreeSurface.hpp"
#include "free-surface/fn/SurfaceInputs.hpp"
#include "isostatic-transfer/fn/IsostaticTransfer.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "mantle-transport/schema/MantleWorkspace.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "silicate-strength/constant/StrengthReference.hpp"
#include "thermal-evolution/schema/SilicateColumnState.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::test {
namespace {

constexpr double density = 3300.;
constexpr double gravity = 10.;
constexpr double viscosity = 1.e21;

struct SurfaceCase {
    const world::WorldGrid& grid;
    planet::MantleNetwork network{};
    planet::SilicateColumnState columns{};
    planet::MantleWorkspace workspace{};
    std::vector<double> changes{};
};

SurfaceCase surfaceCase(const world::WorldGrid& grid) {
    const auto count = grid.totalCellCount;
    SurfaceCase state{grid};
    state.network.densityKilogramsPerCubicMeter = density;
    state.network.basalDensityKilogramsPerCubicMeter = density;
    state.network.gravityMetersPerSecondSquared = gravity;
    state.network.basalGravityMetersPerSecondSquared = gravity;
    state.columns.meltMassFraction.resize(4 * count);
    state.columns.heightMeters.resize(count);
    state.columns.basalDisplacementsMeters.resize(count);
    state.workspace.responses.resize(4 * count, {density, 0., viscosity});
    state.changes.resize(count);
    for (unsigned cell = 0; cell < count; ++cell) {
        const auto adjacent = world::surfaceNeighbors(grid, cell);
        for (unsigned side = 0; side < 4; ++side) {
            const auto other = adjacent[side];
            if (other > cell) {
                const auto neighbors = world::surfaceNeighbors(grid, other);
                const auto reverse = std::ranges::find(neighbors, cell) - neighbors.begin();
                state.network.edges.push_back({cell, other, side, static_cast<unsigned>(reverse)});
            }
        }
    }
    state.network.spectrum = planet::prepareBuoyancySpectrum(grid, state.network.edges);
    return state;
}

bool request(SurfaceCase& state, double seconds) {
    return planet::requestReliefTransfer(state.grid, state.network, state.columns, state.workspace.responses, seconds,
                                         state.workspace);
}

bool limit(SurfaceCase& state) {
    auto& plate = state.workspace.plate;
    return planet::limitSurfaceTransfer(state.grid, state.network.edges, state.columns.heightMeters, density,
                                        plate.sections, plate.mobility, plate.basalMobility, plate.exchange,
                                        state.workspace.surfaceKilograms, state.workspace.basalKilograms);
}

bool stationary(const SurfaceCase& state) {
    const auto zero = [](double mass) {
        return mass == 0.;
    };
    return std::ranges::all_of(state.workspace.surfaceKilograms, zero) &&
           std::ranges::all_of(state.workspace.basalKilograms, zero);
}

// At equal density both volumes contribute to the surface, even for opposing flows.
void collectChanges(SurfaceCase& state) {
    std::ranges::fill(state.changes, 0.);
    for (std::size_t index = 0; index < state.network.edges.size(); ++index) {
        const auto& edge = state.network.edges[index];
        const double mass = state.workspace.surfaceKilograms.at(index) + state.workspace.basalKilograms.at(index);
        state.changes[edge.first] -= mass;
        state.changes[edge.second] += mass;
    }
}

bool measure(SurfaceCase& state, double seconds) {
    if (!request(state, seconds) || !limit(state)) {
        return false;
    }
    collectChanges(state);
    return true;
}

double massChange(double area, double radius, double height) {
    const double ratio = height / radius;
    return density * area * height * (1. + ratio + ratio * ratio / 3.);
}

void checkSector(int& failures) {
    constexpr double radius = planet::planetReferenceRadiusMeters, area = 5.e10;
    for (double height : {-40'000., -0.125, -1.e-14, 1.e-14, 0.125, 40'000.}) {
        const double mass = massChange(area, radius, height);
        // Allow forward expansion and inverse rounding even far below one radius unit in the last place.
        requireSimulationNear(failures, std::format("Sector mass change {} kg", mass).c_str(),
                              planet::surfaceHeightMeters(radius, area, density, mass).value(), height,
                              8. * std::numeric_limits<double>::epsilon() * std::abs(height), "m");
    }
    requireSimulationCondition(failures, planet::surfaceHeightMeters(radius, area, density, 0.) == 0.,
                               "No mass change gives exact zero");
    requireSimulationCondition(failures,
                               !planet::surfaceHeightMeters(radius, area, density, -density * area * radius) &&
                                   !planet::surfaceHeightMeters(radius, 0., density, 1.) &&
                                   !planet::surfaceHeightMeters(radius, area, -1., 1.),
                               "Reject negative final sector volume, missing area and negative density");
}

// Crameri et al. (2012), Case 1 geometry and mantle viscosity, with the
// homogeneous half-space rate (10). Figure 2 includes a stiff lid.
void checkCosine(int& failures, unsigned width) {
    constexpr double wavelength = 2.8e6, amplitude = 700.;
    constexpr double relaxation = 4. * std::numbers::pi * viscosity / (density * gravity * wavelength);
    const double radius = width * wavelength / (2. * std::numbers::pi);
    const std::array radii{0.5 * radius, 0.75 * radius, 0.9 * radius, 0.98 * radius, radius, 1.2 * radius};
    const auto grid = world::buildWorldGrid(width, radii, radius);
    auto state = surfaceCase(*grid);
    const auto peak = width * width / 2;
    for (unsigned cell = 0; cell < grid->totalCellCount; ++cell) {
        const auto direction = grid->cellDirections[cell];
        state.columns.heightMeters[cell] =
            amplitude * std::cos(width * std::atan2(direction.coordinateY, direction.coordinateX));
    }
    // One relaxation time. Resolve the decay with 16 increments below the stability bound.
    for (unsigned step = 0; step < 16; ++step) {
        if (!measure(state, relaxation / 16.)) {
            requireSimulationCondition(failures, false, "Cosine relaxation accepted");
            return;
        }
        for (unsigned cell = 0; cell < grid->totalCellCount; ++cell) {
            const double area = grid->cellAreasSquareMeters[cell];
            const double mass = massChange(area, radius, state.columns.heightMeters[cell]) + state.changes[cell];
            state.columns.heightMeters[cell] = planet::surfaceHeightMeters(radius, area, density, mass).value();
        }
    }
    // Latitude distortion across the central patch is quadratic in the sample angle.
    const double angle = std::numbers::pi / (2. * width);
    requireSimulationNear(failures, std::format("Width {}, cosine at {} s", width, relaxation).c_str(),
                          state.columns.heightMeters[peak], amplitude / std::numbers::e, amplitude * angle * angle,
                          "m");
}

// A unit impulse has two orthogonal unit differences at the centre.
// Each of its four neighbours has only one, in two of four pairs.
// The projected centre spacing is R sin(pi / (2 W)) at both ends.
double centralImpulseWaveNumber(const world::WorldGrid& grid) {
    const auto center = grid.panelWidth * grid.panelWidth / 2;
    const double ratio = grid.cellAreasSquareMeters[center + 1] / grid.cellAreasSquareMeters[center];
    return std::sqrt(2. * (1. + ratio)) /
           (grid.planetRadiusMeters * std::sin(std::numbers::pi / (2. * grid.panelWidth)));
}

std::size_t edgeIndex(const SurfaceCase& state, unsigned first, unsigned second) {
    return std::ranges::find_if(state.network.edges,
                                [&](const auto& edge) {
                                    return edge.first == first && edge.second == second;
                                }) -
           state.network.edges.begin();
}

struct LoadHeights {
    double surfaceMeters;
    double basalMeters;
};

// Lorentz work (Squires et al., A4) with depth x = k z measured down from the surface, t = k D.
// At equal viscosities the unit basal mode in the lid is [(1+t)sinh(x) - x cosh(x)] / [sinh(t) - t exp(-t)].
// This satisfies Bertin et al. B4-B5 with zero surface speed and continuous shear into the decaying half-space.
// Subtract its share of the homogeneous mode P(x) = (1+x)exp(-x) (Eksinchol et al., Appendix A, (2))
// to get unit surface speed at fixed base. Below the lid only the value and slope at the base are needed.
double basalSlope(double depth) {
    return 2. * depth / (std::expm1(2. * depth) - 2. * depth);
}

LoadHeights deepImpulse(int& failures, const world::WorldGrid& grid, double acceleration, bool freeFilm) {
    const double waveNumber = centralImpulseWaveNumber(grid);
    const auto& radii = grid.sphericalRadiiMeters;
    const double depth = waveNumber * (radii[4] - radii[3]);
    const double share = (1. + depth) * std::exp(-depth);
    // With zero shear at both ends the basal mode is [(1+t coth(t))sinh(x) - x cosh(x)] / sinh(t).
    // Reflect it about the midplane for the other mode. The 1e-24 ratio changes the mean weights by < 2e-25.
    const double sine = std::sinh(depth);
    const double baseSlope = freeFilm ? depth / (sine * sine) : basalSlope(depth);
    const double surfaceSlope =
        freeFilm ? -std::cosh(depth) * baseSlope : -depth * std::exp(-depth) - share * baseSlope;
    // Integrate each pair of subintervals with a quadratic. Even a micrometre of
    // residual head could dominate the short pulse when converted to a sector mass.
    const auto integrate = [&](unsigned pairs) {
        const auto intervals = 2 * pairs;
        const double spacing = (radii[3] - radii[2]) / intervals;
        double surface = 0., basal = 0.;
        for (unsigned sample = 0; sample <= intervals; ++sample) {
            const double below = waveNumber * sample * spacing;
            const double weight = sample == 0 || sample == intervals ? 1. : (sample % 2 ? 4. : 2.);
            const double weightedDecay = weight * std::exp(-below);
            surface += surfaceSlope * below * weightedDecay;
            basal += (1. + (1. + baseSlope) * below) * weightedDecay;
        }
        const double scale = spacing * acceleration / (3. * gravity);
        return LoadHeights{surface * scale, basal * scale};
    };
    const auto coarse = integrate(512);
    const auto fine = integrate(1024);
    requireSimulationNear(failures, "Surface work of the 100 kg/m³ load", coarse.surfaceMeters, fine.surfaceMeters,
                          1.e-9, "m");
    requireSimulationNear(failures, "Basal work of the 100 kg/m³ load", coarse.basalMeters, fine.basalMeters, 1.e-9,
                          "m");
    return fine;
}

void checkShortPulse(int& failures, SurfaceCase& state, double relaxation, double massPerMeter, double ratio,
                     LoadHeights support) {
    const auto count = state.grid.totalCellCount;
    const auto center = state.grid.panelWidth * state.grid.panelWidth / 2;
    const double scaledDepth = state.grid.panelWidth / 64.;
    const double share = (1. + scaledDepth) * std::exp(-scaledDepth);
    const auto east = edgeIndex(state, center, center + 1);
    for (auto& response : std::span{state.workspace.responses}.subspan(2 * count, count)) {
        response.dynamicViscosityPascalSeconds = viscosity * ratio;
    }
    constexpr double seconds = 0.125;
    // Differences Fbb - Fhb and Fhh - Fhb, then Fhb at the response scale W/R.
    // In the free-film limit the two differences coincide (Bertin et al., 2020, (3a,b)).
    const double sine = std::sinh(scaledDepth);
    const double cosine = std::cosh(scaledDepth);
    const double depthFactor = scaledDepth * std::exp(-scaledDepth);
    const double basalExcess = ratio == 1. ? 0.5 * ((1. - share) * (1. - share) + depthFactor * depthFactor)
                                           : (cosine - 1.) / (sine + scaledDepth);
    const double surfaceExcess = ratio == 1. ? 1. - share : basalExcess;
    const double common =
        ratio == 1. ? share : (sine + scaledDepth * cosine) / (sine * sine - scaledDepth * scaledDepth);
    // Each of the four identical walls supplies one quarter of the central impulse.
    const double massScale = massPerMeter * seconds / (4. * relaxation);
    // First keep the surface flat. Then cancel Qh with height to isolate the basal pulse.
    for (double height : {0., support.surfaceMeters}) {
        state.columns.heightMeters[center] = height;
        if (!request(state, seconds)) {
            requireSimulationCondition(failures, false, "Basal pulse accepted");
            break;
        }
        const double upper = state.workspace.surfaceKilograms.at(east);
        const double basal = state.workspace.basalKilograms.at(east);
        const auto inputs = std::format("Basal pulse, {} s, viscosity ratio {}, height {} m, upper {} kg, basal {} kg",
                                        seconds, ratio, height, upper, basal);
        requireSimulationCondition(failures, upper > 0. && basal < -upper, inputs.c_str());
        const auto& exchange = state.workspace.plate.exchange.at(center);
        const double netSurface = support.surfaceMeters - height;
        requireSimulationNear(failures, ("Surface drive from " + inputs).c_str(), -exchange.excessHeadMeters,
                              netSurface, 1.e-9, "m");
        requireSimulationNear(failures, ("Basal drive from " + inputs).c_str(),
                              -exchange.basalLoadPascals / (density * gravity), support.basalMeters, 1.e-9, "m");
        // The fastest mode traverses < 5e-10 decay times. Keep the 0.1 mm bound in equivalent basal load.
        const double thinning = support.basalMeters - (surfaceExcess / basalExcess) * netSurface;
        const double uplift = support.basalMeters + (1. + surfaceExcess / common) * netSurface;
        requireSimulationNear(failures, ("Thinning from " + inputs).c_str(), upper / (massScale * basalExcess),
                              thinning, 1.e-4, "m");
        requireSimulationNear(failures, ("Uplift from " + inputs).c_str(), -(upper + basal) / (massScale * common),
                              uplift, 1.e-4, "m");
        requireSimulationCondition(failures,
                                   limit(state) && state.workspace.surfaceKilograms.at(east) == upper &&
                                       state.workspace.basalKilograms.at(east) == basal,
                                   "Uncorrected pressure pulse survives the bounds");
    }
    state.columns.heightMeters[center] = 0.;
}

// With Kb = 0 the combination b - p h has no restoring force. Apply a local upper-layer
// acceleration, then set h = (Qh + p Qb) / Kh so that only this neutral mode moves.
void checkNeutralMode(int& failures, SurfaceCase& state, double relaxation, double massPerMeter) {
    const auto& grid = state.grid;
    const auto center = grid.panelWidth * grid.panelWidth / 2;
    const double depth = grid.panelWidth / 64.;
    const double share = (1. + depth) / std::exp(depth);
    const double determinant = 0.5 * (1. - (1. + 2. * depth) / std::exp(2. * depth));
    constexpr double acceleration = 0.002;
    const double thickness = grid.planetRadiusMeters - grid.sphericalRadiiMeters[3];
    // Integrate P and the unit basal mode over the lid at the load wave number.
    const double waveNumber = centralImpulseWaveNumber(grid);
    const double span = waveNumber * thickness;
    const double factor = acceleration / (gravity * waveNumber);
    const double homogeneous = factor * (2. - (2. + span) * std::exp(-span));
    const double halfSine = std::sinh(0.5 * span);
    const double basal = factor * ((2. + span) * 2. * halfSine * halfSine - span * std::sinh(span)) /
                         (std::sinh(span) - span * std::exp(-span));
    const double surface = homogeneous - (1. + span) * std::exp(-span) * basal;
    std::ranges::fill(state.columns.heightMeters, 0.);
    state.columns.heightMeters[center] = surface + share * basal;
    state.workspace.responses[3 * grid.totalCellCount + center].buoyancyMetersPerSecondSquared = acceleration;
    requireSimulationCondition(failures, measure(state, relaxation), "Neutral mode at one surface decay time");
    // Fbb - p² multiplies the full step, even when the fast exponential is capped.
    // Allow cancellation in the independent determinant and the opposed volume changes.
    const double scale = massPerMeter * basal / 4.;
    const double heightTolerance =
        32. * std::numeric_limits<double>::epsilon() * acceleration * thickness / (2. * gravity);
    const auto& exchange = state.workspace.plate.exchange.at(center);
    requireSimulationNear(failures, "Surface work in neutral mode", exchange.upperSupportMeters, surface,
                          heightTolerance, "m");
    requireSimulationNear(failures, "Basal work in neutral mode", -exchange.basalLoadPascals / (density * gravity),
                          basal, heightTolerance, "m");
    const double tolerance = massPerMeter * heightTolerance / 4.;
    const auto east = edgeIndex(state, center, center + 1);
    requireSimulationNear(failures, "Thinning with a stationary surface", state.workspace.surfaceKilograms.at(east),
                          determinant * scale, tolerance, "kg");
    requireSimulationNear(failures, "Rising base with a stationary surface", state.workspace.basalKilograms.at(east),
                          -determinant * scale, tolerance, "kg");
    requireSimulationNear(failures, "No net surface volume change", state.changes[center], 0., 4. * tolerance, "kg");
}

void checkUplift(int& failures) {
    const auto grid = world::buildWorldGrid(15, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto state = surfaceCase(*grid);
    const auto count = grid->totalCellCount;
    const auto center = grid->panelWidth * grid->panelWidth / 2;
    const auto radius = grid->planetRadiusMeters;
    const double waveNumber = grid->panelWidth / radius;
    constexpr double acceleration = gravity * 100. / density; // Crameri Case 2 density contrast
    const double relaxation = 2. * viscosity * waveNumber / (density * gravity);
    const auto support = deepImpulse(failures, *grid, acceleration, false);
    // All four sides of a central panel square subtend 2 atan(sin(a))
    // and span a perpendicular chord of 2 sin(a) at half-angle a.
    const double halfAngle = std::numbers::pi / (4. * grid->panelWidth);
    const double projection = std::sin(halfAngle);
    const double side = 2. * halfAngle * radius;
    const double massPerMeter = 2. * density * side * side * std::atan(projection) / projection;
    auto& buoyancy = state.workspace.responses[2 * count + center].buoyancyMetersPerSecondSquared;
    // Both loads contribute to uplift. Propagate them at W/R after projection at the impulse wave number.
    const double scaledDepth = grid->panelWidth / 64.;
    const double share = (1. + scaledDepth) * std::exp(-scaledDepth);
    buoyancy = acceleration;
    const double expected = support.surfaceMeters + share * support.basalMeters;
    checkShortPulse(failures, state, relaxation, massPerMeter, 1., support);
    checkShortPulse(failures, state, relaxation, massPerMeter, 1.e-24,
                    deepImpulse(failures, *grid, acceleration, true));
    // With a homogeneous half-space, compare both sides of the gravity
    // timescale (Singla et al., (1), gravity term) and the viscous branch using the same body force.
    const double gravityTime = 1. / std::sqrt(gravity * waveNumber);
    const double crossover = density * gravity * gravityTime / (2. * waveNumber);
    for (double contrast : {0.5, 1., 2.}) {
        for (auto& response : std::span{state.workspace.responses}.last(2 * count)) {
            response.dynamicViscosityPascalSeconds = crossover * contrast;
        }
        requireSimulationCondition(failures, measure(state, 0.01 * gravityTime), "Molten load accepted");
        const double decay = 1. - std::exp(-0.01 / std::max(contrast, 1.));
        requireSimulationNear(failures, std::format("Viscosity {} Pa s", crossover * contrast).c_str(),
                              state.changes[center] / (massPerMeter * decay), expected, 1.e-4, "m");
    }
    for (auto& response : std::span{state.workspace.responses}.last(2 * count)) {
        response.dynamicViscosityPascalSeconds = viscosity;
    }
    for (double sign : {1., -1.}) {
        buoyancy = sign * acceleration;
        const double massScale = massPerMeter * (1. - std::exp(-0.01));
        requireSimulationCondition(failures, measure(state, 0.01 * relaxation), "Subsurface load accepted");
        requireSimulationNear(failures, "Signed uplift from both loads", state.changes[center] / massScale,
                              sign * expected, 1.e-4, "m");
        // Cancel the surface load with height. Only the opening pressure budget can now supply
        // the opposing upper motion. Double that demand with an upper potential in either direction.
        state.columns.heightMeters[center] = sign * support.surfaceMeters;
        requireSimulationCondition(failures, request(state, 0.01 * relaxation), "Compensated pulse accepted");
        requireSimulationNear(failures, "Flat upper head", state.workspace.plate.exchange.at(center).excessHeadMeters,
                              0., 1.e-9, "m");
        const auto opening = state.workspace.surfaceKilograms;
        const auto lowerOpening = state.workspace.basalKilograms;
        requireSimulationCondition(failures, sign * opening.at(edgeIndex(state, center, center + 1)) > 0.,
                                   "Upper stock opposes the basal pulse in either direction");
        // At equal densities the surface mode decays exponentially and the neutral
        // mode integrates its initial rate. Apply the opposite tractions from checkMobility.
        const double thicknessShare = 1. - share;
        const double determinant = 0.5 * (1. - (1. + 2. * scaledDepth) * std::exp(-2. * scaledDepth));
        const double response = -std::expm1(-0.01) * thicknessShare;
        const double ratio = (share * response - 0.01 * determinant) / (thicknessShare * response + 0.01 * determinant);
        for (std::size_t edge = 0; edge < opening.size(); ++edge) {
            state.workspace.surfaceKilograms[edge] *= 2.;
            state.workspace.basalKilograms[edge] += opening[edge] * ratio;
        }
        requireSimulationCondition(failures, limit(state) && state.workspace.surfaceKilograms == opening,
                                   "The opening pressure budget bounds the doubled upper request");
        // Allow independent rounding of the exponential and determinant, plus adding and undoing the potential.
        for (auto neighbor : world::surfaceNeighbors(*grid, center)) {
            const auto edge = edgeIndex(state, std::min(center, neighbor), std::max(center, neighbor));
            requireSimulationNear(failures, "Removing the excess potential restores basal flow",
                                  state.workspace.basalKilograms.at(edge), lowerOpening.at(edge),
                                  16. * std::numeric_limits<double>::epsilon() * std::abs(lowerOpening.at(edge)), "kg");
        }
        collectChanges(state);
        requireSimulationNear(failures, "Basal support inferred from signed mass received",
                              state.changes[center] / massScale, sign * share * support.basalMeters, 1.e-4, "m");
        state.columns.heightMeters[center] = 0.;
        requireSimulationCondition(failures, sign * state.changes[center] > 0.,
                                   "Limited surface follows the deep force");
    }
    buoyancy = acceleration;
    requireSimulationCondition(failures, measure(state, 0.01 * relaxation), "Light column uplift");
    for (unsigned cell = 0; cell < count; ++cell) {
        state.columns.heightMeters[cell] =
            planet::surfaceHeightMeters(radius, grid->cellAreasSquareMeters[cell], density, state.changes[cell])
                .value();
    }
    buoyancy = 0.;
    requireSimulationCondition(failures,
                               state.columns.heightMeters[center] > 0. && measure(state, 0.01 * relaxation) &&
                                   state.changes[center] < 0.,
                               "Removing the light anomaly reverses the transfer at the uplifted peak");
    checkNeutralMode(failures, state, relaxation, massPerMeter);
}

void checkLayerSupport(int& failures) {
    constexpr unsigned width = 7;
    const auto grid = world::buildWorldGrid(width, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto state = surfaceCase(*grid);
    const auto count = grid->totalCellCount;
    const auto center = width * width / 2;
    const auto& radii = grid->sphericalRadiiMeters;
    // The constant and unloaded layers have k = 0. No pressure drop
    // remains even though each column has nonzero vertical support.
    constexpr double deepAcceleration = 0.001, surfaceAcceleration = -0.002;
    for (unsigned cell = 0; cell < count; ++cell) {
        state.workspace.responses[cell].buoyancyMetersPerSecondSquared = deepAcceleration;
        state.workspace.responses[3 * count + cell].buoyancyMetersPerSecondSquared = surfaceAcceleration;
    }
    const double deepLoad = deepAcceleration * (radii[1] - radii[0]) / gravity;
    const double lidLoad = surfaceAcceleration * (radii[4] - radii[3]) / gravity;
    const double uniform = deepLoad + lidLoad;
    requireSimulationCondition(failures, request(state, 1.e10) && stationary(state),
                               "Uniform buoyancy leaves every wall stationary");
    // Impose a different horizontal scale only just beneath the lid.
    // For the impulse use the primitive at both endpoints, away from k = 0.
    state.workspace.responses[2 * count + center].buoyancyMetersPerSecondSquared = 0.003;
    const double waveNumber = centralImpulseWaveNumber(*grid);
    const double thickness = radii[4] - radii[3];
    const double span = waveNumber * thickness;
    const double slope = basalSlope(span);
    const auto remaining = [&](double depth, double derivative) {
        return (2. + depth + derivative * (1. + depth)) / (std::exp(depth) * waveNumber);
    };
    const auto integral = [&](double origin, double derivative) {
        return 0.003 *
               (remaining((origin - radii[3]) * waveNumber, derivative) -
                remaining((origin - radii[2]) * waveNumber, derivative)) /
               gravity;
    };
    const double basal = integral(radii[3], slope);
    const double surface = integral(radii[4], 0.) - (1. + span) * std::exp(-span) * basal;
    // At k = 0 the surface mode is 1 - z/D. Its mean is the value at the layer midpoint.
    const double below = radii[3] - 0.5 * (radii[0] + radii[1]);
    const double uniformSurface = 0.5 * lidLoad - deepLoad * below / thickness;
    requireSimulationCondition(failures, request(state, 1.e10), "Accept independent layer wave numbers");
    // Allow geometry and exponential rounding through the endpoint difference.
    const double tolerance = 32. * std::numeric_limits<double>::epsilon() * (uniform + surface + basal);
    for (unsigned cell : {center, center + 1}) {
        const auto& exchange = state.workspace.plate.exchange.at(cell);
        const double support = uniform + (cell == center ? surface + basal : 0.);
        const double upper = uniformSurface + (cell == center ? surface : 0.);
        const auto label = std::format("Cell {}, impulse in layer 2", cell);
        requireSimulationNear(failures, label.c_str(), exchange.dynamicSupportMeters, support, tolerance, "m");
        requireSimulationNear(failures, "Surface work including deep shear", exchange.upperSupportMeters, upper,
                              tolerance, "m");
        requireSimulationNear(failures, "Head at fixed base", exchange.excessHeadMeters, -upper, tolerance, "m");
        const double weight = density * gravity;
        requireSimulationNear(failures, "Basal load", exchange.basalLoadPascals, (upper - support) * weight,
                              tolerance * weight, "Pa");
    }
}

void checkPanels(int& failures, unsigned width) {
    const auto grid = world::buildWorldGrid(width, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto state = surfaceCase(*grid);
    const auto axis = world::normalizeVector({2., -1., 3.});
    for (unsigned cell = 0; cell < grid->totalCellCount; ++cell) {
        const double projection = world::computeDotProduct(grid->cellDirections[cell], axis);
        state.columns.heightMeters[cell] = projection * projection - 1. / 3.;
    }
    requireSimulationCondition(failures, measure(state, 1.e100), "Long interval on tilted degree two harmonic");
    // The negative unit-sphere Laplacian is six times this field.
    const double scale = std::numbers::pi / (2. * width);
    double maximum = 0., squares = 0.;
    for (unsigned cell = 0; cell < grid->totalCellCount; ++cell) {
        const double expected = -6. * scale * scale / 16. * density * grid->cellAreasSquareMeters[cell];
        const double error = state.changes[cell] / expected - state.columns.heightMeters[cell];
        maximum = std::max(maximum, std::abs(error));
        squares += error * error;
    }
    // One-sided corner interpolation loses one order after divergence.
    requireSimulationNear(failures, "Tilted harmonic including panel corners", maximum, 0., scale, "of amplitude");
    requireSimulationNear(failures, "Tilted harmonic across panels", std::sqrt(squares / grid->totalCellCount), 0.,
                          scale * scale, "of amplitude");
}

void checkMobility(int& failures) {
    constexpr unsigned width = 5;
    const auto grid = world::buildWorldGrid(width, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto state = surfaceCase(*grid);
    // Across +X to +Z at the middle of the seam. The two panel axes turn by a quarter turn.
    const auto first = world::surfaceIndex(width, 0, width / 2, width - 1);
    const auto second = world::surfaceIndex(width, 4, width - 1, width / 2);
    const auto index = edgeIndex(state, first, second);
    if (index == state.network.edges.size()) {
        requireSimulationCondition(failures, false, "Rotated seam joins +X and +Z");
        return;
    }
    for (unsigned layer : {2u, 3u}) {
        state.workspace.responses[layer * grid->totalCellCount + second].dynamicViscosityPascalSeconds = 3. * viscosity;
    }
    // Endpoints are proportional to (1, ±tan(a), 1). The centres lie a on either side of the seam.
    const double halfAngle = std::numbers::pi / (4. * width);
    const double widthToDistance = std::atan(std::tan(halfAngle) / std::sqrt(2.)) / std::sin(halfAngle);
    const double wavelength = 2. * std::numbers::pi * grid->planetRadiusMeters / width;
    const double massPerMeter = density * wavelength * wavelength / 16. * widthToDistance;
    const double relaxation = 4. * std::numbers::pi * (2. * viscosity) / (density * gravity * wavelength);
    const double shortInterval = relaxation * std::log(16. / 15.);
    // In a homogeneous half-space b follows a fraction p of h (Eksinchol et al., Appendix A, (2)).
    // The remaining b - p h has zero restoring force and responds at its initial rate even on capped steps.
    const double depth = width / 64.;
    const double share = (1. + depth) / std::exp(depth);
    const double thicknessShare = -std::expm1(std::log1p(depth) - depth);
    const double depthFactor = depth / std::exp(depth);
    const double determinant = 0.5 * (thicknessShare * (1. + share) + depthFactor * depthFactor);
    auto& plate = state.workspace.plate;
    plate.exchange.resize(grid->totalCellCount);
    // Allow rounding of the independent angular geometry, logarithm and exponential.
    constexpr double relativeTolerance = 32. * std::numeric_limits<double>::epsilon();
    for (double seconds : {0., shortInterval, relaxation}) {
        // At log(16/15) relaxation times the remaining amplitude is 15/16.
        // At one relaxation time the numerical bound already applies.
        const double fraction = seconds == shortInterval ? 1. / 32. : 1. / 16.;
        const double response = seconds == 0. ? 0.5 / relaxation : fraction / seconds;
        // A unit upper potential changes the two interface pressures by +density and -density.
        const double residual = determinant * 0.5 / relaxation;
        const double upperMobility = massPerMeter / gravity * (thicknessShare * thicknessShare * response + residual);
        const double basalMobility = massPerMeter / gravity * (share * thicknessShare * response - residual);
        for (double drop : {-10., 0., 10.}) {
            state.columns.heightMeters[first] = drop;
            plate.exchange[first] = {99., 10., 20., 30., 40., 0., 0., 90., 80., 70.};
            if (!request(state, seconds)) {
                requireSimulationCondition(failures, false, "Accept seam pressure request");
                return;
            }
            const auto& column = plate.exchange[first];
            requireSimulationCondition(failures,
                                       column.excessHeadMeters == drop && column.maximumFallMeters == 0. &&
                                           column.maximumRiseMeters == 0. && column.incomingKilograms == 0. &&
                                           column.outgoingKilograms == 0. && column.incomingFraction == 1. &&
                                           column.outgoingFraction == 1. && column.upperSupportMeters == 0. &&
                                           column.dynamicSupportMeters == 0. && column.basalLoadPascals == 0.,
                                       "Pressure preparation resets all bounds and demands");
            const auto inputs = std::format("+X to +Z, {} s, {} J/kg", seconds, drop * gravity);
            requireSimulationNear(failures, inputs.c_str(), plate.mobility.at(index), upperMobility,
                                  upperMobility * relativeTolerance, "kg s/m²");
            requireSimulationNear(failures, inputs.c_str(), plate.basalMobility.at(index), basalMobility,
                                  std::abs(basalMobility) * relativeTolerance, "kg s/m²");
            const double upper = state.workspace.surfaceKilograms.at(index);
            const double basal = state.workspace.basalKilograms.at(index);
            const double mass = upper + basal;
            if (seconds == 0. || drop == 0.) {
                requireSimulationCondition(
                    failures, upper == 0. && basal == 0. && std::signbit(mass) == std::signbit(drop), inputs.c_str());
            } else {
                const double expectedMass = massPerMeter * drop * fraction;
                requireSimulationNear(failures, "Upper wall", upper, thicknessShare * expectedMass,
                                      std::abs(thicknessShare * expectedMass) * relativeTolerance, "kg");
                requireSimulationNear(failures, "Basal wall", basal, share * expectedMass,
                                      std::abs(share * expectedMass) * relativeTolerance, "kg");
                requireSimulationNear(failures, inputs.c_str(), mass, expectedMass,
                                      std::abs(expectedMass) * relativeTolerance, "kg");
            }
        }
    }
}

void checkCorrection(int& failures) {
    const auto grid = world::buildWorldGrid(5, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto state = surfaceCase(*grid);
    auto& heights = state.columns.heightMeters;
    auto& requests = state.workspace.surfaceKilograms;
    auto& exchange = state.workspace.plate.exchange;
    const auto center = grid->panelWidth * grid->panelWidth / 2;
    const auto neighbors = world::surfaceNeighbors(*grid, center);
    const auto west = edgeIndex(state, neighbors[0], center);
    const auto east = edgeIndex(state, center, neighbors[1]);
    const auto north = edgeIndex(state, center, neighbors[3]);
    heights[neighbors[0]] = -8.;
    heights[neighbors[1]] = 2.;
    heights[neighbors[3]] = 8.;
    heights[world::surfaceNeighbors(*grid, neighbors[1])[1]] = 20.;
    if (!request(state, 1.) || !(requests.at(east) < 0.)) {
        requireSimulationCondition(failures, false, "Opening pressure drives the east edge toward the centre");
        return;
    }
    // A reaction reverses the east edge. Two outflows now share a four-metre fall.
    // The north inflow competes separately and cannot replenish that budget.
    const double capacity = -massChange(grid->cellAreasSquareMeters[center], grid->planetRadiusMeters, -4.);
    std::ranges::fill(requests, 0.);
    requests.at(west) = -3. * capacity;
    requests.at(east) = capacity;
    requests.at(north) = -0.5 * capacity;
    auto& easternColumn = exchange[neighbors[1]];
    easternColumn.dynamicSupportMeters = -2.75;
    easternColumn.upperSupportMeters = 1.25;
    requireSimulationCondition(failures, limit(state), "Accept simultaneous corrected demands");
    // The independent cubic expansion and the integrated sector round differently.
    const double tolerance = 8. * std::numeric_limits<double>::epsilon() * capacity;
    requireSimulationNear(failures, "Three shares toward west", requests[west], -0.75 * capacity, tolerance, "kg");
    requireSimulationNear(failures, "Reversed east edge", requests[east], 0.25 * capacity, tolerance, "kg");
    requireSimulationNear(failures, "Independent northern inflow", requests[north], -0.5 * capacity, tolerance, "kg");
    std::ranges::fill(requests, 0.);
    requests[east] = 0.125 * capacity;
    requireSimulationCondition(
        failures, limit(state) && requests[east] == 0.125 * capacity && exchange[center].incomingKilograms == 0.,
        "Retry starts with unused pressure bounds");
    requireSimulationCondition(failures,
                               easternColumn.excessHeadMeters == 2. && easternColumn.dynamicSupportMeters == -2.75 &&
                                   easternColumn.upperSupportMeters == 1.25,
                               "Both passes preserve the opening head and both signed support readings");
    std::ranges::fill(heights, 0.);
    requireSimulationCondition(failures, request(state, 1.), "Prepare zero pressure");
    requests[east] = 1.;
    requireSimulationCondition(failures, limit(state) && requests[east] == 0., "No height budget at equal heads");
}

void checkBasalContinuity(int& failures) {
    const auto grid = world::buildWorldGrid(3, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto state = surfaceCase(*grid);
    auto& workspace = state.workspace;
    auto& plate = workspace.plate;
    if (!request(state, 1.) || !(plate.mobility.front() > 0. && plate.basalMobility.front() < 0.)) {
        requireSimulationCondition(failures, false, "Prepare a connected wall with opposite membrane responses");
        return;
    }
    const auto& wall = state.network.edges.front();
    auto& surface = workspace.surfaceKilograms.front();
    auto& basal = workspace.basalKilograms.front();
    // At a trough the upper stock may receive 10 kg and cannot drain. Mirror
    // both endpoints to exercise the two signs of the directed wall.
    for (double direction : {1., -1.}) {
        auto& trough = plate.exchange[direction > 0. ? wall.first : wall.second];
        auto& source = plate.exchange[direction > 0. ? wall.second : wall.first];
        trough = {.pressureInflowKilograms = 10.};
        source = {.pressureOutflowKilograms = 10.};
        for (double outward : {-16., -1.e-9, -0., 0., 1.e-9, 16.}) {
            surface = direction * outward;
            basal = -direction * 20.;
            const double allowed = direction * std::clamp(outward, -10., 0.);
            const double original = surface;
            const double reaction = (allowed - surface) / plate.mobility.front();
            const double expected = basal + reaction * plate.basalMobility.front();
            const auto inputs = std::format("Connected wall, upper {} kg, basal {} kg", surface, basal);
            requireSimulationCondition(failures, limit(state) && surface == allowed, inputs.c_str());
            if (original == allowed) {
                requireSimulationCondition(failures,
                                           std::signbit(surface) == std::signbit(original) && basal == expected,
                                           "Unrestricted flow preserves both requests including signed zero");
            }
            // Allow rounding the mobility ratio and the final sum in either order.
            requireSimulationNear(failures, inputs.c_str(), basal, expected,
                                  4. * std::numeric_limits<double>::epsilon() * 20., "kg");
        }
    }
}

void checkCommonModeLimit(int& failures) {
    const auto grid = world::buildWorldGrid(3, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto state = surfaceCase(*grid);
    if (!request(state, 1.)) {
        requireSimulationCondition(failures, false, "Prepare a level wall for the one-mode limit");
        return;
    }
    auto& workspace = state.workspace;
    auto& plate = workspace.plate;
    const auto& wall = state.network.edges.front();
    plate.sections.resize(grid->totalCellCount);
    for (auto& section : plate.sections) {
        section.strength.shearModulusPascals = planet::intactShearModulusPascals;
    }
    // A prescribed positive coupling of 10/3 isolates roundoff in the limiter.
    // In binary64 the rounded 10/3 is (10 + 2^-51)/3. A connected wall
    // must keep that residual even when the allowed upper flux is smaller.
    plate.mobility.front() = 3.;
    plate.basalMobility.front() = 10.;
    for (auto endpoint : {wall.first, wall.second}) {
        auto& shear = plate.sections[endpoint].strength.shearModulusPascals;
        for (double connection : {0., 0x1p-52}) {
            shear = connection * planet::intactShearModulusPascals;
            for (double capacity : {0., 0x1p-58, 0.5, 1.}) {
                plate.exchange[wall.first].pressureOutflowKilograms = capacity;
                plate.exchange[wall.second].pressureInflowKilograms = capacity;
                workspace.surfaceKilograms.front() = 1.;
                workspace.basalKilograms.front() = 10. / 3.;
                const auto inputs =
                    std::format("Wall end {}, connection {}, capacity {} kg", endpoint, connection, capacity);
                requireSimulationCondition(failures, limit(state) && workspace.surfaceKilograms.front() == capacity,
                                           inputs.c_str());
                const double actual = workspace.basalKilograms.front();
                if (connection == 0. || capacity == 1.) {
                    requireSimulationCondition(failures, actual == capacity * (10. / 3.), inputs.c_str());
                } else {
                    const double expected = (0x1p-51 + 10. * capacity) / 3.;
                    requireSimulationNear(failures, inputs.c_str(), actual, expected,
                                          2. * std::numeric_limits<double>::epsilon() * expected, "kg");
                }
            }
        }
        shear = planet::intactShearModulusPascals;
    }
}

void checkInvalidInputs(int& failures) {
    const auto grid = world::buildWorldGrid(3, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto state = surfaceCase(*grid);
    const auto invalid = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures, !request(state, -1.) && !request(state, invalid), "Reject invalid duration");
    state.network.basalDensityKilogramsPerCubicMeter = density - 1.;
    requireSimulationCondition(failures, !request(state, 1.), "Reject negative density contrast");
    state.network.basalDensityKilogramsPerCubicMeter = density;
    auto& workspace = state.workspace;
    if (!request(state, 1.) || workspace.plate.mobility.empty() || workspace.plate.basalMobility.empty()) {
        requireSimulationCondition(failures, false, "Prepare valid limit inputs and both mobility arrays");
        return;
    }
    const auto valid = [&](std::span<const double> heights, std::span<const double> masses) {
        return planet::validSurfaceInputs(*grid, state.network.edges, heights, density, workspace.plate.exchange,
                                          masses);
    };
    const auto masses = std::span{workspace.surfaceKilograms};
    const auto heights = std::span{state.columns.heightMeters};
    requireSimulationCondition(failures,
                               valid(heights, masses) && !valid(masses.subspan(1, heights.size()), masses) &&
                                   !valid(heights, masses.subspan(1)),
                               "Reject overlapping height and mass storage or a missing edge output");
    auto& plate = workspace.plate;
    const double infinity = std::numeric_limits<double>::infinity();
    plate.sections.resize(grid->totalCellCount);
    for (double shear : {-1., planet::intactShearModulusPascals * 2., infinity, invalid}) {
        plate.sections.back().strength.shearModulusPascals = shear;
        requireSimulationCondition(failures, !limit(state), "Reject invalid contact even without a request");
    }
    plate.sections.back() = {};
    for (double mobility : {-1., 0., infinity, invalid}) {
        plate.mobility.back() = mobility;
        requireSimulationCondition(failures, !limit(state), "Reject invalid upper mobility even on a molten wall");
    }
    plate.mobility.back() = 1.;
    for (double mobility : {infinity, -infinity, invalid}) {
        plate.basalMobility.back() = mobility;
        requireSimulationCondition(failures, !limit(state), "Reject nonfinite basal mobility on a molten wall");
    }
    plate.basalMobility.back() = 0.;
    requireSimulationCondition(failures, limit(state), "Zero cross response is a valid finite coupling");
    plate.sections.pop_back();
    requireSimulationCondition(failures, !limit(state), "Reject a missing section");
    plate.sections.clear();
    plate.mobility.pop_back();
    requireSimulationCondition(failures, !limit(state), "Reject a missing upper mobility");
    plate.mobility.push_back(1.);
    plate.basalMobility.pop_back();
    requireSimulationCondition(failures, !limit(state), "Reject a missing basal mobility");
    plate.mobility.pop_back();
    requireSimulationCondition(failures,
                               request(state, 1.) && workspace.plate.mobility.size() == state.network.edges.size() &&
                                   workspace.plate.basalMobility.size() == state.network.edges.size(),
                               "Rebuild owned mobility for every wall");
    workspace.surfaceKilograms.back() = 2.;
    plate.mobility.back() = 1.;
    plate.basalMobility.back() = std::numeric_limits<double>::max();
    requireSimulationCondition(failures, !limit(state), "Reject overflow of a limited basal request");
    plate.basalMobility.back() = 0.;
    workspace.surfaceKilograms.back() = invalid;
    requireSimulationCondition(failures, !limit(state), "Reject nonfinite correction before accumulating demands");
    workspace.surfaceKilograms.back() = 0.;
    workspace.plate.exchange.back().excessHeadMeters = invalid;
    requireSimulationCondition(failures, !limit(state), "Reject nonfinite opening head");
    workspace.plate.exchange.back().excessHeadMeters = 0.;
    for (double height : {grid->sphericalRadiiMeters[3] - grid->planetRadiusMeters,
                          grid->outerRadiusMeters - grid->planetRadiusMeters, invalid}) {
        state.columns.heightMeters.back() = height;
        requireSimulationCondition(failures, !request(state, 1.) && !limit(state),
                                   "Reject invalid height in either pass");
    }
    state.columns.heightMeters.back() = 0.;
    const auto endpoint = state.network.edges.back().second;
    state.network.edges.back().second = grid->totalCellCount;
    requireSimulationCondition(failures, !limit(state) && !request(state, 1.), "Reject out-of-grid endpoint");
    state.network.edges.back().second = endpoint;
    workspace.plate.exchange.pop_back();
    requireSimulationCondition(failures, !valid(heights, workspace.surfaceKilograms) && !limit(state),
                               "Reject missing exchange column");
    state.columns.heightMeters.pop_back();
    requireSimulationCondition(failures, !request(state, 1.) && !limit(state), "Reject missing surface height");
    state.columns.heightMeters.push_back(0.);
    state.columns.basalDisplacementsMeters.back() = invalid;
    requireSimulationCondition(failures, !request(state, 1.), "Reject nonfinite basal position");
    state.columns.basalDisplacementsMeters.pop_back();
    requireSimulationCondition(failures, !request(state, 1.), "Reject missing basal position");
}

void checkLimits(int& failures) {
    const auto grid = world::buildWorldGrid(8, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto state = surfaceCase(*grid);
    std::ranges::fill(state.columns.heightMeters, 7.);
    state.workspace.surfaceKilograms.assign(state.network.edges.size(), 1.);
    state.workspace.basalKilograms.assign(state.network.edges.size(), 1.);
    const auto atRest = [&](double seconds) {
        return measure(state, seconds) && stationary(state);
    };
    requireSimulationCondition(failures, atRest(1.e100), "Level unforced surface stays at rest");
    for (unsigned cell = 0; cell < grid->totalCellCount; ++cell) {
        state.columns.heightMeters[cell] = (cell + cell / grid->panelWidth) % 2 ? 40000. : -40000.;
        for (unsigned layer : {2u, 3u}) {
            state.workspace.responses[layer * grid->totalCellCount + cell].dynamicViscosityPascalSeconds = 1.e-10;
        }
    }
    requireSimulationCondition(failures, atRest(0.), "Zero duration transfers nothing");
    requireSimulationCondition(failures, measure(state, 1.e100), "Very long molten step");
    double total = 0., absolute = 0.;
    bool bounded = true;
    for (unsigned cell = 0; cell < grid->totalCellCount; ++cell) {
        const double original =
            massChange(grid->cellAreasSquareMeters[cell], grid->planetRadiusMeters, state.columns.heightMeters[cell]);
        const double fraction = -state.changes[cell] / original;
        bounded &= fraction >= 0. && fraction <= 1. + 1.e-14;
        total += state.changes[cell];
        absolute += std::abs(state.changes[cell]);
    }
    requireSimulationCondition(failures, bounded && absolute > 0., "Four simultaneous sides cannot reverse a peak");
    requireSimulationNear(failures, "All paired changes, allowing one rounding per addition", total, 0.,
                          absolute * grid->totalCellCount * std::numeric_limits<double>::epsilon(), "kg");
    state.workspace.responses.front().buoyancyMetersPerSecondSquared = std::numeric_limits<double>::infinity();
    requireSimulationCondition(failures, !measure(state, 1.), "Reject nonfinite body force");
    state.workspace.responses.front().buoyancyMetersPerSecondSquared = 0.;
    state.workspace.responses.back().dynamicViscosityPascalSeconds = 0.;
    requireSimulationCondition(failures, !measure(state, 1.), "Reject zero viscosity");
    state.workspace.responses.back().dynamicViscosityPascalSeconds = viscosity;
    state.network.edges.back().secondSide ^= 1u;
    requireSimulationCondition(failures, !limit(state) && !request(state, 1.), "Reject nonreciprocal side");
    state.network.edges.back() = state.network.edges.front();
    requireSimulationCondition(failures, !limit(state) && !request(state, 1.), "Reject repeated edge");
}

} // namespace

int runFreeSurfaceTests() {
    int failures = 0;
    checkSector(failures);
    checkCosine(failures, 15);
    checkCosine(failures, 31);
    checkUplift(failures);
    checkLayerSupport(failures);
    checkPanels(failures, 16);
    checkPanels(failures, 32);
    checkMobility(failures);
    checkCorrection(failures);
    checkBasalContinuity(failures);
    checkCommonModeLimit(failures);
    checkInvalidInputs(failures);
    checkLimits(failures);
    return failures;
}

} // namespace derivean::simulation::test
