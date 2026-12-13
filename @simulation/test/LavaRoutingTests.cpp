#include "SimulationTestSupport.hpp"
#include "lava-routing/fn/RouteLava.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <numeric>
#include <span>

namespace derivean::simulation::test {
namespace {

using planet::LavaFace;
using planet::LavaPulse;

// The scalar balance allows 1e-12 of the supply above the lowest sill.
// Allow another 32 binary64 roundoffs for the reference and the sum of eight faces.
constexpr double tolerance = 1.e-12 + 32. * std::numeric_limits<double>::epsilon();
// Fully molten endpoint of MantleRheology at or above the solidus.
constexpr double liquidViscosityPascalSeconds = 0.010179186067558419;

LavaPulse makePulse(double seconds, double viscosity) {
    return {.durationSeconds = seconds,
            .densityKilogramsPerCubicMeter = 3300.,
            .gravityMetersPerSecondSquared = 9.81,
            .viscosityPascalSeconds = viscosity};
}

void checkKnownFlow(int& failures) {
    // At 0.5 m above the lip, 3 μ L / (ρ h²) = 1 m/s. At 2 m/s each
    // loss takes 2 J/kg, together exhausting the 4 J/kg of potential.
    // The resulting 1 m²/s through 1 m of width drains 1/8 m from 64 m² in 8 s.
    const LavaPulse pulse{.durationSeconds = 8.,
                          .densityKilogramsPerCubicMeter = 3072.,
                          .gravityMetersPerSecondSquared = 8.,
                          .viscosityPascalSeconds = 8.};
    for (const std::size_t count : {1u, 8u}) {
        std::array<LavaFace, 8> outlets;
        outlets.fill({12.});
        const auto faces = std::span(outlets).first(count);
        const double mobile = 2.5 + static_cast<double>(count) / 8.;
        const auto retained = routeLava(pulse, faces, 10., mobile, 32., 1. / 64.);
        const auto context = std::format("{} equal 12 m lips, bed 10 m, supply {} m, 8 s, 32 m", count, mobile);
        requireSimulationNear(failures, context.c_str(), retained.value_or(NAN), 2.5, tolerance, "m");
        requireSimulationNear(failures, context.c_str(), faces.front().velocityMetersPerSecond, 2., 6. * tolerance,
                              "m/s");
        requireSimulationNear(failures, context.c_str(), faces.front().fluxSquareMetersPerSecond, 1., 4. * tolerance,
                              "m²/s");
        const auto symmetric = [&](const LavaFace& face) {
            return face.velocityMetersPerSecond == faces.front().velocityMetersPerSecond &&
                   face.fluxSquareMetersPerSecond == faces.front().fluxSquareMetersPerSecond;
        };
        requireSimulationCondition(failures, std::ranges::all_of(faces, symmetric), context.c_str());
    }
}

// Both balances increase strictly. Bisect to adjacent binary64 numbers without
// using the production velocity root, flux derivative or stopping tolerance.
double bisect(double upper, const auto& belowRoot) {
    double lower = 0.;
    for (;;) {
        const double trial = std::midpoint(lower, upper);
        if (trial == lower || trial == upper) {
            return trial;
        }
        if (belowRoot(trial)) {
            lower = trial;
        } else {
            upper = trial;
        }
    }
}

template <std::size_t count>
void checkBalance(int& failures, const std::array<double, count>& heights, double supply, double seconds,
                  double distance, double viscosity, double pond = 0.) {
    // Heights and supply are relative to the lowest passable level. A positive
    // pond raises all the lips together, leaving the excess and its flux unchanged.
    const auto pulse = makePulse(seconds, viscosity);
    const double widthOverArea = (count == 1 ? 1.5 : 0.5) / distance;
    const auto context = std::format("{} faces, pond {} m, excess {} m, {} s, {} m, {} Pa s", heights.size(), pond,
                                     supply, seconds, distance, viscosity);
    // Taylor-West et al. (2024), equations 1–3, wide Newtonian sheet with
    // ambient density set to zero. The game adds one velocity head per reach.
    const auto speed = [&](double depth, double height) {
        const double head = depth - height;
        if (head <= 0.) {
            return 0.;
        }
        const double film = std::min(depth, head);
        const double potential = pulse.gravityMetersPerSecondSquared * head;
        const double viscousLimit =
            pulse.densityKilogramsPerCubicMeter * film * film * potential / (3. * viscosity * distance);
        const double inertialLimit = std::sqrt(2. * potential);
        return bisect(std::min(viscousLimit, inertialLimit), [&](double velocity) {
            const double fraction = velocity / inertialLimit;
            return velocity / viscousLimit + fraction * fraction < 1.;
        });
    };
    const double expected = bisect(supply, [&](double depth) {
        double flux = 0.;
        for (const double height : heights) {
            flux += std::min(depth, depth - height) * speed(depth, height);
        }
        return seconds * widthOverArea * flux < supply - depth;
    });

    std::array<LavaFace, count> faces{};
    for (std::size_t index = 0; index < faces.size(); ++index) {
        faces[index].receivingHeightMeters = pond + heights[index];
    }
    const auto retained = routeLava(pulse, faces, 0., pond + supply, distance, widthOverArea).value_or(NAN);
    // Discharge per unit depth is nondecreasing. Relative depth error is bounded
    // by relative balance error before the final addition of the retained pond.
    // Compare the excess, allowing half a spacing when restoring a high pond.
    const double rounding = 0.5 * std::numeric_limits<double>::epsilon() * (pond + expected);
    requireSimulationNear(failures, context.c_str(), retained - pond, expected, tolerance * expected + rounding, "m");
    double total = 0.;
    for (std::size_t index = 0; index < faces.size(); ++index) {
        const auto& face = faces[index];
        const double height = heights[index];
        const auto location = std::format("{}, receiver {} m", context, face.receivingHeightMeters);
        total += face.fluxSquareMetersPerSecond;
        if (height >= expected) {
            requireSimulationCondition(
                failures, face.velocityMetersPerSecond == 0. && face.fluxSquareMetersPerSecond == 0., location.c_str());
            continue;
        }
        const double velocity = speed(expected, height);
        const double film = std::min(expected, expected - height);
        // The largest logarithmic slopes occur for viscous flow over a lip:
        // speed scales as film³ and flux as film⁴.
        const double relative = tolerance * expected / film;
        requireSimulationNear(failures, location.c_str(), face.velocityMetersPerSecond, velocity,
                              3. * relative * velocity, "m/s");
        requireSimulationNear(failures, location.c_str(), face.fluxSquareMetersPerSecond, film * velocity,
                              4. * relative * film * velocity, "m²/s");
    }
    requireSimulationNear(failures, context.c_str(), (retained - pond) + seconds * widthOverArea * total, supply,
                          tolerance * supply + rounding, "m");
}

void checkCrossSlope(int& failures) {
    // At 0.5 m depth, a 16 m transverse path costs 0.5 v + v²/2.
    // A 0.375 m drop drives 2 m/s, 2 m³/s over the 2 m side.
    // A higher forward sill and a level neighbor must remain dry.
    const LavaPulse pulse{.durationSeconds = 8.,
                          .densityKilogramsPerCubicMeter = 3072.,
                          .gravityMetersPerSecondSquared = 8.,
                          .viscosityPascalSeconds = 8.};
    std::array<LavaFace, 3> faces{{{12.}, {9.625, 0., 0., 2., .5, true}, {10., 0., 0., 2., .5, true}}};
    const auto retained = routeLava(pulse, faces, 10., .75, 32., 1. / 64.);
    requireSimulationNear(failures, "Depth after 16 m³ turn sideways on 64 m²", retained.value_or(NAN), .5, tolerance,
                          "m");
    requireSimulationNear(failures, "Across half the distance at twice the width", faces[1].velocityMetersPerSecond, 2.,
                          6. * tolerance, "m/s");
    requireSimulationCondition(failures,
                               faces[0].fluxSquareMetersPerSecond == 0. && faces[2].fluxSquareMetersPerSecond == 0.,
                               "No flow across a level side or raised lip");
    faces[1].receivingHeightMeters = 11.;
    requireSimulationCondition(failures, !routeLava(pulse, faces, 10., .75, 32., 1. / 64.),
                               "Uphill edges would break the one-way transverse solve");
}

void checkResponse(int& failures) {
    const auto retained = [](double fall, double viscosity, double distance, double seconds) {
        const auto pulse = makePulse(seconds, viscosity);
        LavaFace face{-fall};
        return routeLava(pulse, {&face, 1}, 0., 1., distance, 1. / 64.).value_or(NAN);
    };
    const auto baseline = retained(0., 10., 32., 8.);
    requireSimulationCondition(failures,
                               retained(1., 10., 32., 8.) < baseline && baseline < retained(-0.5, 10., 32., 8.),
                               "One metre supplied for 8 s travels more readily downhill than over a raised lip");
    requireSimulationCondition(
        failures,
        retained(0., 1., 32., 8.) < baseline && baseline < retained(0., 100., 32., 8.) &&
            baseline < retained(0., 10., 64., 8.) && baseline > retained(0., 10., 32., 16.),
        "At fixed face width and area, viscosity and length oppose drainage while time increases it");
}

void checkClosure(int& failures) {
    constexpr double sill = 16384.;
    const auto closed = [&](double mobile, double seconds) {
        std::array<LavaFace, 2> faces{{{sill, 1., 1.}, {sill + 1., 1., 1.}}};
        const auto pulse = makePulse(seconds, liquidViscosityPascalSeconds);
        const auto depth = routeLava(pulse, faces, 0., mobile, 32., 1. / 64.);
        const auto dry = [](const LavaFace& face) {
            return face.velocityMetersPerSecond == 0. && face.fluxSquareMetersPerSecond == 0.;
        };
        const auto context =
            std::format("No flow or stale readings at {} m supply, {} m sill, {} s", mobile, sill, seconds);
        requireSimulationCondition(failures, depth == mobile && std::ranges::all_of(faces, dry), context.c_str());
    };
    closed(0., 8.);
    closed(std::nextafter(sill, 0.), 8.);
    closed(sill, 8.);
    closed(sill + 2., 0.);
}

} // namespace

int runLavaRoutingTests() {
    int failures{};
    checkKnownFlow(failures);
    checkCrossSlope(failures);
    checkResponse(failures);
    checkClosure(failures);
    constexpr std::array mixed{-3., -2., -1., 0., 0.125, 0.5, 1., 2.};
    checkBalance(failures, mixed, 3., 1., 32., 1.);
    checkBalance(failures, mixed, 5., 8., 8192., 100.);
    checkBalance(failures, mixed, 20000., 1.e6, 32., liquidViscosityPascalSeconds);
    checkBalance(failures, std::array{-1.}, 1.e-6, 1.e-6, 32., liquidViscosityPascalSeconds);
    checkBalance(failures, std::array{-1.}, 1.e-6, 1.e6, 8192., liquidViscosityPascalSeconds);
    checkBalance(failures, std::array{0.}, 20000., 1.e-6, 8192., liquidViscosityPascalSeconds);
    // At 16,384 m a binary64 step is 2^-38 m. The three excesses drain
    // less than half a step, one rounded step and many steps respectively.
    for (double excess : {0x1p-38, 0x1p-17, 0x1p-10}) {
        checkBalance(failures, std::array{0.}, excess, 1.e6, 32., liquidViscosityPascalSeconds, 16384.);
    }
    constexpr std::array lips{0., 0x1p-12, 0x1p-11, 0x1.8p-11, 0x1p-10, 0x1.8p-10, 0x1p-9, 1.};
    checkBalance(failures, lips, 0x1p-10, 1.e6, 32., liquidViscosityPascalSeconds, 16384.);
    return failures;
}

} // namespace derivean::simulation::test
