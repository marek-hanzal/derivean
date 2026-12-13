#include "SimulationTestSupport.hpp"
#include "TerrainRiftTipTests.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-terrain-balance/fn/RiftTransfer.hpp"
#include "world-terrain/fn/RiftSection.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::test {
namespace {

constexpr double radius = planet::planetReferenceRadiusMeters;
constexpr world::TerrainRift inclined{
    .frame = {.axes = {{{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}}},
    .halfLengthMeters = 60'000.,
    .halfMouthMeters = 1.,
    .halfBaseMeters = 3.,
    .overlapMeters = 8.,
    .halfStepMeters = 4.,
    .flankWidthMeters = 24.,
};

void checkPanelSeam(int& failures) {
    auto rift = inclined;
    constexpr double diagonal = std::numbers::sqrt2 / 2.;
    rift.frame.axes = {{{diagonal, 0., -diagonal}, {0., 1., 0.}, {diagonal, 0., diagonal}}};
    const auto start = world::panelDirection(4, 42., 20., 42);
    const auto finish = world::panelDirection(4, 42., 22., 42);
    const auto corner = world::panelDirection(0, 21., 42., 42);
    const auto edge = [&](world::Vector3Double first, world::Vector3Double second) {
        return world::riftEdgeVolumeCubicMeters(rift, radius, first, second);
    };
    // 40 m² of opening lifts both lips by 40/24 m. Left of the seam
    // the flank contributes -28 m², the roof void -8 m², the mouth -12 m².
    constexpr double expected = -48. * 120'000.;
    // Allow four nanometres of frame projection error times the maximum
    // column deficit (12 m) along the complete 120 km trace.
    constexpr double tolerance = 4.e-9 * 12. * 120'000.;
    const double forward = edge(start, finish);
    requireSimulationNear(failures, "Centred seam, both ends clipped", forward, expected, tolerance, "m³");
    requireSimulationCondition(
        failures, forward == -edge(world::panelDirection(0, 22., 42., 42), world::panelDirection(0, 20., 42., 42)),
        "The other panel recovers exactly the opposite volume");
    requireSimulationNear(failures, "Two subedges sharing a vertex on the trace",
                          edge(start, corner) + edge(corner, finish), expected, tolerance, "m³");
    // A linear tip contributes its length times one third of the central
    // area. Two 30 km tips and 60 km of full profile give 80 km in all.
    rift.tipLengthMeters = 30'000.;
    requireSimulationNear(failures, "Centred seam with two tapered ends", edge(start, finish), -48. * 80'000.,
                          tolerance, "m³");
    rift.tipLengthMeters = 0.;
    rift.halfStepMeters = -4.;
    requireSimulationNear(failures, "Opposite slip transfers to the other half", edge(start, finish), -expected,
                          tolerance, "m³");
    rift.halfStepMeters = 0.;
    rift.halfBaseMeters = rift.halfMouthMeters;
    rift.flankWidthMeters = rift.overlapMeters;
    requireSimulationNear(failures, "Symmetric opening retains each half's stock", edge(start, finish), 0., tolerance,
                          "m³");
}

// Independently integrate the solid columns over a strip of the cylindrical
// chart. A midpoint per transverse piece is exact because each height is
// affine. Refine in strike, without finding where the arc crosses any lip.
double stripVolume(const world::TerrainRift& rift, double sampleRadius, double strikeSlope, double outwardSlope,
                   unsigned strips) {
    const double width = rift.flankWidthMeters + rift.halfMouthMeters;
    const double step = 2. * rift.halfLengthMeters / strips;
    double volume = 0.;
    for (unsigned index = 0; index < strips; ++index) {
        const double strike = (index + 0.5) * step - rift.halfLengthMeters;
        const double angle = strike / sampleRadius;
        const double scale = rift.tipLengthMeters == 0.
                                 ? 1.
                                 : std::min(1., (rift.halfLengthMeters - std::abs(strike)) / rift.tipLengthMeters);
        const double ratio = strikeSlope * std::sin(angle) + outwardSlope * std::cos(angle);
        const double stop = sampleRadius * ratio / std::sqrt(1. + ratio * ratio);
        double lower = -width * scale;
        for (double bound :
             {-rift.halfBaseMeters, -rift.halfMouthMeters, 0., rift.halfMouthMeters, rift.halfBaseMeters, width}) {
            if (stop <= lower) {
                break;
            }
            const double upper = std::min(stop, bound * scale);
            const auto column = world::riftSection(rift, (lower + upper) * 0.5 / scale);
            volume += step * (upper - lower) * scale *
                      (column.surfaceHeightMeters - (column.ceilingHeightMeters - column.floorHeightMeters));
            lower = upper;
        }
    }
    return volume;
}

world::Vector3Double planeRay(double angle, double strikeSlope, double outwardSlope) {
    const double strike = std::sin(angle);
    const double outward = std::cos(angle);
    return world::normalizeVector({strikeSlope * strike + outwardSlope * outward, strike, outward});
}

void checkArc(int& failures, const char* description, double strikeSlope, double outwardSlope,
              double tipLengthMeters = 0.) {
    // Exaggerate curvature to expose tangencies and double crossings.
    constexpr double sampleRadius = 100.;
    auto rift = inclined;
    rift.halfLengthMeters = 65.;
    rift.tipLengthMeters = tipLengthMeters;
    const auto first = planeRay(-0.75, strikeSlope, outwardSlope);
    const auto second = planeRay(0.8, strikeSlope, outwardSlope);
    const double coarse = stripVolume(rift, sampleRadius, strikeSlope, outwardSlope, 4096);
    const double fine = stripVolume(rift, sampleRadius, strikeSlope, outwardSlope, 16384);
    const double measured = world::riftEdgeVolumeCubicMeters(rift, sampleRadius, first, second);
    // Second-order midpoint error. The fine limit is below 10^-8 of
    // the 130 m by 48 m² central transfer, checked at both resolutions.
    requireSimulationNear(failures, description, coarse, fine, 16. * 6.e-5, "m³");
    requireSimulationNear(failures, description, measured, fine, 6.e-5, "m³");
    requireSimulationCondition(failures,
                               measured == -world::riftEdgeVolumeCubicMeters(rift, sampleRadius, second, first),
                               "Reversing the same oblique edge cancels exactly");
}

void checkCorners(int& failures) {
    // The right half of the profile ends at the far corners of the cell.
    // Its two meridians have constant strike, the outside arc bows away
    // from the rift, and the centreline runs in decreasing strike.
    constexpr double sampleRadius = 100.;
    constexpr double halfAngle = 0.65;
    auto rift = inclined;
    rift.halfLengthMeters = halfAngle * sampleRadius;
    const auto volume = [&](world::Vector3Double first, world::Vector3Double second) {
        return world::riftEdgeVolumeCubicMeters(rift, sampleRadius, first, second);
    };
    const double ratio = 25. / std::sqrt(sampleRadius * sampleRadius - 25. * 25.);
    const double outside = ratio / std::cos(halfAngle);
    const auto start = planeRay(-halfAngle, 0., 0.);
    const auto lower = planeRay(-halfAngle, 0., outside);
    const auto upper = planeRay(halfAngle, 0., outside);
    const auto finish = planeRay(halfAngle, 0., 0.);
    const double stock = volume(start, lower) + volume(lower, upper) + volume(upper, finish) + volume(finish, start);
    // Allow 100 binary64 spacings at the 6240 m³ total for four arcs.
    requireSimulationNear(failures, "Counterclockwise right half with both outer corners on the profile", stock,
                          48. * 130., 1.e-10, "m³");
    const double intercept = (ratio + 0.5 * std::sin(halfAngle)) / std::cos(halfAngle);
    requireSimulationNear(failures, "Passing through only the upper right corner",
                          volume(planeRay(0.5, -0.5, intercept), planeRay(0.8, -0.5, intercept)), 0., 1.e-10, "m³");
}

void checkPolarArc(int& failures) {
    // Stretch a synthetic mouth almost to the pole. Along this entire
    // arc x <= 99.893 m, so the primitive is -2*flankWidth - 12*x.
    // For g = 30 sin(angle), an antiderivative of x dy is
    // -R² asin(30 cos(angle)/sqrt(901)).
    auto rift = inclined;
    rift.halfLengthMeters = 90.;
    rift.tipLengthMeters = 10.;
    rift.flankWidthMeters = 0.099;
    rift.halfMouthMeters = rift.halfBaseMeters = 99.9;
    const auto first = planeRay(0., 30., 0.);
    const auto last = planeRay(0.8, 30., 0.);
    const double area = 10000. * (std::atan(30.) - std::asin(30. * std::cos(0.8) / std::sqrt(901.)));
    const double expected = -2. * rift.flankWidthMeters * 80. - 12. * area;
    // Allow relative error 10^-12 for the small projected denominator.
    requireSimulationNear(failures, "Great circle ending near the chart pole at the start of the taper",
                          world::riftEdgeVolumeCubicMeters(rift, 100., first, last), expected, 1.e-7, "m³");
}

void checkClosedStep(int& failures) {
    auto closed = inclined;
    closed.halfMouthMeters = closed.halfBaseMeters = 0.;
    const auto first = planeRay(-0.02, 1., 0.);
    const auto second = planeRay(0.01, 1., 0.);
    // Integrate the two opposed triangles with x approximately equal to y.
    // The curvature correction at 24 m is below 3e-11 relative. Allow
    // another 7e-11 for coordinate subtraction on the 270 km edge.
    const double expected = -4. * 24. * 24. / 3.;
    requireSimulationNear(failures, "Step without a void retains a cut at the central jump",
                          world::riftEdgeVolumeCubicMeters(closed, radius, first, second), expected,
                          1.e-10 * std::abs(expected), "m³");
}

void checkSmallOpening(int& failures) {
    auto slot = inclined;
    slot.halfMouthMeters = slot.halfBaseMeters = 2.e-6;
    slot.halfStepMeters = 0.;
    slot.overlapMeters = slot.flankWidthMeters = 20.;
    const auto origin = planeRay(0., 1., 0.);
    const auto distant = planeRay(0.02, 1., 0.);
    // The 45-degree plane gives dy/dx = 1 / ((1 - (x/R)^2) sqrt(1 - 2(x/R)^2)).
    // Across 20.000002 m this differs from unity by less than 2.1e-11.
    // The mouth is a triangle in the primitive and the uplift a parabola.
    const double expected = -20. * 2.e-6 * (1.e-6 + 20. / 3.);
    requireSimulationNear(failures, "Four micrometre opening on a planetary edge",
                          world::riftEdgeVolumeCubicMeters(slot, radius, origin, distant), expected,
                          2.e-10 * std::abs(expected), "m³");
    slot.halfLengthMeters = 1.e-6;
    // End the integral inside the mouth. Rounding in the angular cut
    // on a 180 km edge allows 0.1 nm relative to a 1 micrometre span.
    requireSimulationNear(failures, "A one micrometre strike interval inside the mouth",
                          world::riftEdgeVolumeCubicMeters(slot, radius, origin, distant), -1.e-11, 2.e-15, "m³");
}

} // namespace

int runTerrainRiftBalanceTests() {
    int failures{};
    checkPanelSeam(failures);
    checkArc(failures, "Oblique arc through both roof tips and both lips", 0.55, -0.07);
    checkArc(failures, "Arc tangent to the outside of the flank at 25 m", 0., 25. / std::sqrt(10000. - 625.));
    checkArc(failures, "Two crossings of the same mouth lip", 0., 0.011);
    checkRiftTipVolumes(failures, inclined, radius);
    checkArc(failures, "Oblique cuts through both shrinking flanks", 0.22, -0.02, 30.);
    checkArc(failures, "Both roof edges inside a taper", 0.35, -0.16, 40.);
    // The arc crosses x = 0 just short of the positive apex. Before
    // that, x/k rises from below the lip to above it and then falls to
    // zero. The reflected arc repeats the pair on the opposite tip.
    constexpr double slope = 0.016;
    const double strike = -slope * std::cos(0.649);
    const double outward = slope * std::sin(0.649);
    checkArc(failures, "Double lip crossing on the positive tip", strike, outward, 65.);
    checkArc(failures, "Double lip crossing on the negative tip", strike, -outward, 65.);
    checkCorners(failures);
    checkPolarArc(failures);
    checkClosedStep(failures);
    checkSmallOpening(failures);
    const auto transfer = [](world::Vector3Double first, world::Vector3Double second) {
        return world::riftEdgeVolumeCubicMeters(inclined, radius, first, second);
    };
    const auto origin = planeRay(0., 0., 0.);
    requireSimulationCondition(
        failures, transfer(origin, origin) == 0. && transfer(origin, world::normalizeVector({0.01, 0., 1.})) == 0.,
        "Collapsed edges and paths of constant strike enclose no volume");
    requireSimulationCondition(failures, transfer(planeRay(-3.13, 0., 0.), planeRay(3.13, 0., 0.)) == 0.,
                               "The opposite meridian cannot duplicate the finite trace");
    return failures;
}

} // namespace derivean::simulation::test
