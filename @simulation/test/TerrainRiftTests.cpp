#include "SimulationTestSupport.hpp"
#include "terrain-rift/fn/ResolveRift.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"

#include <cmath>

namespace derivean::simulation::test {
namespace {

constexpr double radiusMeters = 1.e6;

planet::FaultMarker contact(double openingMeters, double verticalSlipMeters, double strikeSlipMeters) {
    return {.direction = {0., 1., 0.},
            .normal = {1., 0., 0.},
            .response = {.openingMeters = openingMeters,
                         .strikeSlipMeters = strikeSlipMeters,
                         .verticalSlipMeters = verticalSlipMeters,
                         .fractured = true},
            .lengthMeters = 64.,
            .depthMeters = 12.,
            .accumulatedSlipMeters = std::hypot(verticalSlipMeters, strikeSlipMeters),
            .tensileFailure = true};
}

// Independently integrate r² dr / R² between two radial heights. Factor the
// difference of cubes so metre-scale displacements survive at planetary radii.
double shellMeters(double lowerMeters, double upperMeters) {
    const double lower = (radiusMeters + lowerMeters) / radiusMeters;
    const double upper = (radiusMeters + upperMeters) / radiusMeters;
    return (upperMeters - lowerMeters) * (lower * lower + lower * upper + upper * upper) / 3.;
}

double integratedChangeSquareMeters(const world::TerrainRift& rift) {
    const auto radial = [](double offsetMeters) {
        return world::radialHeightMeters(radiusMeters, 3. + offsetMeters);
    };
    // Quarter-metre bins put every change of slope and both lips at bin
    // boundaries. Midpoints integrate each affine piece exactly before rounding.
    double change{};
    for (int bin = -51; bin < 51; ++bin) {
        const auto column = world::riftSection(rift, (bin + 0.5) * 0.25);
        const double surface = shellMeters(radial(0.), radial(column.surfaceHeightMeters));
        const double gap = shellMeters(radial(column.floorHeightMeters), radial(column.ceilingHeightMeters));
        change += 0.25 * (surface - gap);
    }
    return change;
}

void checkSection(int& failures, double sign) {
    const auto marker = contact(16., sign * 4., sign * 8.);
    const auto rift = planet::resolveRift(marker, 19, radiusMeters, 8.).value();
    const auto& [normal, strike, up] = rift.frame.axes;
    requireSimulationCondition(
        failures,
        rift.markerIndex == 19 && rift.frame.originMeters == world::Vector3Double{0., radiusMeters, 0.} &&
            normal == marker.normal && strike == world::Vector3Double{0., 0., -1.} && up == marker.direction,
        "Marker 19 on the reference sphere, strike = up cross normal");

    // The available 8 m leave 4 m in common. Sixteen such spacings across
    // 64 m divide 16 m of extension into 1 m per joint. The two widths
    // are 0.5 and 1.5 m. One surface crack spans 16 m of the 56 m common length.
    requireSimulationCondition(failures,
                               rift.overlapMeters == 4. && rift.halfMouthMeters == 0.25 &&
                                   rift.halfBaseMeters == 0.75 && rift.halfLengthMeters == 8. &&
                                   rift.flankWidthMeters == 12. && rift.halfStepMeters == sign * 2.,
                               "12 m failed, 8 m available, 4 m throw and 8 m slip along strike");
    const auto roof = world::riftSection(rift, sign * 0.5);
    requireSimulationCondition(failures,
                               roof.faultMarkerIndex == 19 && roof.floorHeightMeters == -6. &&
                                   roof.ceilingHeightMeters == -4. && world::terrainContains(roof, -7.) &&
                                   !world::terrainContains(roof, -6.) && world::terrainContains(roof, -4.) &&
                                   !world::terrainContains(roof, -5.) && world::terrainContains(roof, -3.),
                               "Halfway under the high lip, rock below and above 2 m of clear space");

    // The open centre removes 0.5 × 6 = 3 m² and the two triangular voids remove 2 × 0.5 × 4 / 2 = 2 m².
    // The 12 m slopes must therefore reach 5/12 m of lift plus opposite 2 m steps.
    // Four binary64 roundings at the lip, then 102 signed contributions of <2 m².
    const auto upper = world::riftSection(rift, sign * 0.25);
    const auto lower = world::riftSection(rift, -sign * 0.25);
    requireSimulationNear(failures, "High lip over a 5 m² opening", upper.surfaceHeightMeters, 29. / 12., 2.e-15, "m");
    requireSimulationNear(failures, "Low lip over a 5 m² opening", lower.surfaceHeightMeters, -19. / 12., 2.e-15, "m");
    requireSimulationNear(failures, sign > 0. ? "Positive 4 m throw" : "Negative 4 m throw",
                          integratedChangeSquareMeters(rift), 0., 1.e-12, "m²");
}

void checkClosure(int& failures) {
    const auto resolve = [](double openingMeters, double verticalMeters, double alongMeters) {
        return planet::resolveRift(contact(openingMeters, verticalMeters, alongMeters), 19, radiusMeters, 8.).value();
    };
    const auto deep = planet::resolveRift(contact(16., 0., 0.), 19, radiusMeters, 24.).value();
    requireSimulationCondition(failures,
                               deep.overlapMeters == 12. && deep.halfMouthMeters == 1.5 && deep.halfLengthMeters == 12.,
                               "12 m failure depth controls the joint in a 24 m host");
    const auto parallel = resolve(16., 0., -56.);
    requireSimulationCondition(failures,
                               parallel.halfLengthMeters == 4. && parallel.halfMouthMeters == 1. &&
                                   parallel.halfBaseMeters == 1. &&
                                   world::riftSection(parallel, 0.).surfaceHeightMeters == -8.,
                               "Parallel walls, 8 m remaining along strike, 2 m open throughout");
    const auto narrow = resolve(0x1p-80, 4., 0.);
    requireSimulationCondition(failures, narrow.halfMouthMeters == 0x1p-86 && narrow.halfBaseMeters == 3. * 0x1p-86,
                               "An opening of 2^-80 m contracts linearly without a voxel cutoff");
    const auto closed = resolve(0., 4., 0.);
    requireSimulationCondition(failures,
                               closed.halfLengthMeters == 8. && world::riftOpeningSquareMeters(closed) == 0. &&
                                   world::riftSection(closed, 0.).surfaceHeightMeters == 2. &&
                                   !world::hasTerrainGap(world::riftSection(closed, 0.5)),
                               "Closed walls retain the 4 m step without a cavity");
    const auto last = resolve(16., std::nextafter(8., 0.), 0.);
    const auto beyond = resolve(16., -9., 0.);
    requireSimulationCondition(failures,
                               last.overlapMeters == 0x1p-50 && last.halfMouthMeters == 0x1p-106 &&
                                   resolve(16., 8., 0.).halfBaseMeters == 0. && beyond.halfBaseMeters == 0. &&
                                   beyond.halfStepMeters == -4.5,
                               "Last overlap before 8 m throw, contact loss and full reverse step beyond it");
    requireSimulationCondition(
        failures,
        resolve(16., 0., std::nextafter(64., 0.)).halfLengthMeters == 0x1p-48 &&
            resolve(16., 4., -64.).halfLengthMeters == 0. && resolve(16., 4., 65.).halfLengthMeters == 0. &&
            resolve(0., 0., 8.).halfLengthMeters == 0. && resolve(0., 0., 0.).halfLengthMeters == 0.,
        "Vanishing strike overlap on a 64 m marker and pure strike slip");
}

void checkRejection(int& failures) {
    auto marker = contact(0., 0., 0.);
    marker.response.fractured = false;
    requireSimulationCondition(failures,
                               !planet::resolveRift(marker, 19, radiusMeters, 8.) &&
                                   !planet::resolveRift(contact(16., 0., 0.), 19, radiusMeters, 0.),
                               "Reject an unbroken bond and an empty host");
    requireSimulationCondition(failures,
                               !planet::resolveRift(contact(512., 4., 0.), 19, radiusMeters, 8.) &&
                                   !planet::resolveRift(contact(16., 32., 0.), 19, 32., 8.),
                               "Reject a 16 m undercut beyond a 12 m flank and 40 m flanks on a 32 m sphere");
}

} // namespace

int runTerrainRiftTests() {
    int failures{};
    checkSection(failures, 1.);
    checkSection(failures, -1.);
    checkClosure(failures);
    checkRejection(failures);
    return failures;
}

} // namespace derivean::simulation::test
