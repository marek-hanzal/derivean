#include "SimulationTestSupport.hpp"
#include "plate-bending/fn/BendMotion.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <string>

namespace derivean::simulation::test {
namespace {

using planet::BendLoading;
using planet::bendLoadNewtonsPerMeter;
using planet::bendMotion;

constexpr BendLoading section{.compressionPascals = 15.e6,
                              .connectedFraction = 1.,
                              .thicknessMeters = 100000.,
                              .stepHeightMeters = 2000.,
                              .viscosityPascalSeconds = 1.5e24,
                              .densityContrastKilogramsPerCubicMeter = 20.,
                              .densityKilogramsPerCubicMeter = 3250.,
                              .gravityMetersPerSecondSquared = 10.,
                              .shorteningMeters = 4000.,
                              .slidingMeters = 0.,
                              .durationSeconds = 1.e14,
                              .bendRadiusMeters = 80000.,
                              .reachMeters = 12000.};

std::string describe(const BendLoading& loading) {
    return std::format("{} Pa, contact {}, layer {} m, step {} m, {} Pa s, contrast {} kg/m³, {} kg/m³, {} m/s², "
                       "shortening {} m, slip {} m, {} s, radius {} m, reach {} m",
                       loading.compressionPascals, loading.connectedFraction, loading.thicknessMeters,
                       loading.stepHeightMeters, loading.viscosityPascalSeconds,
                       loading.densityContrastKilogramsPerCubicMeter, loading.densityKilogramsPerCubicMeter,
                       loading.gravityMetersPerSecondSquared, loading.shorteningMeters, loading.slidingMeters,
                       loading.durationSeconds, loading.bendRadiusMeters, loading.reachMeters);
}

void checkMotion(int& failures, const BendLoading& loading, double advanceMeters = 0.,
                 double resistanceNewtonsPerMeter = 0., double engagedMeters = 0., double depthMeters = 0.) {
    const auto motion = bendMotion(loading);
    const auto inputs = describe(loading);
    if (!motion) {
        requireSimulationCondition(failures, false, ("Rejected valid bend " + inputs).c_str());
        return;
    }
    const auto compare = [&](const char* quantity, double actual, double expected, const char* unit) {
        const auto description = std::format("{} | {}", inputs, quantity);
        // Allow 2e-12 relative for subtraction of nearly equal loads and root rounding.
        // A stopped plate must have exactly zero advance and viscous resistance.
        const double tolerance = expected == 0. ? std::numeric_limits<double>::denorm_min() : 2.e-12 * expected;
        requireSimulationNear(failures, description.c_str(), actual, expected, tolerance, unit);
    };
    compare("advance", motion->advanceMeters, advanceMeters, "m");
    compare("viscous resistance", motion->resistanceNewtonsPerMeter, resistanceNewtonsPerMeter, "N/m");
    if (advanceMeters > 0.) {
        compare("engaged thickness", motion->engagedThicknessMeters, engagedMeters, "m");
        compare("failure depth", motion->failureDepthMeters, depthMeters, "m");
    }
}

void checkBalance(int& failures) {
    // At 32500 Pa/m, twice the S08 shear limit rises from 5 to 15 MPa in 10 km.
    // Across 2–10 km the mean is 11 MPa. Li & Gurnis (2023), eq. 3, with two
    // linear curvature ramps gives 10 MN/m of viscous resistance per metre advanced.
    // Reference roots by 60-digit decimal Newton iteration from zero. For advance
    // q in metres, solve (forces in N/m) 40e6 q + 32500 (12000+q)^4 / (8*80000²)
    // = 120e9 - 88e9 sqrt(1 + slip²/32e6). The density bound permits 640 m.
    checkMotion(failures, section, 422.1336653712231, 4221336653.712231, 8000., 10000.);
    auto loading = section;
    for (double slip : {-2000., 2000.}) {
        loading.slidingMeters = slip;
        checkMotion(failures, loading, 302.97290196612425, 3029729019.6612425, 8000., 10000.);
    }
    for (double slip : {4000., 8000.}) {
        loading.slidingMeters = slip;
        checkMotion(failures, loading);
    }
    loading.shorteningMeters = 0.;
    checkMotion(failures, loading);
    loading.slidingMeters = 0.;
    loading.shorteningMeters = -4000.;
    checkMotion(failures, loading);

    loading = section;
    // At 10 kg/m³ the differential pressure triangle is 800 kPa high and 8 km deep.
    loading.densityContrastKilogramsPerCubicMeter = 10.;
    checkMotion(failures, loading, 320., 3.2e9, 8000., 10000.);
    loading.viscosityPascalSeconds *= 2.;
    checkMotion(failures, loading, 160., 3.2e9, 8000., 10000.);
    loading.durationSeconds *= 2.;
    checkMotion(failures, loading, 320., 3.2e9, 8000., 10000.);
    for (double contrast : {0., -10.}) {
        loading.densityContrastKilogramsPerCubicMeter = contrast;
        checkMotion(failures, loading);
    }
}

void checkStrength(int& failures) {
    auto loading = section;
    loading.reachMeters = 0.;
    for (double compression : {-1.e6, 0., 4.e6, 5.e6}) {
        loading.compressionPascals = compression;
        checkMotion(failures, loading);
    }
    // Same 4 MPa and convergence. At half contact 2Y rises from 3.5 to 4 MPa
    // across the last kilometre. Net force 250 MN/m, unloading slope 2 MPa.
    loading.compressionPascals = 4.e6;
    loading.connectedFraction = 0.5;
    checkMotion(failures, loading, 123.79102870377517, 2417793.5293706087, 1000., 3000.);
    loading.stepHeightMeters = 3000.;
    checkMotion(failures, loading);
    loading.stepHeightMeters = 3001.;
    checkMotion(failures, loading);
    loading.connectedFraction = 0.;
    loading.stepHeightMeters = 0.;
    checkMotion(failures, loading);

    // Plateau starts at 195 km. At equality the last 5 km remain intact.
    // At 220 MPa the extra 5 km cost 1000 GN/m on top of the first 987.5.
    loading.connectedFraction = 1.;
    loading.thicknessMeters = 200000.;
    loading.stepHeightMeters = 190000.;
    loading.compressionPascals = 200.e6;
    checkMotion(failures, loading, 49.516440990686235, 120889748.51241757, 5000., 195000.);
    loading.compressionPascals = 220.e6;
    checkMotion(failures, loading, 373.11383299496345, 7287379550.682879, 10000., 200000.);
}

void checkImmersion(int& failures) {
    auto loading = section;
    loading.compressionPascals = 80.e6;
    loading.thicknessMeters = 1000.;
    loading.stepHeightMeters = 0.;
    loading.reachMeters = 16000.;
    // Tip starts 1600 m down. Integrating only the 1 km strip gives the quadratic
    // (20e6 + 19531.25) q + 32.5e6 ((16000+q)² / 160000 - 500) = 74.5e9.
    checkMotion(failures, loading, 1445.189889747204, 28226365.034125078, 1000., 1000.);
    loading.compressionPascals = 400.e6;
    loading.bendRadiusMeters = 20000.;
    loading.reachMeters = 19950.;
    checkMotion(failures, loading, 50., 62.5e6, 1000., 1000.);
    loading.reachMeters = 20000.;
    checkMotion(failures, loading);
}

void checkPlanetScale(int& failures) {
    // S11 seed 47, 7244–7245, rounded motion per interval and final step.
    // Synthetic contrast, radius and viscosity. Swap only compression to the
    // 9771–9813 scale. The 481531979.5 Pa failure pressure leaves a directional
    // force of 155625433.35 N/m, reached before the free root at 9.30751 m.
    BendLoading loading{0.58e6,   1.,  99546.875, 0.25,   1.e25,   0.25, 4354.795745,
                        9.820302, 25., -0.7,      0x1p48, 100000., 0.};
    checkMotion(failures, loading);
    loading.compressionPascals = 19816368.6;
    checkMotion(failures, loading, 4.6030219839778725, 155625433.3495099, 11259.59730787901, 11259.84730787901);
}

void checkLoad(int& failures) {
    // At 12 km the deflection is 1200 m. A 300 m strip fills at 6 km.
    // Exact areas 4.8 and 2.4 km². Allow eight binary64 roundoffs.
    for (double thickness : {0., 300., 1200., 1500.}) {
        const double expected = thickness == 0. ? 0. : thickness == 300. ? 78.e9 : 156.e9;
        const auto inputs = std::format("12 km reach, 60 km radius, {} m strip, 32500 Pa/m", thickness);
        const auto load = bendLoadNewtonsPerMeter(12000., 60000., thickness, 32500.);
        requireSimulationNear(failures, inputs.c_str(), load.value_or(NAN), expected, 0.00028, "N/m");
    }
    requireSimulationCondition(failures, bendLoadNewtonsPerMeter(0., 60000., 1200., 32500.) == 0.,
                               "Zero reach, 60 km radius, 1200 m strip, 32500 Pa/m give 0 N/m");
    // Integrate with an off-grid transition. Unit maximum slope bounds the
    // missed corner by width²/8. Smooth panels contribute at most width²/24.
    for (int count : {512, 8192}) {
        const double width = 60000. / count;
        double area = 0.;
        for (int index = 0; index < count; ++index) {
            const double distance = width * (index + 0.5);
            area += width * std::min(distance * distance / 120000., 1234.5);
        }
        const auto inputs = std::format("60 km reach and radius, 1234.5 m strip, 32500 Pa/m, {} midpoints", count);
        const auto load = bendLoadNewtonsPerMeter(60000., 60000., 1234.5, 32500.);
        requireSimulationNear(failures, inputs.c_str(), load.value_or(NAN), 32500. * area, 32500. * width * width / 6.,
                              "N/m");
    }
}

void checkDomain(int& failures) {
    // An inactive contact must not hide a malformed physical input.
    const auto reject = [&](double BendLoading::* field, double value) {
        auto loading = section;
        loading.shorteningMeters = 0.;
        loading.reachMeters = 0.;
        loading.*field = value;
        requireSimulationCondition(failures, !bendMotion(loading), ("Reject " + describe(loading)).c_str());
    };
    constexpr double infinity = std::numeric_limits<double>::infinity();
    for (double value : {-infinity, infinity, std::numeric_limits<double>::quiet_NaN()}) {
        for (auto field :
             {&BendLoading::compressionPascals, &BendLoading::connectedFraction, &BendLoading::thicknessMeters,
              &BendLoading::stepHeightMeters, &BendLoading::viscosityPascalSeconds,
              &BendLoading::densityContrastKilogramsPerCubicMeter, &BendLoading::densityKilogramsPerCubicMeter,
              &BendLoading::gravityMetersPerSecondSquared, &BendLoading::shorteningMeters, &BendLoading::slidingMeters,
              &BendLoading::durationSeconds, &BendLoading::bendRadiusMeters, &BendLoading::reachMeters}) {
            reject(field, value);
        }
        requireSimulationCondition(
            failures,
            !bendLoadNewtonsPerMeter(value, 1., 0., 1.) && !bendLoadNewtonsPerMeter(0., value, 1., 1.) &&
                !bendLoadNewtonsPerMeter(0., 1., value, 1.) && !bendLoadNewtonsPerMeter(0., 1., 1., value),
            std::format("Reject {} in any load input", value).c_str());
    }
    for (auto field : {&BendLoading::thicknessMeters, &BendLoading::viscosityPascalSeconds,
                       &BendLoading::densityKilogramsPerCubicMeter, &BendLoading::gravityMetersPerSecondSquared,
                       &BendLoading::durationSeconds, &BendLoading::bendRadiusMeters}) {
        reject(field, 0.);
        reject(field, -1.);
    }
    auto deep = section;
    deep.thicknessMeters = 5.e6;
    requireSimulationCondition(failures, !bendMotion(deep), "Reject 162.5 GPa beyond the S08 pressure envelope");
    reject(&BendLoading::connectedFraction, -0.1);
    reject(&BendLoading::connectedFraction, std::nextafter(1., infinity));
    reject(&BendLoading::stepHeightMeters, -1.);
    reject(&BendLoading::reachMeters, -1.);
    reject(&BendLoading::reachMeters, std::nextafter(section.bendRadiusMeters, infinity));
    requireSimulationCondition(
        failures,
        !bendLoadNewtonsPerMeter(-1., 1., 1., 1.) && !bendLoadNewtonsPerMeter(2., 1., 1., 1.) &&
            !bendLoadNewtonsPerMeter(0., 0., 1., 1.) && !bendLoadNewtonsPerMeter(0., 1., -1., 1.) &&
            !bendLoadNewtonsPerMeter(0., 1., 1., 0.) && !bendLoadNewtonsPerMeter(0., 1., 1., -1.),
        "Reject reach outside radius, negative strip or nonpositive radius or gradient");
}

} // namespace

int runPlateBendingTests() {
    int failures = 0;
    checkBalance(failures);
    checkStrength(failures);
    checkImmersion(failures);
    checkPlanetScale(failures);
    checkLoad(failures);
    checkDomain(failures);
    return failures;
}

} // namespace derivean::simulation::test
