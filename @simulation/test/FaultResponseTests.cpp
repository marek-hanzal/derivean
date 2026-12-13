// 265 lines keep one contact fixture with its loading, rupture, closure and relaxation checks.
#include "SimulationTestSupport.hpp"
#include "fault-response/fn/FaultResponse.hpp"
#include "silicate-strength/fn/SilicateStrength.hpp"

#include <cmath>
#include <limits>
#include <numbers>
#include <type_traits>

namespace derivean::simulation::test {
namespace {

using planet::advanceFaultResponse;
using planet::FaultLoading;
using planet::FaultResponse;
using planet::silicateStrength;

static_assert(std::is_trivially_copyable_v<FaultResponse> && sizeof(FaultResponse) <= 56);

// Synthetic 128 m specimen. Each metre imposes 20 MPa in extension
// or 8 MPa in shear. In one second relaxation is below binary64 precision.
// Exact binary thresholds are 1/16 and 1/4 m. For derived displacements
// allow 2e-15 m (36 spacings at 0.25 m) for projections and exponentials.
constexpr FaultLoading specimen(double normal, double strike = 0., double vertical = 0., double confinement = 0.) {
    return {normal, strike, vertical, 128., 1., {1.024e9 * 0x1p80, 1.024e9, 1.25e6, 2.e6}, confinement};
}

void checkElasticLimits(int& failures) {
    const auto common = advanceFaultResponse({}, specimen(0.)).value();
    requireSimulationCondition(failures,
                               common.response == FaultResponse{} && common.releasedEnergyJoulesPerSquareMeter == 0.,
                               "Both sides move together, no relative loading");
    for (const double direction : {-1., 1.}) {
        for (const double scale : {std::nextafter(1., 0.), 1., std::nextafter(1., 2.)}) {
            const auto normal = advanceFaultResponse({}, specimen(direction * scale / 16.)).value();
            const auto shear = advanceFaultResponse({}, specimen(0., 0., direction * scale / 4.)).value();
            const bool opens = direction * scale > 1.;
            requireSimulationCondition(failures,
                                       normal.tensileFailure == opens && !normal.shearFailure &&
                                           normal.response.fractured == opens &&
                                           (normal.response.openingMeters > 0.) == opens,
                                       "Signed 1/16 m extension and adjacent binary64 loads, strict tensile limit");
            requireSimulationCondition(failures,
                                       shear.shearFailure == (scale > 1.) && !shear.tensileFailure &&
                                           shear.response.fractured == (scale > 1.) &&
                                           shear.response.openingMeters == 0.,
                                       "Signed 1/4 m vertical shear and adjacent binary64 loads, strict shear limit");
        }
    }
    const auto compressed = advanceFaultResponse({}, specimen(-0.125)).value();
    const auto restored = advanceFaultResponse(compressed.response, specimen(0.125)).value();
    requireSimulationCondition(failures,
                               compressed.trialNormalStressPascals == -2.5e6 &&
                                   compressed.response.openingMeters == 0. && restored.response == FaultResponse{},
                               "Compression by 0.125 m and reversal release no gap or permanent slip");
    const auto held = advanceFaultResponse({}, specimen(0.125, 0., 0., 1.25e6)).value();
    requireSimulationCondition(failures, held.trialNormalStressPascals == 2.5e6 && !held.response.fractured,
                               "2.5 MPa raw extension minus 1.25 MPa confinement stays at the limit");
    const auto unconfined = advanceFaultResponse(held.response, specimen(0.)).value();
    requireSimulationCondition(failures,
                               unconfined.tensileFailure && unconfined.failureFraction == 0. &&
                                   unconfined.response.openingMeters == 0.125,
                               "Removal of confinement releases existing extension before relaxation");
}

void checkFirstFailure(int& failures) {
    // At 0.5 m of shear the bond would fail halfway along the trial path.
    for (const double opening : {0.09375, 0.125, 0.25}) {
        const auto mixed = advanceFaultResponse({}, specimen(opening, -0.5)).value();
        requireSimulationCondition(failures,
                                   mixed.tensileFailure == (opening >= 0.125) &&
                                       mixed.shearFailure == (opening <= 0.125) &&
                                       mixed.trialShearStressPascals == 4.e6 && mixed.response.fractured,
                                   "Combined shear -0.5 m and tension, identify the first limit including a tie");
        requireSimulationNear(failures, "Combined failure, net wall separation", mixed.response.openingMeters, opening,
                              2.e-15, "m");
        requireSimulationNear(failures, "Combined failure, net wall slip", mixed.response.strikeSlipMeters, -0.5,
                              2.e-15, "m");
    }
    const FaultResponse atLimit{.elasticNormalStrain = std::nextafter(1. / 2048., 0.)};
    const auto early = advanceFaultResponse(atLimit, specimen(0.25)).value();
    // A one-spacing deficit at the limit is 2^-64 strain. Its time
    // fraction (2^-55) would vanish in a subtraction from one.
    requireSimulationNear(failures, "Rupture just after the step starts", early.failureFraction, 0x1p-55, 0x1p-104,
                          "fraction");
    const auto loaded = advanceFaultResponse({}, specimen(0., 0.15)).value();
    const auto turning = advanceFaultResponse(loaded.response, specimen(0., 0., -0.4)).value();
    // 0.15^2 + 0.2^2 = 0.25^2. The remaining 0.2 m is free motion.
    // 0.5 * 2 MPa * 0.25 m. Allow 20 binary64 spacings at that energy.
    requireSimulationNear(failures, "Orthogonal shear from a 0.15 m preload",
                          turning.releasedEnergyJoulesPerSquareMeter, 250000., 6.e-10, "J/m^2");
    requireSimulationNear(failures, "Orthogonal loading releases strike preload", turning.response.strikeSlipMeters,
                          0.15, 2.e-15, "m");
    requireSimulationNear(failures, "Negative vertical slip", turning.response.verticalSlipMeters, -0.4, 2.e-15, "m");
}

void checkClosure(int& failures) {
    const auto opened = advanceFaultResponse({}, specimen(0.25)).value();
    const auto moving = advanceFaultResponse(opened.response, specimen(-0.125, 1., -2., 4.e6)).value();
    requireSimulationCondition(failures,
                               moving.response == FaultResponse{0., 0., 0., 0.125, 1., -2., true} &&
                                   !moving.tensileFailure && !moving.shearFailure &&
                                   moving.trialNormalStressPascals == 0. && moving.trialShearStressPascals == 0. &&
                                   moving.releasedEnergyJoulesPerSquareMeter == 0.,
                               "0.125 m gap, 4 MPa external confinement cannot transmit traction across free space");
    const auto direct = advanceFaultResponse(moving.response, specimen(-0.25, 0.125)).value();
    const auto touch = advanceFaultResponse(moving.response, specimen(-0.125, 0.0625)).value();
    const auto pressed = advanceFaultResponse(touch.response, specimen(-0.125, 0.0625)).value();
    requireSimulationCondition(failures,
                               touch.response.openingMeters == 0. && touch.response.fractured &&
                                   direct.response == pressed.response && direct.response.openingMeters == 0. &&
                                   direct.response.strikeSlipMeters == 1.0625 &&
                                   direct.trialNormalStressPascals == -2.5e6 && direct.trialShearStressPascals == 0.5e6,
                               "Overclosure loads only the last half of movement and never rebonds");
    const auto reopened = advanceFaultResponse(pressed.response, specimen(0.15625)).value();
    requireSimulationNear(failures, "Reopen 0.15625 m after 0.125 m compression", reopened.response.openingMeters,
                          0.03125, 2.e-15, "m");
    requireSimulationCondition(failures,
                               reopened.response.fractured && reopened.response.strikeSlipMeters == 1.125 &&
                                   reopened.response.verticalSlipMeters == -2. &&
                                   reopened.response.elasticStrikeStrain == 0. && !reopened.tensileFailure &&
                                   !reopened.shearFailure,
                               "Reopening after compression releases sticking shear below the intact limits");
}

void checkFriction(int& failures) {
    // 1 MPa confinement leaves 704 kPa shear on the (3,-4)/5 direction.
    const auto loaded = advanceFaultResponse({}, specimen(0., 0.3, -0.4, 1.e6)).value();
    const auto& contact = loaded.response;
    requireSimulationCondition(failures,
                               loaded.shearFailure && contact.fractured && contact.openingMeters == 0. &&
                                   loaded.releasedEnergyJoulesPerSquareMeter > 0.,
                               "4 MPa shear under 1 MPa confinement weakens irreversibly without dilation");
    requireSimulationNear(failures, "Strike slip under 1 MPa", contact.strikeSlipMeters, 0.2472, 2.e-15, "m");
    requireSimulationNear(failures, "Vertical slip under 1 MPa", contact.verticalSlipMeters, -0.3296, 2.e-15, "m");
    const auto clamped = advanceFaultResponse({}, specimen(0., 0.5, 0., 5.e6)).value();
    requireSimulationNear(failures, "At 5 MPa the 2 MPa specimen limit controls slip",
                          clamped.response.strikeSlipMeters, 0.25, 2.e-15, "m");
    const auto unloaded = advanceFaultResponse(contact, specimen(0.)).value();
    requireSimulationNear(failures, "Unload clamping, release 0.0528 m", unloaded.response.strikeSlipMeters, 0.3,
                          2.e-15, "m");
    requireSimulationNear(failures, "Unload clamping, release -0.0704 m", unloaded.response.verticalSlipMeters, -0.4,
                          2.e-15, "m");
    const auto weak = advanceFaultResponse(unloaded.response, specimen(0., -0.125, 0., 1.e6)).value();
    const auto strong = advanceFaultResponse(unloaded.response, specimen(0., -0.125, 0., 2.e6)).value();
    requireSimulationNear(failures, "Reverse 0.125 m, 1 MPa confinement", weak.response.strikeSlipMeters, 0.263, 2.e-15,
                          "m");
    requireSimulationNear(failures, "Reverse 0.125 m, 2 MPa confinement", strong.response.strikeSlipMeters, 0.3, 2.e-15,
                          "m");
    requireSimulationCondition(failures,
                               !weak.shearFailure && !strong.shearFailure &&
                                   weak.releasedEnergyJoulesPerSquareMeter > 0. &&
                                   strong.releasedEnergyJoulesPerSquareMeter == 0.,
                               "Broken contact sticks only under sufficient confinement");
}

void checkDuration(int& failures) {
    auto slow = specimen(0.125);
    slow.strength.dynamicViscosityPascalSeconds = slow.strength.shearModulusPascals;
    const auto pulled = advanceFaultResponse({}, slow).value();
    // One relaxation time, double the elastic threshold. The stress
    // reaches the limit at log(2), then all remaining displacement is free.
    const double freeFraction = 1. - std::numbers::ln2;
    requireSimulationNear(failures, "Opening time from half the steady tensile stress", pulled.failureFraction,
                          std::numbers::ln2, 2.e-15, "fraction");
    requireSimulationNear(failures, "One relaxation time, pull 0.125 m", pulled.response.openingMeters,
                          0.0625 + freeFraction * 0.125, 2.e-15, "m");
    requireSimulationNear(failures, "Energy at first opening, half traction times released extension",
                          pulled.releasedEnergyJoulesPerSquareMeter, 39062.5, 2.e-10, "J/m^2");
    slow.normalDisplacementMeters = 0.;
    slow.strikeDisplacementMeters = 0.5;
    const auto sliding = advanceFaultResponse({}, slow).value();
    requireSimulationNear(failures, "One relaxation time, 0.5 m shear", sliding.response.strikeSlipMeters,
                          0.25 + freeFraction * 0.5, 2.e-15, "m");
    slow.durationSeconds = 2.;
    const auto creeping = advanceFaultResponse({}, slow).value();
    requireSimulationCondition(failures, !creeping.response.fractured && creeping.response.strikeSlipMeters == 0.,
                               "Same 0.5 m over two relaxation times stays below shear failure");
    slow.strikeDisplacementMeters = 0.;
    slow.durationSeconds = 1000.;
    const auto relaxed = advanceFaultResponse(sliding.response, slow).value();
    requireSimulationCondition(failures,
                               relaxed.response == sliding.response &&
                                   advanceFaultResponse(creeping.response, slow).value().response == FaultResponse{},
                               "After 1000 relaxation times only the permanent offset survives");
}

void checkSlidingOnset(int& failures) {
    // At 0.15 m/s and one second relaxation, the 1 MPa clamp allows
    // 0.088 m recoverable shear. After reaching it, creep takes 0.088 m/s.
    auto motion = specimen(0., 0.3, 0., 1.e6);
    motion.durationSeconds = 2.;
    motion.strength.dynamicViscosityPascalSeconds = motion.strength.shearModulusPascals;
    const auto sliding = advanceFaultResponse({.fractured = true}, motion).value();
    const double expected = (0.15 - 0.088) * (2. + std::log(1. - 0.088 / 0.15));
    requireSimulationNear(failures, "1 MPa clamp, 0.15 m/s over two relaxation times",
                          sliding.response.strikeSlipMeters, expected, 2.e-15, "m");
    requireSimulationNear(failures, "Work at constant 704 kPa friction", sliding.releasedEnergyJoulesPerSquareMeter,
                          704000. * expected, 2.e-15 * 704000., "J/m^2");
}

void checkMaterial(int& failures) {
    auto loading = specimen(0.001, -0.003);
    loading.strength = silicateStrength({400., 0., 1400., 2000.}, 0.).value();
    const auto solid = advanceFaultResponse({}, loading).value();
    loading.normalDisplacementMeters = 0.;
    loading.strikeDisplacementMeters = 0.;
    loading.strength = silicateStrength({1520., 0.2, 1400., 2000.}, 0.).value();
    const auto softer = advanceFaultResponse(solid.response, loading).value();
    // Exact 50% stiffness drop at 20% melt. The new relaxation time
    // exceeds 2e9 s, so allow a 5e-10 relative change for the one-second hold.
    requireSimulationNear(failures, "Half modulus at 20% melt", softer.trialNormalStressPascals, 285156.25, 0.00015,
                          "Pa");
    requireSimulationNear(failures, "Same shear strain at 20% melt", softer.trialShearStressPascals, 342187.5, 0.00018,
                          "Pa");
    const auto broken = advanceFaultResponse({}, specimen(0.25)).value();
    for (const double melt : {0.4, 1.}) {
        loading.strength = silicateStrength({1400. + 600. * melt, melt, 1400., 2000.}, 0.).value();
        loading.strikeDisplacementMeters = 10.;
        requireSimulationCondition(failures,
                                   advanceFaultResponse(softer.response, loading).value().response == FaultResponse{} &&
                                       advanceFaultResponse(broken.response, loading).value().response ==
                                           FaultResponse{},
                                   "Loss of the crystal network erases elastic strain and the material contact");
    }
}

void checkRejection(int& failures) {
    auto invalid = specimen(0.);
    invalid.durationSeconds = 0.;
    requireSimulationCondition(failures, !advanceFaultResponse({}, invalid), "Reject zero duration");
    invalid = specimen(0.);
    invalid.sampleLengthMeters = -1.;
    requireSimulationCondition(failures, !advanceFaultResponse({}, invalid), "Reject negative length");
    const double infinity = std::numeric_limits<double>::infinity();
    requireSimulationCondition(failures,
                               !advanceFaultResponse({}, specimen(infinity)) &&
                                   !advanceFaultResponse({}, specimen(0., 0., 0., -1.)) &&
                                   !advanceFaultResponse({}, specimen(std::numeric_limits<double>::max())),
                               "Reject nonfinite movement, negative confinement and stress overflow");
    requireSimulationCondition(
        failures,
        !advanceFaultResponse({.openingMeters = -1., .fractured = true}, specimen(0.)) &&
            !advanceFaultResponse({.strikeSlipMeters = 1.}, specimen(0.)) &&
            !advanceFaultResponse({.elasticNormalStrain = 1., .openingMeters = 1., .fractured = true}, specimen(0.)),
        "Reject negative opening, unbroken slip and an open loaded contact");
}

} // namespace

int runFaultResponseTests() {
    int failures = 0;
    checkElasticLimits(failures);
    checkFirstFailure(failures);
    checkClosure(failures);
    checkFriction(failures);
    checkDuration(failures);
    checkSlidingOnset(failures);
    checkMaterial(failures);
    checkRejection(failures);
    return failures;
}

} // namespace derivean::simulation::test
