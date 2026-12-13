#include "MagmaTraceReference.hpp"
#include "SimulationTestSupport.hpp"
#include "magma-transport/fn/TraceMagma.hpp"
#include "world-balance/fn/Quantities.hpp"

#include <cmath>
#include <format>
#include <limits>
#include <source_location>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using magmaTraceReference::contact;
using magmaTraceReference::feed;
using magmaTraceReference::meanEnergyJoulesPerKilogram;
using planet::MagmaPath;
using planet::traceMagma;
using world::MagmaAmount;

MagmaPath requirePath(const planet::MagmaFeed& source, const planet::MagmaContact& opening, MagmaAmount assigned = {},
                      std::source_location location = std::source_location::current()) {
    const auto path = traceMagma(source, opening, assigned);
    if (!path) {
        throw std::runtime_error(std::format("Rejected valid trace at line {}, marker {}, {} Pa, {} m², {} s",
                                             location.line(), opening.markerIndex, source.pressurePascals,
                                             source.collectingAreaSquareMeters, source.seconds));
    }
    return *path;
}

double kilograms(MagmaAmount amount) {
    return world::massKilograms({.mass = amount.mass});
}

double specificEnergy(MagmaAmount amount) {
    return world::specificEnergyJoulesPerKilogram(amount.internalEnergy, amount.mass);
}

void checkMeasuredColumn(int& failures, const MagmaPath& path) {
    magmaTraceReference::checkMechanicalBalance(failures, path);
    const auto [extracted, delivered] = path.transfer;
    requireSimulationNear(failures, "42/9765 upwelling share less transit delay", kilograms(extracted),
                          4567121412.287239, 5.e-5, "kg");
    requireSimulationNear(failures, "42/9765 liquid debit", specificEnergy(extracted), 3657675.4187737484, 1.e-8,
                          "J/kg");
    requireSimulationCondition(failures,
                               delivered.mass == extracted.mass && delivered.internalEnergy < extracted.internalEnergy,
                               "42/9765 every mass count arrives, leaving heat in the host");
}

void checkCooling(int& failures, const MagmaPath& path, double conductivityRatio = 1.) {
    // At 0 Pa invert separation: cT + L in the liquid, cT in the solid.
    // The energy comparison allows 0.0001 J/kg after doubling resolution.
    const auto [extracted, delivered] = path.transfer;
    const double liquidFraction = kilograms(delivered) / kilograms(extracted);
    const double liquidEnergy = specificEnergy(delivered);
    const double seconds = path.travelSeconds * conductivityRatio;
    const double coarse = meanEnergyJoulesPerKilogram(path.feederWidthMeters, seconds, 512);
    const double fine = meanEnergyJoulesPerKilogram(path.feederWidthMeters, seconds, 1024);
    requireSimulationNear(failures, "42/9765 sheet quadrature 512 vs 1024", coarse, fine, 1.e-4, "J/kg");
    requireSimulationNear(failures, "42/9765 heat left in both phases", liquidEnergy - 400000. * (1. - liquidFraction),
                          fine, 1.e-4, "J/kg");
}

void checkSensitivity(int& failures, const MagmaPath& direct) {
    checkCooling(failures, direct);
    auto conductive = feed;
    conductive.conductivityWattsPerMeterKelvin *= 2.;
    checkCooling(failures, requirePath(conductive, contact), 2.);
    auto diluted = feed;
    diluted.collectingAreaSquareMeters *= 4.;
    const auto partial = requirePath(diluted, contact);
    checkCooling(failures, partial);
    const auto [extracted, delivered] = partial.transfer;
    requireSimulationCondition(failures, delivered.mass > 0 && delivered.mass < extracted.mass,
                               "Fourfold collection area leaves crystals behind at the lip");
    // Hirschmann (2000), Table 2 and Nikolaou et al. (2019), (1,A4).
    const double fraction = kilograms(delivered) / kilograms(extracted);
    requireSimulationNear(failures, "Partial delivery at 0 Pa", (specificEnergy(delivered) - 400000.) / 1000.,
                          std::lerp(1393.81061, 2014.497, fraction), 1.e-9, "K");

    diluted.collectingAreaSquareMeters *= 4.;
    const auto stopped = requirePath(diluted, contact);
    requireSimulationNear(failures, "Sixteenfold collection area halves pressure", stopped.pressureHeadPascals,
                          direct.pressureHeadPascals / 2., 1.e-7, "Pa");
    requireSimulationCondition(failures,
                               stopped.transfer.extracted.mass > 0 && stopped.transfer.extracted.internalEnergy > 0 &&
                                   stopped.transfer.delivered == MagmaAmount{},
                               "Frozen sheet leaves both counts in the host");
    // Bracketed intersections of the independent sheet integral with the
    // local solidus. Allow 1 mm in 76 km. No extrapolation to the surface.
    requireSimulationNear(failures, "42/9765 reduced share, 1.918306 GPa arrest", stopped.riseMeters, 31293.897808,
                          0.001, "m");
    requireSimulationNear(failures, "Time to arrest", stopped.travelSeconds * stopped.velocityMetersPerSecond,
                          stopped.riseMeters, 0.001, "m");

    diluted.collectingAreaSquareMeters = 10. * feed.collectingAreaSquareMeters;
    diluted.pressurePascals = 10.e9;
    diluted.source.solidusKelvin = 2200.158186267678;
    const auto first = requirePath(diluted, contact);
    const double mouthEnergy =
        meanEnergyJoulesPerKilogram(first.feederWidthMeters, direct.riseMeters / first.velocityMetersPerSecond, 1024);
    requireSimulationCondition(failures,
                               mouthEnergy > 1393810.61 && first.transfer.extracted.mass > 0 &&
                                   first.transfer.delivered == MagmaAmount{},
                               "10 GPa: earlier freezing precludes remelting at 0 Pa");
    requireSimulationNear(failures, "10 GPa first crossing at 5.673324 GPa", first.riseMeters, 33004.638754, 0.001,
                          "m");
}

void checkDuration(int& failures, const MagmaPath& direct) {
    auto timed = feed;
    for (double duration : {0.5 * direct.travelSeconds, direct.travelSeconds}) {
        timed.seconds = duration;
        requireSimulationCondition(failures, requirePath(timed, contact).transfer == world::MagmaBudget{},
                                   "No completed batch through the first transit");
    }
    timed.seconds = 2. * direct.travelSeconds;
    const auto extracted = [&] {
        return kilograms(requirePath(timed, contact).transfer.extracted);
    };
    // Two transit times leave exactly one transit for throughput. First
    // supply binds, then the mass of one full slot, then the entire share.
    requireSimulationNear(failures, "Half the inflow share", extracted(), 2283560706.6323295, 5.e-5, "kg");
    timed.upwellingKilograms = 8.e19;
    requireSimulationNear(failures, "One slot volume in one transit", extracted(), 8324122214.961184, 4.e-4, "kg");
    timed.seconds = feed.seconds;
    requireSimulationNear(failures, "Resident share less transit delay", extracted(), 163103607708.10406, 0.002, "kg");
}

void checkReservations(int& failures) {
    // At 36 GPa, 3325 K gives half melt and 3725000 J/kg liquid. A quarter
    // footprint takes 2^14 mass counts out of 2^17 upwelling counts. The
    // transit correction is < 0.001 count. Each costs 232812.5 energy counts.
    auto shared = feed;
    constexpr auto mass = world::UnsignedCount{1} << 106u;
    shared.source = {{mass, (mass >> 18u) * 3'725'000}, 3325., 0.5, 2800.};
    shared.pressurePascals = 36.e9;
    shared.collectingAreaSquareMeters = 4. * 236.11257862611896;
    shared.upwellingKilograms = 0x1p-33;
    const auto first = requirePath(shared, contact);
    auto other = contact;
    ++other.markerIndex;
    const auto second = requirePath(shared, other, first.transfer.extracted);
    requireSimulationCondition(failures,
                               first.feederWidthMeters == contact.mouthWidthMeters &&
                                   second.markerIndex == other.markerIndex && second.cellIndex == contact.cellIndex,
                               "The mouth caps the aperture for two markers over the same source");
    // Half a count tolerance requires exact equality for these small integers.
    const auto debit = [&](const MagmaAmount& amount, double energy) {
        requireSimulationNear(failures, "Quarter footprint with half melt", world::wholeUnits(amount.mass), 16384., 0.5,
                              "mass counts");
        requireSimulationNear(failures, "Cumulative energy rounding", world::wholeUnits(amount.internalEnergy), energy,
                              0.5, "energy counts");
    };
    debit(first.transfer.extracted, 232812.);
    debit(second.transfer.extracted, 232813.);
    requireSimulationCondition(failures, !traceMagma(shared, other, {16384, 232813}),
                               "Reject one spurious energy count in the prior withdrawal");
}

void checkBarriers(int& failures, const MagmaPath& direct) {
    auto changed = feed;
    auto closed = contact;
    closed.mouthWidthMeters = 0.;
    const auto blocked = [&](const planet::MagmaContact& opening) {
        const auto path = traceMagma(changed, opening);
        return path && path->transfer == world::MagmaBudget{} && path->velocityMetersPerSecond == 0. &&
               path->pressureHeadPascals == 0. && path->riseMeters == 0.;
    };
    requireSimulationCondition(failures, blocked(closed), "Closing the same mouth disconnects the source");
    changed.source = {.temperatureKelvin = 1200., .solidusKelvin = feed.source.solidusKelvin};
    requireSimulationCondition(failures, blocked(contact), "No liquid in solid rock");
    changed.source.temperatureKelvin = 0.;
    const auto empty = requirePath(changed, contact);
    requireSimulationCondition(
        failures, blocked(contact) && empty.sourceTemperatureKelvin == 0. && empty.availableMeltKilograms == 0.,
        "Exhaustion creates no source measurement");
    changed = feed;
    changed.hostDensityKilogramsPerCubicMeter = 3900.;
    requireSimulationCondition(failures, blocked(contact), "Negative buoyancy supplies no pressure head");
    changed = feed;
    changed.host.shearModulusPascals = 0.;
    requireSimulationCondition(failures, blocked(contact), "No elastic fracture in a disconnected host");
    changed = feed;
    changed.upwellingKilograms = 0.;
    requireSimulationCondition(failures, requirePath(changed, contact).transfer == world::MagmaBudget{},
                               "A liquid stock without upwelling supplies no batch");
    changed = feed;
    for (double factor : {1., 1.01}) {
        changed.host.tensileStrengthPascals = factor * direct.pressureHeadPascals;
        const auto path = requirePath(changed, contact);
        requireSimulationCondition(failures,
                                   path.pressureHeadPascals == direct.pressureHeadPascals &&
                                       path.feederWidthMeters == 0. && path.transfer == world::MagmaBudget{},
                                   "Pressure at or below tensile strength cannot open a feeder");
    }
    changed.host.tensileStrengthPascals = 0.99 * direct.pressureHeadPascals;
    const auto open = requirePath(changed, contact);
    requireSimulationCondition(failures,
                               open.feederWidthMeters > 0. && open.feederWidthMeters < direct.feederWidthMeters &&
                                   open.transfer.extracted.mass > 0,
                               "One percent excess pressure starts ascent");
}

void checkInvalidInputs(int& failures) {
    auto invalid = contact;
    invalid.direction = {};
    requireSimulationCondition(failures, !traceMagma(feed, invalid), "Reject a missing radial direction");
    invalid = contact;
    invalid.outletHeightMeters = contact.sourceHeightMeters - 1.;
    requireSimulationCondition(failures, !traceMagma(feed, invalid), "Reject a descending contact");
    invalid = contact;
    invalid.tipLengthMeters = 3. * contact.halfLengthMeters;
    requireSimulationCondition(failures, !traceMagma(feed, invalid), "Reject tips exceeding the entire length");
    auto changed = feed;
    changed.conductivityWattsPerMeterKelvin = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures, !traceMagma(changed, contact), "Reject nonfinite conductivity");
    changed = feed;
    changed.seconds = -1.;
    requireSimulationCondition(failures, !traceMagma(changed, contact), "Reject a negative interval");
    changed = feed;
    changed.collectingAreaSquareMeters = 0.;
    requireSimulationCondition(failures, !traceMagma(changed, contact), "Reject zero collecting area");
    changed = feed;
    changed.source.liquid.internalEnergy = -1;
    requireSimulationCondition(failures, !traceMagma(changed, contact), "Reject a negative liquid energy count");
    for (MagmaAmount bad : {MagmaAmount{-1, 1}, MagmaAmount{1, -1}, MagmaAmount{0, 1},
                            MagmaAmount{feed.source.liquid.mass + 1, feed.source.liquid.internalEnergy}}) {
        requireSimulationCondition(failures, !traceMagma(feed, contact, bad), "Reject impossible prior withdrawals");
    }
}

} // namespace

int runMagmaTraceTests() {
    int failures{};
    const auto direct = requirePath(feed, contact);
    checkMeasuredColumn(failures, direct);
    checkSensitivity(failures, direct);
    checkDuration(failures, direct);
    checkReservations(failures);
    checkBarriers(failures, direct);
    checkInvalidInputs(failures);
    return failures;
}

} // namespace derivean::simulation::test
