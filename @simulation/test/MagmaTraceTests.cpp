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

using magmaTraceReference::checkCooling;
using magmaTraceReference::contact;
using magmaTraceReference::feed;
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
                          2283560706.041874, 2.5e-5, "kg");
    requireSimulationNear(failures, "42/9765 liquid debit", specificEnergy(extracted), 3657675.4187737484, 1.e-8,
                          "J/kg");
    requireSimulationCondition(failures,
                               delivered.mass == extracted.mass && delivered.internalEnergy < extracted.internalEnergy,
                               "42/9765 every mass count arrives, leaving heat in the host");
}

void checkTransitBoundary(int& failures, planet::MagmaFeed timed, const MagmaPath& completed) {
    for (double duration : {0.5 * completed.travelSeconds, completed.travelSeconds}) {
        timed.seconds = duration;
        requireSimulationCondition(failures, requirePath(timed, contact).transfer == world::MagmaBudget{},
                                   "No completed batch through the first transit");
    }
    timed.seconds = std::nextafter(completed.travelSeconds, feed.seconds);
    requireSimulationCondition(failures, requirePath(timed, contact).transfer.extracted.mass > 0,
                               "The first representable interval beyond transit completes a batch");
}

void checkSensitivity(int& failures, const MagmaPath& direct) {
    checkCooling(failures, "42/9765", direct, 2787581.3705168394);
    auto wider = contact;
    wider.mouthWidthMeters *= 2.;
    const auto doubled = requirePath(feed, wider);
    requireSimulationNear(failures, "Synthetic double mouth width, unchanged cell",
                          kilograms(doubled.transfer.extracted), 4567121412.28724, 5.e-5, "kg");
    checkCooling(failures, "Double mouth width", doubled, 3114588.912906103);
    auto conductive = feed;
    conductive.conductivityWattsPerMeterKelvin *= 2.;
    checkCooling(failures, "Double conductivity", requirePath(conductive, contact), 2442240.9100377766, 2.);
    auto diluted = feed;
    diluted.collectingAreaSquareMeters *= 4.;
    const auto partial = requirePath(diluted, contact);
    checkCooling(failures, "Fourfold area", partial, 1700333.6968374436);
    const auto [extracted, delivered] = partial.transfer;
    // Hirschmann (2000), Table 2 and Nikolaou et al. (2019), (1,A4).
    const double fraction = kilograms(delivered) / kilograms(extracted);
    requireSimulationNear(failures, "Fourfold collection area, partial melt at the lip", fraction, 0.3003107417131756,
                          1.e-13, "kg/kg");
    requireSimulationNear(failures, "Partial delivery at 0 Pa", (specificEnergy(delivered) - 400000.) / 1000.,
                          std::lerp(1393.81061, 2014.497, fraction), 1.e-9, "K");

    diluted.collectingAreaSquareMeters = 16. * feed.collectingAreaSquareMeters;
    const auto stopped = requirePath(diluted, contact);
    requireSimulationNear(failures, "Sixteenfold collection area halves pressure", stopped.pressureHeadPascals,
                          direct.pressureHeadPascals / 2., 1.e-7, "Pa");
    requireSimulationCondition(failures,
                               stopped.transfer.extracted.mass > 0 && stopped.transfer.extracted.internalEnergy > 0 &&
                                   stopped.transfer.delivered == MagmaAmount{},
                               "Frozen sheet leaves both counts in the host");
    // First intersection of the sheet integral with the S04 solidus,
    // bracketed in fractions of the 76 km column. Allow 1 mm in the rise.
    requireSimulationNear(failures, "Sixteenfold area, 2.867379 GPa arrest", stopped.riseMeters, 9036.382989868467,
                          0.001, "m");
    requireSimulationNear(failures, "Time to arrest", stopped.travelSeconds * stopped.velocityMetersPerSecond,
                          stopped.riseMeters, 0.001, "m");
    checkTransitBoundary(failures, diluted, stopped);

    diluted.collectingAreaSquareMeters = 5. * feed.collectingAreaSquareMeters;
    diluted.pressurePascals = 10.e9;
    diluted.source.solidusKelvin = 2200.158186267678;
    const auto first = requirePath(diluted, contact);
    magmaTraceReference::checkFrozenInterval(failures, first);
    requireSimulationCondition(failures, first.transfer.delivered == MagmaAmount{},
                               "Earlier freezing prevents delivery even if decompression could restore melt");
    requireSimulationNear(failures, "Supply delayed only until first arrest", kilograms(first.transfer.extracted),
                          456712141.24582253, 5.e-6, "kg");
    requireSimulationNear(failures, "10 GPa first crossing at 5.673324 GPa", first.riseMeters, 33004.63875244198, 0.001,
                          "m");
    requireSimulationNear(failures, "Time to first crossing", first.travelSeconds, 7050.37207534417, 1.e-6, "s");
}

void checkDuration(int& failures, const MagmaPath& direct) {
    auto timed = feed;
    checkTransitBoundary(failures, timed, direct);
    timed.seconds = 2. * direct.travelSeconds;
    const auto extracted = [&] {
        return kilograms(requirePath(timed, contact).transfer.extracted);
    };
    // Two transit times leave one transit for throughput. Check half the
    // supply, then ρ times the slot volume, then the resident share.
    requireSimulationNear(failures, "Half the inflow share", extracted(), 1141780353.316165, 1.5e-5, "kg");
    timed.upwellingKilograms = 8.e19;
    requireSimulationNear(failures, "One slot volume in one transit", extracted(), 5706908228.310257, 3.e-4, "kg");
    timed.seconds = feed.seconds;
    requireSimulationNear(failures, "Resident share less transit delay", extracted(), 81551803850.41843, 0.001, "kg");
}

void checkReservations(int& failures) {
    using magmaTraceReference::narrow;
    constexpr auto shared = magmaTraceReference::halfMeltFeed();
    const auto first = requirePath(shared, narrow);
    auto other = narrow;
    ++other.markerIndex;
    const auto second = requirePath(shared, other, first.transfer.extracted);
    requireSimulationNear(failures, "2.5 GPa narrow feeder freezes", first.travelSeconds, 354.8246191634952, 1.e-7,
                          "s");
    requireSimulationCondition(failures,
                               first.feederWidthMeters == narrow.mouthWidthMeters &&
                                   second.feederWidthMeters == narrow.mouthWidthMeters &&
                                   second.markerIndex == other.markerIndex && second.cellIndex == narrow.cellIndex,
                               "The mouth caps the aperture for two markers over the same source");
    magmaTraceReference::checkReservedCounts(failures, first.transfer.extracted, 367'986'778.);
    magmaTraceReference::checkReservedCounts(failures, second.transfer.extracted, 367'986'779.);
    requireSimulationCondition(failures, !traceMagma(shared, other, {41'943'040, 367'986'779}),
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
    invalid.direction = {0., 0., 2.};
    requireSimulationCondition(failures, !traceMagma(feed, invalid), "Reject a nonunit radial direction");
    invalid = contact;
    invalid.outletHeightMeters = contact.sourceHeightMeters - 1.;
    requireSimulationCondition(failures, !traceMagma(feed, invalid), "Reject a descending contact");
    invalid = contact;
    invalid.tipLengthMeters = 3. * contact.halfLengthMeters;
    requireSimulationCondition(failures, !traceMagma(feed, invalid), "Reject tips exceeding the entire length");
    auto changed = feed;
    changed.pressurePascals = std::nextafter(10.e9, 11.e9);
    requireSimulationCondition(failures, !traceMagma(changed, contact), "Reject pressure just above 10 GPa");
    changed = feed;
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
