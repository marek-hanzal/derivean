// The guards of the eddies a window uses (Neon DREV-NEON-075, 1a) and of the bands their envelope
// reads (1b).
#include "AtmosphereSphereFixture.hpp"

#include "astronomy/constant/DeepTime.hpp"
#include "atmosphere/fn/EddyBand.hpp"
#include "atmosphere/fn/SphereClosures.hpp"
#include "atmosphere/fn/SphereFlow.hpp"
#include "atmosphere/fn/SphereHour.hpp"
#include "atmosphere/fn/SpherePoisson.hpp"
#include "geometry/fn/SphereGrid.hpp"

#include <limits>
#include <stdexcept>

using namespace derivean::sim;
using namespace derivean::sim::atmosphere_sphere_test;

// At level 4 with a refresh due: published eddies with an infinity are not the window's, so the window
// is the one with finite published eddies bit for bit (flow and the refreshed eddies); a ζ with an
// infinity is, through its band, so the window throws before anything changes (flow, eddies, clock
// and hour.stiffest). Fewer than two bands are refused by makeSphereClosures, in release too, and
// bands narrower than the envelope's reach in bands (R past their count) do not fit: fillClosures and
// advanceClosedHour throw before anything changes.
void derivean::sim::atmosphere_sphere_test::checkEddyGuards() {
    const SphereGrid grid = makeSphereGrid(4);
    const SphereStencil stencil = makeSphereStencil(grid);
    SpherePoisson poisson = makeSpherePoisson(grid, stencil);
    SphereFlow flow = makeSphereFlow(grid, rotationRateAt(PresentAge));
    std::vector<double> start = rossbyHaurwitz(grid, flow.rotation, 0), wave = harmonicField(grid, 12, 5);
    for (size_t c = 0; c < start.size(); ++c) start[c] += 1e-5 * wave[c];
    expect(setVorticity(flow, grid, stencil, poisson, start), "the start did not invert");
    SphereClosures closures = makeSphereClosures(grid, poisson, {}, grid.side);
    closures.growth.assign(size_t(grid.side), 1 / (1.5 * 86400));
    closures.since = closures.eddyEvery;

    SphereClosures stale = closures;
    stale.eddy[7] = std::numeric_limits<double>::infinity();
    expect(!closuresFit(stale, poisson), "published eddies with an infinity fit");
    SphereFlow clean = flow, replaced = flow;
    SphereHour cleanHour, replacedHour;
    expect(advanceClosedHour(cleanHour, clean, grid, stencil, poisson, closures) &&
               advanceClosedHour(replacedHour, replaced, grid, stencil, poisson, stale),
           "a refreshing window was not taken");
    expect(sameState(clean, replaced) && stale.eddy == closures.eddy && stale.since == closures.since,
           "the eddies a refresh replaces moved the window");

    SphereClosures fresh = makeSphereClosures(grid, poisson, {}, grid.side);
    fresh.growth = closures.growth;
    fresh.since = fresh.eddyEvery;
    const SphereClosures before = fresh;
    SphereFlow spoiled = flow;
    spoiled.vorticity[7] = std::numeric_limits<double>::infinity();
    const SphereFlow kept = spoiled;
    SphereHour hour;
    bool threw = false;
    try {
        (void)advanceClosedHour(hour, spoiled, grid, stencil, poisson, fresh);
    } catch (const std::invalid_argument&) { threw = true; }
    expect(threw && sameState(spoiled, kept) && fresh.eddy == before.eddy && fresh.since == before.since && hour.stiffest == 0,
           "a window refreshed from an infinite ζ was taken or changed something");

    for (int few : {1, 0, -3}) {
        bool refused = false;
        try {
            (void)makeSphereClosures(grid, poisson, {}, few);
        } catch (const std::invalid_argument&) { refused = true; }
        expect(refused, "closures of fewer than two bands were made", few);
    }
    SphereClosures narrow = closures;
    narrow.bands.width = 1e-3;   // R = round(11.25° / 0.057°) = 196 bands against 16
    const SphereClosures held = narrow;
    expect(!closuresFit(narrow, poisson), "bands narrower than the envelope's reach fit");
    SphereForcing forcing;
    int thrown = 0;
    try {
        fillClosures(narrow, grid, poisson, flow, forcing);
    } catch (const std::invalid_argument&) { ++thrown; }
    SphereFlow untouched = flow;
    SphereHour narrowHour;
    try {
        (void)advanceClosedHour(narrowHour, untouched, grid, stencil, poisson, narrow);
    } catch (const std::invalid_argument&) { ++thrown; }
    expect(thrown == 2 && sameState(untouched, flow) && narrow.eddy == held.eddy && narrow.since == held.since && narrowHour.stiffest == 0,
           "closures past the envelope's reach were used");
}
