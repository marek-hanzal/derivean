// Issue #62 ([MR-3]) pre-gates & solver contract suite:
//   Probe 1 (Gate A): Strait vs isthmus, Godfrey (1989) island-rule barotropic transport,
//                     per-basin salinity/heat conservation across strait closing & reopening, 1v4 bit-exactness.
//   Probe 2 (Gate B): Leung & Ghan (1998) directional subgrid orography (ridge vs flat plain with
//                     identical coarse mean + orthogonally rotated N-S vs E-W ridges), implicit moisture diffusion.
//   Probe 3 (Carbon): Spatial per-cell reactive basalt Ca memory (warm vs cold kinetics), pure trial
//                     read-only invariant, commit-only debit (<1e-12 C/Ca conservation), checkpoint v28 round-trip.
//   Probe 4 (Flexure): Geometric Multigrid V-cycle PCG bounded iterations across L3/L4/L5 + 1v4 bit-exactness.
//   Probe 5 (Glacier): Unconditionally stable IMEX/implicit SIA (Bueler et al. 2005 dome, large-dt stability,
//                     dt vs 2*dt/2 convergence, calving conservation <1e-12, 1v4 bit-exactness).
#include "carbon/fn/Carbon.hpp"
#include "carbon/fn/CarbonWeathering.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "glaciology/fn/ShallowIceFlow.hpp"
#include "glaciology/fn/StepGlaciology.hpp"
#include "grid/fn/GridRemap.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "isostasy/fn/FlexuralSolver.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Ocean.hpp"
#include "ocean/fn/OceanInternal.hpp"
#include "physics/constant/Earth.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "tectonics/fn/CrustTransport.hpp"
#include "tectonics/fn/Subduction.hpp"
#include "weather/fn/Climate.hpp"
#include "weather/fn/DirectionalOrography.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numbers>
#include <vector>

using namespace derivean;

namespace {

void require(bool cond, const char* msg, double a = 0.0, double b = 0.0) {
    if (cond) return;
    std::fprintf(stderr, "MultiResPreGatesContracts FAILED: %s (a=%.12g, b=%.12g)\n", msg, a, b);
    std::exit(1);
}

ocean::OceanSolveInput makeOceanInput(const grid::IcoGrid& g, const std::vector<float>& elev,
                                      ocean::OceanState& oc, const std::vector<float>& precip) {
    return {
        .grid = g,
        .elevation = elev,
        .ocean = oc,
        .precipitation = precip,
        .timeYears = 4.5e9,
        .omega = 7.292115e-5,
        .surfaceKelvin = 288.0,
        .boilingKelvin = 373.15,
        .surfacePressurePa = 101325.0,
        .dryGases = {40.0, 21'000.0},
    };
}

// Probe 1 — Gate A: Strait vs isthmus, Godfrey (1989) island rule, per-basin salt/heat conservation, 1v4 bit-exact.
void probe1GateAOcean() {
    const grid::IcoGrid g = grid::makeIcoGrid(4);
    const size_t n = size_t(g.cells);
    const std::vector<float> uniformPrecip(n, 1.0f);

    // 1a + 1c: Two hemispheres separated by a meridional land wall along |y| < 0.16 (or x == 0 plane),
    // with a narrow equatorial strait near (x > 0.7, |y| < 0.16, |z| < 0.14).
    auto buildTwoBasinWorld = [&](bool openStrait) {
        ocean::OceanState oc{};
        oc.seaLevel = 0.0;
        oc.surfaceWater = 1.0e18;
        oc.salinity = 35.0;
        oc.oceanWet.assign(n, 1);
        oc.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        std::vector<float> elev(n, -3000.0f);
        for (size_t i = 0; i < n; ++i) {
            const auto u = g.centre[i];
            const bool onWall = std::abs(u.y) < 0.18;
            const bool inStrait = openStrait && u.x > 0.65 && std::abs(u.z) < 0.20;
            if (onWall && !inStrait) {
                oc.oceanWet[i] = 0;
                elev[i] = 500.0f;
            }
        }
        return std::pair{std::move(oc), std::move(elev)};
    };

    auto [ocClosed, elevClosed] = buildTwoBasinWorld(false);
    auto [ocOpen, elevOpen] = buildTwoBasinWorld(true);
    // Match wet area closely by drying a comparable number of far-interior cells in ocOpen.
    int extraWet = 0;
    for (size_t i = 0; i < n; ++i) extraWet += int(ocOpen.oceanWet[i]) - int(ocClosed.oceanWet[i]);
    for (size_t i = 0; i < n && extraWet > 0; ++i) {
        if (ocOpen.oceanWet[i] && g.centre[i].y > 0.75) { ocOpen.oceanWet[i] = 0; elevOpen[i] = 500.0f; --extraWet; }
    }

    // Set 50 kg/m^3 in Northern/East (+y) basin and 20 kg/m^3 in Southern/West (-y) basin.
    ocClosed.oceanSalinity.assign(n, 0.0f);
    double areaA = 0.0, areaB = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (!ocClosed.oceanWet[i]) continue;
        if (g.centre[i].y > 0.0) { ocClosed.oceanSalinity[i] = 50.0f; areaA += g.area[i]; }
        else { ocClosed.oceanSalinity[i] = 20.0f; areaB += g.area[i]; }
    }
    const double meanSalClosed = (50.0 * areaA + 20.0 * areaB) / (areaA + areaB);
    ocClosed.salinity = meanSalClosed;

    ocean::solveOcean(makeOceanInput(g, elevClosed, ocClosed, uniformPrecip));
    require(ocClosed.diagnostics.gyreConverged && ocClosed.diagnostics.basinCount == 2,
            "Gate A closed isthmus resolves 2 independent converged basins",
            double(ocClosed.diagnostics.gyreIterations), ocClosed.diagnostics.gyreRelativeResidual);
    double sumA = 0.0, sumB = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (!ocClosed.oceanWet[i]) continue;
        if (g.centre[i].y > 0.0) sumA += g.area[i] * double(ocClosed.oceanSalinity[i]);
        else sumB += g.area[i] * double(ocClosed.oceanSalinity[i]);
    }
    const double meanA = sumA / areaA, meanB = sumB / areaB;
    require(std::abs(meanA - 50.0) < 0.25 && std::abs(meanB - 20.0) < 0.25,
            "Gate A disconnected basins strictly preserve 50 & 20 kg/m^3 without cross-land collapse", meanA, meanB);

    // Transect across the strait plane (y > 0 side 1, y <= 0 side 2) strictly on x > 0.5.
    std::vector<uint8_t> straitSides(n, 0);
    for (size_t i = 0; i < n; ++i)
        if (g.centre[i].x > 0.5) straitSides[i] = g.centre[i].y > 0.0 ? 1 : 2;
    const auto fluxClosed = ocean::measureOceanTransect(g, ocClosed, elevClosed, straitSides);
    require(fluxClosed.wetEdges == 0 && fluxClosed.volumeTransportM3S == 0.0 && fluxClosed.saltFluxKgS == 0.0,
            "Gate A closed isthmus blocks all volume/heat/salt transect flux", fluxClosed.wetEdges);

    // Reopen the strait starting from the 50 vs 20 basin state -> conserves total salt & transfers salt/heat!
    ocOpen.oceanSalinity.assign(n, 0.0f);
    double openSaltBefore = 0.0, openAreaTotal = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (!ocOpen.oceanWet[i]) continue;
        const float s0 = g.centre[i].y > 0.0 ? 50.0f : 20.0f;
        ocOpen.oceanSalinity[i] = s0;
        openSaltBefore += g.area[i] * double(s0);
        openAreaTotal += g.area[i];
    }
    ocOpen.salinity = openSaltBefore / openAreaTotal;
    ocean::solveOcean(makeOceanInput(g, elevOpen, ocOpen, uniformPrecip));
    require(ocOpen.diagnostics.gyreConverged && ocOpen.diagnostics.basinCount == 1,
            "Gate A reopened strait merges into 1 converged basin", ocOpen.diagnostics.basinCount);
    double openSaltAfter = 0.0, openMeanA = 0.0, openAreaA = 0.0, openMeanB = 0.0, openAreaB = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (!ocOpen.oceanWet[i]) continue;
        const double s = double(ocOpen.oceanSalinity[i]);
        openSaltAfter += g.area[i] * s;
        if (g.centre[i].y > 0.0) { openMeanA += g.area[i] * s; openAreaA += g.area[i]; }
        else { openMeanB += g.area[i] * s; openAreaB += g.area[i]; }
    }
    openMeanA /= openAreaA; openMeanB /= openAreaB;
    const double saltRelErr = std::abs(openSaltAfter - openSaltBefore) / openSaltBefore;
    const auto fluxOpen = ocean::measureOceanTransect(g, ocOpen, elevOpen, straitSides);
    require(saltRelErr < 1.0e-3 && openMeanA < 45.0 && openMeanB > 25.0,
            "Gate A reopened strait conserves total salt mass while mixing 50 & 20 basins", openMeanA, openMeanB);
    require(fluxOpen.wetEdges > 0 && (std::abs(fluxOpen.volumeTransportM3S) > 1.0e4 || std::abs(fluxOpen.saltFluxKgS) > 1.0e4),
            "Gate A reopened strait carries nonzero ocean transect volume/salt/heat transport",
            fluxOpen.volumeTransportM3S, fluxOpen.saltFluxKgS);

    // 1b: Godfrey (1989) Island Rule: continent + detached mid-latitude island with strong zonal wind shear.
    auto runIslandCase = [&](bool attachBridge) {
        ocean::OceanState oc{};
        oc.seaLevel = 0.0; oc.surfaceWater = 1.0e18; oc.salinity = 35.0;
        oc.oceanWet.assign(n, 1); oc.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        std::vector<float> elev(n, -3000.0f);
        std::vector<geometry::Vec3> wind(n);
        for (size_t i = 0; i < n; ++i) {
            const auto u = g.centre[i];
            const auto f = geometry::geographicFrame(u);
            // Zonal wind: strong westerlies north of z = 0.25, strong easterlies south of z = -0.15.
            wind[i] = f.first * (12.0 * std::sin(2.5 * u.z));
            const bool onContinent = u.z > 0.65;
            const bool onIsland = u.x > 0.65 && std::abs(u.y) < 0.35 && u.z > -0.10 && u.z < 0.30;
            const bool onBridge = attachBridge && u.x > 0.55 && std::abs(u.y) < 0.20 && u.z >= 0.25 && u.z <= 0.70;
            if (onContinent || onIsland || onBridge) { oc.oceanWet[i] = 0; elev[i] = 500.0f; }
        }
        ocean::solveOcean(makeOceanInput(g, elev, oc, uniformPrecip), wind);
        // Channel transect between northern continent (z > 0.65) and island (z < 0.30) along y = 0, x > 0.5.
        std::vector<uint8_t> chanSides(n, 0);
        for (size_t i = 0; i < n; ++i)
            if (g.centre[i].x > 0.45 && g.centre[i].z > 0.15 && g.centre[i].z < 0.72)
                chanSides[i] = g.centre[i].y >= 0.0 ? 1 : 2;
        return std::pair{oc, ocean::measureOceanTransect(g, oc, elev, chanSides)};
    };
    const auto [ocIsland, fluxIsland] = runIslandCase(false);
    const auto [ocBridged, fluxBridged] = runIslandCase(true);
    require(ocIsland.diagnostics.gyreConverged && ocIsland.diagnostics.islandCount == 1
                && ocIsland.diagnostics.gyreRelativeResidual < 1.0e-7,
            "Gate A Godfrey island-rule BiCGSTAB converges cleanly with 1 detached island",
            ocIsland.diagnostics.islandCount, ocIsland.diagnostics.gyreRelativeResidual);
    require(std::abs(fluxIsland.volumeTransportM3S) > 1.0e5 && fluxBridged.wetEdges == 0,
            "Gate A Godfrey island allows nonzero net barotropic throughflow that vanishes when bridged",
            fluxIsland.volumeTransportM3S, double(fluxBridged.wetEdges));

    // 1e: EXT-P1-B1 (volume-weighted per-basin salt conservation with strongly varying depths),
    //     EXT-P1-B2 (SST thermal history across finite dtSec + long-time convergence),
    //     EXT-P1-B3 (zero net volume flux across closed interior contour in a wet basin).
    {
        std::vector<float> varElev(n, -60.0f);
        ocean::OceanState uneven{};
        uneven.seaLevel = 0.0; uneven.surfaceWater = 1.0e18;
        uneven.oceanWet.assign(n, 1); uneven.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        uneven.oceanSalinity.assign(n, 0.0f); uneven.seaSurfaceTemp.assign(n, 271.35f);
        double saltBeforeA = 0.0, saltBeforeB = 0.0, volBeforeA = 0.0, volBeforeB = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const auto u = g.centre[i];
            if (std::abs(u.y) < 0.20) { uneven.oceanWet[i] = 0; varElev[i] = 100.0f; continue; }
            const bool shallow = u.z > 0.0;
            varElev[i] = shallow ? -10.0f : -600.0f;
            const float s0 = (u.y > 0.0) ? (shallow ? 50.0f : 20.0f) : (shallow ? 42.0f : 18.0f);
            uneven.oceanSalinity[i] = s0;
            uneven.seaSurfaceTemp[i] = (u.y > 0.0) ? 300.0f : 280.0f;
            const double v = double(-varElev[i]) * g.area[i];
            if (u.y > 0.0) { volBeforeA += v; saltBeforeA += v * double(s0); }
            else { volBeforeB += v; saltBeforeB += v * double(s0); }
        }
        uneven.salinity = (saltBeforeA + saltBeforeB) / (volBeforeA + volBeforeB);
        ocean::OceanState unevenAfter = uneven;
        const std::vector<geometry::Vec3> noWind(n);
        ocean::solveOcean(makeOceanInput(g, varElev, unevenAfter, uniformPrecip), noWind);
        double saltAfterA = 0.0, saltAfterB = 0.0;
        for (size_t i = 0; i < n; ++i) {
            if (!unevenAfter.oceanWet[i]) continue;
            const double v = double(-varElev[i]) * g.area[i];
            if (g.centre[i].y > 0.0) saltAfterA += v * double(unevenAfter.oceanSalinity[i]);
            else saltAfterB += v * double(unevenAfter.oceanSalinity[i]);
        }
        const double errA = std::abs(saltAfterA - saltBeforeA) / saltBeforeA;
        const double errB = std::abs(saltAfterB - saltBeforeB) / saltBeforeB;
        require(errA < 1.0e-6 && errB < 1.0e-6,
                "EXT-P1-B1 per-basin volume-weighted salt mass conserved under 60x depth variation", errA, errB);

        // EXT-P1-B2: Swapped 300K/280K prior SST histories remain distinct on finite short dtSec and converge at long dtSec.
        ocean::OceanState histA = uneven, histB = uneven;
        for (size_t i = 0; i < n; ++i)
            if (histB.oceanWet[i]) histB.seaSurfaceTemp[i] = 580.0f - histB.seaSurfaceTemp[i];
        auto inShortA = makeOceanInput(g, varElev, histA, uniformPrecip);
        auto inShortB = makeOceanInput(g, varElev, histB, uniformPrecip);
        inShortA.dtSec = inShortB.dtSec = 0.5 * 110.0 * 86400.0;
        ocean::solveOcean(inShortA, noWind);
        ocean::solveOcean(inShortB, noWind);
        double sumSstA = 0.0, sumSstB = 0.0, areaNorth = 0.0;
        for (size_t i = 0; i < n; ++i) {
            if (histA.oceanWet[i] && g.centre[i].y > 0.0) {
                sumSstA += g.area[i] * double(histA.seaSurfaceTemp[i]);
                sumSstB += g.area[i] * double(histB.seaSurfaceTemp[i]);
                areaNorth += g.area[i];
            }
        }
        const double shortDiffK = (sumSstA - sumSstB) / areaNorth;
        require(histA.seaSurfaceTemp != histB.seaSurfaceTemp && shortDiffK > 3.0,
                "EXT-P1-B2 finite short dtSec preserves distinct 300K vs 280K SST thermal history", shortDiffK);

        ocean::OceanState longA = uneven, longB = uneven;
        for (size_t i = 0; i < n; ++i)
            if (longB.oceanWet[i]) longB.seaSurfaceTemp[i] = 580.0f - longB.seaSurfaceTemp[i];
        auto inLongA = makeOceanInput(g, varElev, longA, uniformPrecip);
        auto inLongB = makeOceanInput(g, varElev, longB, uniformPrecip);
        inLongA.dtSec = inLongB.dtSec = 1.0e6 * 110.0 * 86400.0;
        ocean::solveOcean(inLongA, noWind);
        ocean::solveOcean(inLongB, noWind);
        double maxLongDiff = 0.0;
        for (size_t i = 0; i < n; ++i)
            if (longA.oceanWet[i]) maxLongDiff = std::max(maxLongDiff, std::abs(double(longA.seaSurfaceTemp[i]) - double(longB.seaSurfaceTemp[i])));
        require(maxLongDiff < 0.02, "EXT-P1-B2 long dtSec converges swapped prior SSTs to equilibrium", maxLongDiff);

        // EXT-P1-B3: Closed interior contour in a windy wet basin has identically zero net barotropic volume flux.
        ocean::OceanState windy = ocClosed;
        std::vector<geometry::Vec3> winds(n);
        for (size_t i = 0; i < n; ++i) winds[i] = ocean::prevailingWind(g.centre[i], 7.292115e-5);
        ocean::solveOcean(makeOceanInput(g, elevClosed, windy, uniformPrecip), winds);
        std::vector<uint8_t> closedLasso(n, 2);
        for (size_t i = 0; i < n; ++i) if (g.centre[i].y > 0.85) closedLasso[i] = 1;
        const auto lassoFlux = ocean::measureOceanTransect(g, windy, elevClosed, closedLasso);
        require(lassoFlux.wetEdges > 0 && std::abs(lassoFlux.volumeTransportM3S) < 1.0e-6,
                "EXT-P1-B3 closed interior contour inside a wet basin has zero net barotropic volume flux",
                double(lassoFlux.wetEdges), lassoFlux.volumeTransportM3S);

        // 1f-i: Explicit 0 kg/m³ closed basin NEVER steals salt from another basin (dtSec = 1 s and 0 s).
        ocean::OceanState zeroBasin = uneven;
        std::vector<float> zbElev(n, -100.0f);
        double zbNum = 0.0, zbDen = 0.0;
        for (size_t i = 0; i < n; ++i) {
            if (!zeroBasin.oceanWet[i]) { zbElev[i] = 100.0f; continue; }
            zbElev[i] = g.centre[i].y > 0.0 ? -100.0f : -900.0f;
            zeroBasin.oceanSalinity[i] = g.centre[i].y > 0.0 ? 50.0f : 0.0f;
            const double v = double(-zbElev[i]) * g.area[i];
            zbNum += v * double(zeroBasin.oceanSalinity[i]);
            zbDen += v;
        }
        zeroBasin.salinity = zbNum / zbDen;
        for (const double dtTest : {1.0, 0.0}) {
            ocean::OceanState zbRun = zeroBasin;
            auto zbIn = makeOceanInput(g, zbElev, zbRun, uniformPrecip);
            zbIn.dtSec = dtTest;
            ocean::solveOcean(zbIn, noWind);
            double freshGain = 0.0, totalAfter = 0.0;
            for (size_t i = 0; i < n; ++i) {
                if (!zbRun.oceanWet[i]) continue;
                const double sMass = double(-zbElev[i]) * g.area[i] * double(zbRun.oceanSalinity[i]);
                totalAfter += sMass;
                if (g.centre[i].y < 0.0) freshGain += sMass;
            }
            require(freshGain == 0.0 && std::abs(totalAfter - zbNum) <= 1.0e-6 * zbNum,
                    "Closed zero-salinity basin gains zero salt and global salt mass is preserved",
                    freshGain, totalAfter / zbNum);
        }

        // 1f-ii: 1-second reopened narrow strait does NOT instantaneously equilibrate far-field salinities.
        ocean::OceanState strait1s = uneven;
        std::vector<float> straitElev(n, -60.0f);
        double straitSaltPre = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const auto u = g.centre[i];
            if (std::abs(u.y) < 0.20) {
                if (u.x > 0.85 && std::abs(u.z) < 0.05) {
                    strait1s.oceanWet[i] = 1; straitElev[i] = -60.0f; strait1s.oceanSalinity[i] = 35.0f;
                } else {
                    strait1s.oceanWet[i] = 0; straitElev[i] = 100.0f; strait1s.oceanSalinity[i] = 0.0f;
                }
            } else {
                strait1s.oceanWet[i] = 1; straitElev[i] = -60.0f;
                strait1s.oceanSalinity[i] = u.y > 0.0 ? 50.0f : 20.0f;
            }
            if (strait1s.oceanWet[i]) straitSaltPre += double(-straitElev[i]) * g.area[i] * double(strait1s.oceanSalinity[i]);
        }
        strait1s.salinity = 35.0;
        auto straitIn = makeOceanInput(g, straitElev, strait1s, uniformPrecip);
        straitIn.dtSec = 1.0;
        ocean::solveOcean(straitIn, noWind);
        double ffPosS = 0.0, ffPosV = 0.0, ffNegS = 0.0, ffNegV = 0.0, straitSaltPost = 0.0;
        for (size_t i = 0; i < n; ++i) {
            if (!strait1s.oceanWet[i]) continue;
            const double v = double(-straitElev[i]) * g.area[i];
            straitSaltPost += v * double(strait1s.oceanSalinity[i]);
            if (std::abs(g.centre[i].y) <= 0.60) continue;
            if (g.centre[i].y > 0.0) { ffPosS += v * double(strait1s.oceanSalinity[i]); ffPosV += v; }
            else { ffNegS += v * double(strait1s.oceanSalinity[i]); ffNegV += v; }
        }
        const double ffNorth = ffPosS / ffPosV, ffSouth = ffNegS / ffNegV;
        require(strait1s.diagnostics.basinCount == 1 && std::abs(ffNorth - 50.0) < 0.01 && std::abs(ffSouth - 20.0) < 0.01
                    && std::abs(straitSaltPost - straitSaltPre) <= 1.0e-5 * straitSaltPre,
                "1-second reopened narrow strait preserves far-field 50/20 salinities and conserves salt",
                ffNorth, ffSouth);

        // 1f-iii: Production weather::finalizeClimate wires finite dtSec -> solveOcean while keeping dtSec==0 idempotent.
        auto prodA = planet::evolvePlanet(11, 0.0, grid::PlanetaryGridSpec{3, 3, 3});
        const size_t pn = size_t(prodA.grid->cells);
        prodA.ocean.surfaceWater = 1.4e18; prodA.ocean.seaLevel = 0.0; prodA.ocean.salinity = 35.0;
        prodA.climate.surfaceKelvin = 292.0; prodA.state.boilingKelvin = 373.15;
        prodA.state.surfacePressurePa = 101325.0; prodA.state.co2Bar = 0.1;
        prodA.topography.elevation.assign(pn, -25.0f);
        prodA.ocean.oceanWet.assign(pn, 1);
        prodA.ocean.marinePoolLevel.assign(pn, ocean::DryWaterLevel);
        prodA.hydrology.freshwaterLevel.assign(pn, ocean::DryWaterLevel);
        prodA.crust.magmaShare.assign(pn, 0.0f);
        prodA.climate.precipitation.assign(pn, 1.0f);
        auto prodB = prodA;
        prodA.ocean.seaSurfaceTemp.assign(pn, 300.0f);
        prodB.ocean.seaSurfaceTemp.assign(pn, 280.0f);
        auto prodA0 = prodA, prodB0 = prodB;
        {
            auto cxA = planet::planetClimateContext(prodA);
            auto cxB = planet::planetClimateContext(prodB);
            weather::finalizeClimate(cxA, nullptr, nullptr, 30.0 * 86400.0);
            weather::finalizeClimate(cxB, nullptr, nullptr, 30.0 * 86400.0);
        }
        double prodMeanA = 0.0, prodMeanB = 0.0;
        for (size_t i = 0; i < pn; ++i) {
            prodMeanA += double(prodA.ocean.seaSurfaceTemp[i]);
            prodMeanB += double(prodB.ocean.seaSurfaceTemp[i]);
        }
        prodMeanA /= double(pn); prodMeanB /= double(pn);
        require(prodA.ocean.seaSurfaceTemp != prodB.ocean.seaSurfaceTemp && (prodMeanA - prodMeanB) > 5.0
                    && prodA.climate.temperature != prodB.climate.temperature,
                "Production finalizeClimate with finite dtSec preserves distinct 300K vs 280K SST history",
                prodMeanA, prodMeanB);
        {
            auto cxA0 = planet::planetClimateContext(prodA0);
            auto cxB0 = planet::planetClimateContext(prodB0);
            weather::finalizeClimate(cxA0);
            weather::finalizeClimate(cxB0);
        }
        require(prodA0.ocean.seaSurfaceTemp == prodB0.ocean.seaSurfaceTemp,
                "Production finalizeClimate with dtSec==0 remains steady-state idempotent for publishSurface");

        // 1f-iv: Basin A evaporative drawdown (100 m -> 50 m) conserves 100% of A's salt mass
        // (doubling A's concentration) while isolated Basin B gains 0% in both dtSec=1 s and dtSec=0 s.
        {
            std::vector<float> ddElev(n, -100.0f);
            ocean::OceanState ddBase{};
            ddBase.seaLevel = 0.0; ddBase.surfaceWater = 1.0e18;
            ddBase.oceanWet.assign(n, 1); ddBase.marinePoolLevel.assign(n, ocean::DryWaterLevel);
            ddBase.oceanSalinity.assign(n, 0.0f); ddBase.seaSurfaceTemp.assign(n, 288.0f);
            double initVolA = 0.0, initVolB = 0.0, initSaltA = 0.0, initSaltB = 0.0;
            for (size_t i = 0; i < n; ++i) {
                if (std::abs(g.centre[i].y) < 0.20) { ddBase.oceanWet[i] = 0; ddElev[i] = 100.0f; continue; }
                ddElev[i] = -100.0f;
                const float s0 = g.centre[i].y > 0.0 ? 50.0f : 20.0f;
                ddBase.oceanSalinity[i] = s0;
                const double v = 100.0 * g.area[i];
                if (g.centre[i].y > 0.0) { initVolA += v; initSaltA += v * double(s0); }
                else { initVolB += v; initSaltB += v * double(s0); }
            }
            ddBase.salinity = (initSaltA + initSaltB) / (initVolA + initVolB);
            // Initial solve at 100 m / 100 m populates authoritative per-cell saltMassKg.
            auto initIn = makeOceanInput(g, ddElev, ddBase, uniformPrecip);
            initIn.dtSec = 1.0;
            ocean::solveOcean(initIn, noWind);
            double preSaltA = 0.0, preSaltB = 0.0, newWetVol = 0.0;
            for (size_t i = 0; i < n; ++i) {
                if (!ddBase.oceanWet[i]) continue;
                if (g.centre[i].y > 0.0) { preSaltA += ddBase.saltMassKg[i]; ddElev[i] = -50.0f; }
                else { preSaltB += ddBase.saltMassKg[i]; ddElev[i] = -100.0f; }
                newWetVol += double(-ddElev[i]) * g.area[i];
            }
            for (const double dtTest : {1.0, 0.0}) {
                ocean::OceanState ddAfter = ddBase;
                ddAfter.salinity = (preSaltA + preSaltB) / newWetVol;
                auto ddIn = makeOceanInput(g, ddElev, ddAfter, uniformPrecip);
                ddIn.dtSec = dtTest;
                ocean::solveOcean(ddIn, noWind);
                double postA = 0.0, postB = 0.0, volA = 0.0, volB = 0.0;
                for (size_t i = 0; i < n; ++i) {
                    if (!ddAfter.oceanWet[i]) continue;
                    const double v = double(-ddElev[i]) * g.area[i];
                    if (g.centre[i].y > 0.0) { postA += v * double(ddAfter.oceanSalinity[i]); volA += v; }
                    else { postB += v * double(ddAfter.oceanSalinity[i]); volB += v; }
                }
                const double fracA = postA / preSaltA, fracB = postB / preSaltB;
                const double concA = postA / volA, concB = postB / volB;
                require(std::abs(fracA - 1.0) < 1.0e-5 && std::abs(fracB - 1.0) < 1.0e-5
                            && std::abs(concA - 100.0) < 0.05 && std::abs(concB - 20.0) < 0.05,
                        "Basin A 100m->50m drawdown retains 100% salt (doubles conc to 100) while isolated B gains 0%",
                        fracA, fracB);
            }

            // 1f-iv-b: Basin A complete desiccation + re-flooding AND 100 m -> 1 m halite-saturation
            // drawdown conserve 100% of total saltMassKg (dissolved <= 350 kg/m^3 + crystallized evaporite).
            const auto sumSaltKg = [](const ocean::OceanState& st) {
                double s = 0.0;
                for (double v : st.saltMassKg) s += v;
                return s;
            };
            {
                ocean::OceanState toDry = ddBase;
                std::vector<float> dryElev(n, -100.0f);
                for (size_t i = 0; i < n; ++i) {
                    if (!toDry.oceanWet[i]) { dryElev[i] = 100.0f; continue; }
                    if (g.centre[i].y > 0.0) { toDry.oceanWet[i] = 0; dryElev[i] = 10.0f; }
                }
                toDry.salinity = (preSaltA + preSaltB) / (preSaltB / 20.0);
                auto dryIn = makeOceanInput(g, dryElev, toDry, uniformPrecip);
                dryIn.dtSec = 1.0;
                ocean::solveOcean(dryIn, noWind);
                const double dryRatio = sumSaltKg(toDry) / (preSaltA + preSaltB);
                require(std::abs(dryRatio - 1.0) < 1.0e-12,
                        "Basin A complete desiccation preserves 100% of total saltMassKg as dormant evaporite",
                        dryRatio, sumSaltKg(toDry));

                // 1f-iv-c: Same desiccation at dt == 0 NEVER double-counts dry salt (wet=20, dry=50, total=70, NEVER 120),
                // AND geological salt increment via ledgerSaltKg enters wet basins cleanly on both dt > 0 and dt == 0.
                for (const double dtMode : {0.0, 1.0}) {
                    ocean::OceanState dryZero = ddBase;
                    for (size_t i = 0; i < n; ++i)
                        if (dryZero.oceanWet[i] && g.centre[i].y > 0.0) dryZero.oceanWet[i] = 0;
                    dryZero.salinity = (preSaltA + preSaltB) / (preSaltB / 20.0);
                    auto dryZeroIn = makeOceanInput(g, dryElev, dryZero, uniformPrecip);
                    dryZeroIn.dtSec = dtMode;
                    dryZeroIn.ledgerSaltKg = preSaltA + preSaltB;
                    ocean::solveOcean(dryZeroIn, noWind);
                    double wetB = 0.0, dryA = 0.0;
                    for (size_t i = 0; i < n; ++i) {
                        if (g.centre[i].y > 0.0) dryA += dryZero.saltMassKg[i];
                        else if (dryZero.oceanWet[i]) wetB += dryZero.saltMassKg[i];
                    }
                    require(std::abs(wetB / preSaltB - 1.0) < 1.0e-10
                                && std::abs(dryA / preSaltA - 1.0) < 1.0e-12
                                && std::abs(sumSaltKg(dryZero) / (preSaltA + preSaltB) - 1.0) < 1.0e-10,
                            "Desiccation at dt=0 and dt=1 never double-counts dry evaporite into wet basin",
                            wetB / preSaltB, sumSaltKg(dryZero) / (preSaltA + preSaltB));

                    // Also check scalar-only dt == 0 path (ledgerSaltKg < 0) never double-counts dry salt.
                    if (dtMode == 0.0) {
                        ocean::OceanState dryScalar = ddBase;
                        for (size_t i = 0; i < n; ++i)
                            if (dryScalar.oceanWet[i] && g.centre[i].y > 0.0) dryScalar.oceanWet[i] = 0;
                        dryScalar.salinity = (preSaltA + preSaltB) / (preSaltB / 20.0);
                        auto dryScalarIn = makeOceanInput(g, dryElev, dryScalar, uniformPrecip);
                        dryScalarIn.dtSec = 0.0;
                        ocean::solveOcean(dryScalarIn, noWind);
                        require(std::abs(sumSaltKg(dryScalar) / (preSaltA + preSaltB) - 1.0) < 1.0e-10,
                                "Scalar-only dt=0 desiccation never double-counts dry evaporite (total=70, never 120)",
                                sumSaltKg(dryScalar) / (preSaltA + preSaltB));
                    }

                    // Geological salt source (+15% of total salt in ledgerSaltKg) enters wet basins cleanly on dt > 0 & dt == 0.
                    ocean::OceanState geoAdd = ddBase;
                    const double addedSalt = 0.15 * (preSaltA + preSaltB);
                    const double targetLedger = preSaltA + preSaltB + addedSalt;
                    geoAdd.salinity = targetLedger / (preSaltA / 50.0 + preSaltB / 20.0);
                    std::vector<float> wetElev(n, 100.0f);
                    for (size_t i = 0; i < n; ++i) if (geoAdd.oceanWet[i]) wetElev[i] = -100.0f;
                    auto geoIn = makeOceanInput(g, wetElev, geoAdd, uniformPrecip);
                    geoIn.dtSec = dtMode;
                    geoIn.ledgerSaltKg = targetLedger;
                    ocean::solveOcean(geoIn, noWind);
                    require(std::abs(sumSaltKg(geoAdd) / targetLedger - 1.0) < 1.0e-10,
                            "Geological salt source in ledgerSaltKg enters wet basins on both dt>0 and dt==0",
                            sumSaltKg(geoAdd) / targetLedger, dtMode);
                }

                // Re-flood Basin A to 100 m -> 100% of its original salt re-dissolves!
                for (size_t i = 0; i < n; ++i) {
                    if (ddBase.oceanWet[i] && g.centre[i].y > 0.0) { toDry.oceanWet[i] = 1; dryElev[i] = -100.0f; }
                }
                toDry.salinity = 35.0;
                auto refloodIn = makeOceanInput(g, dryElev, toDry, uniformPrecip);
                refloodIn.dtSec = 1.0;
                ocean::solveOcean(refloodIn, noWind);
                double regainedA = 0.0, dissA = 0.0;
                for (size_t i = 0; i < n; ++i) {
                    if (ddBase.oceanWet[i] && g.centre[i].y > 0.0) {
                        regainedA += toDry.saltMassKg[i];
                        dissA += 100.0 * g.area[i] * double(toDry.oceanSalinity[i]);
                    }
                }
                require(std::abs(regainedA / preSaltA - 1.0) < 1.0e-12
                            && std::abs(dissA / preSaltA - 1.0) < 1.0e-5,
                        "Re-flooding desiccated Basin A re-dissolves 100% of its dormant evaporite salt",
                        regainedA / preSaltA, dissA / preSaltA);

                // Halite saturation drawdown: 100 m -> 1 m keeps dissolved oceanSalinity <= 350 kg/m^3
                // while conserving 100% of excess crystallized salt in saltMassKg, and re-dissolves on re-flood.
                ocean::OceanState brine = ddBase;
                std::vector<float> brineElev(n, 100.0f);
                double brineVol = 0.0;
                for (size_t i = 0; i < n; ++i) {
                    if (!brine.oceanWet[i]) continue;
                    brineElev[i] = g.centre[i].y > 0.0 ? -1.0f : -100.0f;
                    brineVol += double(-brineElev[i]) * g.area[i];
                }
                brine.salinity = (preSaltA + preSaltB) / brineVol;
                auto brineIn = makeOceanInput(g, brineElev, brine, uniformPrecip);
                brineIn.dtSec = 1.0;
                ocean::solveOcean(brineIn, noWind);
                double brineA = 0.0;
                float maxDiss = 0.0f;
                for (size_t i = 0; i < n; ++i) {
                    if (brine.oceanWet[i]) maxDiss = std::max(maxDiss, brine.oceanSalinity[i]);
                    if (g.centre[i].y > 0.0) brineA += brine.saltMassKg[i];
                }
                require(maxDiss <= 350.0f && std::abs(brineA / preSaltA - 1.0) < 1.0e-12
                            && std::abs(sumSaltKg(brine) / (preSaltA + preSaltB) - 1.0) < 1.0e-12,
                        "Saturated 1 m basin caps dissolved salinity <= 350 kg/m^3 while conserving 100% total saltMassKg",
                        brineA / preSaltA, double(maxDiss));

                // Re-flood saturated 1 m basin back to 100 m -> 100% of crystallized salt re-dissolves!
                for (size_t i = 0; i < n; ++i) if (brine.oceanWet[i]) brineElev[i] = -100.0f;
                auto unbrineIn = makeOceanInput(g, brineElev, brine, uniformPrecip);
                unbrineIn.dtSec = 1.0;
                ocean::solveOcean(unbrineIn, noWind);
                double unbrineDissA = 0.0;
                for (size_t i = 0; i < n; ++i)
                    if (brine.oceanWet[i] && g.centre[i].y > 0.0)
                        unbrineDissA += 100.0 * g.area[i] * double(brine.oceanSalinity[i]);
                require(std::abs(unbrineDissA / preSaltA - 1.0) < 1.0e-5,
                        "Re-flooding saturated 1 m basin to 100 m re-dissolves 100% of crystallized evaporite",
                        unbrineDissA / preSaltA);
            }
        }

        // 1f-v: Shallow-water mixed-layer thermal capacity scales with min(60 m, depth):
        // 10 m water heats ~6x faster than 60 m water under identical 928 W/m^2 forcing over 3600 s.
        {
            const size_t k = size_t(std::max_element(g.centre.begin(), g.centre.end(),
                [](auto a, auto b) { return a.x < b.x; }) - g.centre.begin());
            auto forcingAtDepth = [&](float depthM, float magma) {
                ocean::OceanState hot{};
                hot.seaLevel = 0.0; hot.surfaceWater = 1.0e18; hot.salinity = 35.0;
                hot.oceanWet.assign(n, 0); hot.marinePoolLevel.assign(n, ocean::DryWaterLevel);
                hot.seaSurfaceTemp.assign(n, 0.0f); hot.oceanSalinity.assign(n, 0.0f);
                std::vector<float> z(n, 100.0f), m(n, 0.0f);
                hot.oceanWet[k] = 1; hot.oceanSalinity[k] = 35.0f; hot.seaSurfaceTemp[k] = 300.0f;
                z[k] = -depthM; m[k] = magma;
                auto in = makeOceanInput(g, z, hot, uniformPrecip);
                in.magmaShare = m; in.dtSec = 3600.0;
                ocean::solveOcean(in, noWind);
                return double(hot.seaSurfaceTemp[k]);
            };
            const double dT10 = forcingAtDepth(10.0f, 0.1f) - forcingAtDepth(10.0f, 0.0f);
            const double dT60 = forcingAtDepth(60.0f, 0.1f) - forcingAtDepth(60.0f, 0.0f);
            const double heatRatio = (dT10 * 10.0) / (dT60 * 60.0);
            require(dT60 > 0.01 && (dT10 / dT60) > 5.9 && (dT10 / dT60) < 6.05
                        && heatRatio > 0.99 && heatRatio < 1.01,
                    "10 m shallow water heats ~6x faster than 60 m water under identical 928 W/m^2 forcing",
                    dT10 / dT60, heatRatio);

            // 1f-vi: Conservative equal-and-opposite lateral heat flux between unequal depths (10 m + 60 m).
            const size_t ca = k;
            const size_t cb = size_t(g.neighbors[ca][1]);
            const double areaA = g.area[ca], areaB = g.area[cb];
            constexpr double dtPair = 20.0 * 86400.0;
            const auto runHeatPair = [&](bool perturb) {
                ocean::OceanState q{};
                q.seaLevel = 0.0; q.surfaceWater = 1.0e18; q.salinity = 35.0;
                q.oceanWet.assign(n, 0); q.marinePoolLevel.assign(n, ocean::DryWaterLevel);
                q.seaSurfaceTemp.assign(n, 0.0f); q.oceanSalinity.assign(n, 0.0f);
                std::vector<float> z(n, 100.0f);
                q.oceanWet[ca] = q.oceanWet[cb] = 1;
                q.oceanSalinity[ca] = q.oceanSalinity[cb] = 35.0f;
                z[ca] = -10.0f; z[cb] = -60.0f;
                q.seaSurfaceTemp[ca] = perturb ? 310.0f : 290.0f;
                q.seaSurfaceTemp[cb] = 290.0f;
                auto in = makeOceanInput(g, z, q, uniformPrecip);
                in.dtSec = dtPair;
                ocean::solveOcean(in, noWind);
                const auto& ws = ocean::oceanWorkspace();
                return std::array<double, 4>{ws.sst[ca], ws.sst[cb], double(q.seaSurfaceTemp[ca]), double(q.seaSurfaceTemp[cb])};
            };
            const auto h0 = runHeatPair(false), h1 = runHeatPair(true);
            const double priorHeat = areaA * 10.0 * 20.0;
            const double dTaD = h1[0] - h0[0], dTbD = h1[1] - h0[1];
            const double errDouble = std::abs(areaA * 10.0 * dTaD + areaB * 60.0 * dTbD
                + (areaA * dTaD + areaB * dTbD) * 60.0 * dtPair / (110.0 * 86400.0) - priorHeat) / priorHeat;
            const double dTaF = h1[2] - h0[2], dTbF = h1[3] - h0[3];
            const double errFloat = std::abs(areaA * 10.0 * dTaF + areaB * 60.0 * dTbF
                + (areaA * dTaF + areaB * dTbF) * 60.0 * dtPair / (110.0 * 86400.0) - priorHeat) / priorHeat;
            require(errDouble < 1.0e-12 && errFloat < 1.0e-5,
                    "Isolated 10 m + 60 m pair conserves total lateral heat exchange to <1e-12 (double) / <1e-5 (float)",
                    errDouble, errFloat);

            // 1f-vii: High-latitude active polar overturning strictly conserves total basin heat
            // across unequal mixed-layer depths (10 m + 60 m) with zero net heat creation/loss.
            {
                ocean::OceanState polar{};
                polar.seaLevel = 0.0; polar.surfaceWater = 1.0e18; polar.salinity = 35.0;
                polar.oceanWet.assign(n, 0); polar.marinePoolLevel.assign(n, ocean::DryWaterLevel);
                polar.seaSurfaceTemp.assign(n, 0.0f); polar.oceanSalinity.assign(n, 0.0f);
                std::vector<float> pz(n, 100.0f);
                std::vector<size_t> polarCells;
                for (size_t i = 0; i < n; ++i) {
                    if (g.centre[i].z <= 0.96) continue;
                    polar.oceanWet[i] = 1;
                    polarCells.push_back(i);
                }
                for (size_t idx = 0; idx < polarCells.size(); ++idx) {
                    const size_t ci = polarCells[idx];
                    const bool coldSide = g.centre[ci].z > 0.98;
                    pz[ci] = (idx % 2 == 0) ? -10.0f : -60.0f;
                    polar.oceanSalinity[ci] = coldSide ? 37.0f : 33.0f;
                    polar.seaSurfaceTemp[ci] = coldSide ? 282.0f : 302.0f;
                }
                std::vector<double> priorT(n, 0.0);
                for (size_t ci : polarCells) priorT[ci] = double(polar.seaSurfaceTemp[ci]);
                auto polarIn = makeOceanInput(g, pz, polar, uniformPrecip);
                polarIn.dtSec = dtPair;
                ocean::solveOcean(polarIn, noWind);
                const auto& ws = ocean::oceanWorkspace();
                double maxOverturn = 0.0, netRate = 0.0, rateScale = 0.0;
                for (size_t ci : polarCells) {
                    maxOverturn = std::max(maxOverturn, geometry::length(ws.overturnVel[ci]));
                    const double hMix = std::min(60.0, double(-pz[ci]));
                    const double vMix = g.area[ci] * hMix;
                    const double invTau = (60.0 / hMix) / (110.0 * 86400.0);
                    const double dTdt = (ws.sst[ci] - priorT[ci]) / dtPair;
                    const double relax = (ws.sst[ci] - ws.eqSst[ci]) * invTau;
                    netRate += vMix * (dTdt + relax);
                    rateScale += vMix * std::abs(dTdt);
                }
                const double polarHeatErr = rateScale > 0.0 ? (std::abs(netRate) / rateScale) : 1.0;
                require(maxOverturn > 1.0e-3 && polarHeatErr < 1.0e-11,
                        "High-latitude active polar overturning conserves total basin heat to <1e-11",
                        maxOverturn, polarHeatErr);
            }
        }
    }

    // 1d: 1-vs-4 worker bit-exactness on ocean solve.
    ocean::OceanState oc1 = ocOpen, oc4 = ocOpen;
    oc1.oceanSalinity.clear(); oc4.oceanSalinity.clear();
    core::Workers w4(4);
    ocean::solveOcean(makeOceanInput(g, elevOpen, oc1, uniformPrecip), {}, nullptr);
    ocean::solveOcean(makeOceanInput(g, elevOpen, oc4, uniformPrecip), {}, &w4);
    bool sameCurr = oc1.oceanCurrent.size() == oc4.oceanCurrent.size();
    for (size_t i = 0; sameCurr && i < oc1.oceanCurrent.size(); ++i)
        sameCurr = oc1.oceanCurrent[i].x == oc4.oceanCurrent[i].x && oc1.oceanCurrent[i].y == oc4.oceanCurrent[i].y
                   && oc1.oceanCurrent[i].z == oc4.oceanCurrent[i].z;
    require(sameCurr && oc1.seaSurfaceTemp == oc4.seaSurfaceTemp
                && oc1.oceanSalinity == oc4.oceanSalinity && oc1.oceanUpwelling == oc4.oceanUpwelling
                && oc1.seaIce == oc4.seaIce,
            "Gate A ocean BiCGSTAB + thermal/salt solve is 1-vs-4 worker bit-exact");
    std::cout << "  [Gate A] Ocean PASS (closed=" << meanA << "/" << meanB << " kg/m^3, islandQ="
              << (fluxIsland.volumeTransportM3S * 1e-6) << " Sv, iters=" << ocIsland.diagnostics.gyreIterations << ")\n";
}

// Probe 2 — Gate B: Directional orography (ridge vs flat plain + N-S vs E-W rotated ridges) & implicit diffusion.
void probe2GateBOrographyAndDiffusion() {
    // 2a: Subgrid ridge vs flat plain with IDENTICAL coarse mean elevation on SynopticGrid (L3) from TectonicGrid (L5).
    const auto finePtr = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(5));
    const auto coarsePtr = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(3));
    const auto planPtr = grid::cachedRemapPlan(finePtr, coarsePtr);
    const auto& plan = *planPtr;
    const auto& fg = *finePtr;
    const auto& cg = *coarsePtr;
    const size_t nf = size_t(fg.cells), nc = size_t(cg.cells);

    auto buildFineContinent = [&](bool withSubgridRidges) {
        std::vector<float> hFine(nf, -2000.0f);
        for (size_t i = 0; i < nf; ++i) {
            const auto u = fg.centre[i];
            const bool onLand = u.x > 0.25 && std::abs(u.y) < 0.65 && u.z > 0.40 && u.z < 0.85;
            if (!onLand) continue;
            hFine[i] = 1000.0f;
            if (withSubgridRidges) {
                const double lon = std::atan2(u.y, u.x);
                // High-frequency N-S ridges oscillating strictly inside each coarse cell footprint.
                hFine[i] = float(1000.0 + 1800.0 * std::sin(lon * 28.0));
            }
        }
        // Project fine ridge heights so every coarse cell's area-weighted mean equals flatCoarse identically.
        if (withSubgridRidges) {
            std::vector<double> flatD(nf), flatCoarse(nc), meanFine(nf), meanCoarse(nc);
            for (size_t i = 0; i < nf; ++i) {
                const auto u = fg.centre[i];
                const bool onLand = u.x > 0.25 && std::abs(u.y) < 0.65 && u.z > 0.40 && u.z < 0.85;
                flatD[i] = onLand ? 1000.0 : -2000.0;
                meanFine[i] = double(hFine[i]);
            }
            grid::remapAreaDensityRaw(plan.srcToDst, flatD, flatCoarse);
            for (int iter = 0; iter < 8; ++iter) {
                grid::remapAreaDensityRaw(plan.srcToDst, meanFine, meanCoarse);
                std::vector<double> corr(nf, 0.0);
                for (size_t c = 0; c < nc; ++c) {
                    const double delta = flatCoarse[c] - meanCoarse[c];
                    for (int32_t k = plan.srcToDst.rowOffsets[c]; k < plan.srcToDst.rowOffsets[c + 1]; ++k) {
                        const size_t f = size_t(plan.srcToDst.srcCols[size_t(k)]);
                        corr[f] += (plan.srcToDst.overlapAreaM2[size_t(k)] / plan.srcToDst.srcAreaM2[f]) * delta;
                    }
                }
                for (size_t f = 0; f < nf; ++f) meanFine[f] += corr[f];
            }
            for (size_t f = 0; f < nf; ++f) hFine[f] = float(meanFine[f]);
        }
        return hFine;
    };

    const auto hFineFlat = buildFineContinent(false);
    const auto hFineRidge = buildFineContinent(true);
    std::vector<double> dFlat(nf), dRidge(nf), cFlat(nc), cRidge(nc);
    for (size_t i = 0; i < nf; ++i) { dFlat[i] = hFineFlat[i]; dRidge[i] = hFineRidge[i]; }
    grid::remapAreaDensityRaw(plan.srcToDst, dFlat, cFlat);
    grid::remapAreaDensityRaw(plan.srcToDst, dRidge, cRidge);
    double maxCoarseDiff = 0.0;
    for (size_t i = 0; i < nc; ++i) maxCoarseDiff = std::max(maxCoarseDiff, std::abs(cFlat[i] - cRidge[i]));
    require(maxCoarseDiff < 25.0, "Gate B subgrid ridge and flat plain share nearly identical coarse mean elevation", maxCoarseDiff);

    const auto oroFlat = weather::buildDirectionalOrography(fg, hFineFlat, cg, &plan.srcToDst);
    const auto oroRidge = weather::buildDirectionalOrography(fg, hFineRidge, cg, &plan.srcToDst);

    auto runClimateOnCoarse = [&](const std::vector<double>& cElev, const std::vector<weather::DirectionalOrographyCell>& oro) {
        planet::Planet p = planet::evolvePlanet(7, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
        p.mantle.omega = 7.292115e-5;
        p.state.co2Bar = 4.0e-4; p.state.oxygenBar = 0.21;
        p.ocean.surfaceWater = 1.0e18; p.ocean.seaLevel = 0.0; p.ocean.salinity = 35.0;
        p.climate.surfaceKelvin = 288.0; p.state.boilingKelvin = 373.15; p.state.surfacePressurePa = 101325.0;
        p.topography.elevation.resize(nc);
        p.ocean.oceanWet.assign(nc, 0);
        p.ocean.marinePoolLevel.assign(nc, ocean::DryWaterLevel);
        p.hydrology.freshwaterLevel.assign(nc, float(ocean::DryWaterLevel));
        for (size_t i = 0; i < nc; ++i) {
            p.topography.elevation[i] = float(cElev[i]);
            p.ocean.oceanWet[i] = cElev[i] < 0.0 ? 1 : 0;
        }
        auto ctx = planet::planetClimateContext(p);
        ctx.orography = oro;
        weather::updateMeanRain(ctx);
        return p.climate.precipitation;
    };
    const auto rainFlat = runClimateOnCoarse(cFlat, oroFlat);
    const auto rainRidge = runClimateOnCoarse(cFlat, oroRidge);
    double maxRainDiff = 0.0, maxSubRelief = 0.0;
    for (size_t i = 0; i < nc; ++i) {
        if (cFlat[i] > 500.0) {
            maxRainDiff = std::max(maxRainDiff, std::abs(double(rainRidge[i]) - double(rainFlat[i])));
            maxSubRelief = std::max(maxSubRelief, double(oroRidge[i].subgridReliefM));
        }
    }
    require(maxSubRelief > 400.0 && maxRainDiff > 0.08,
            "Gate B subgrid ridge alters precipitation vs identical-mean flat plain", maxSubRelief, maxRainDiff);

    // 2b: Two orthogonally rotated ridges (N-S vs E-W) with identical elevation histogram under mid-lat westerlies.
    const grid::IcoGrid g4 = grid::makeIcoGrid(4);
    const size_t n4 = size_t(g4.cells);
    auto runRotatedRidge = [&](bool northSouth) {
        planet::Planet p = planet::evolvePlanet(9, 0.0, grid::PlanetaryGridSpec::fromLevels(4, 4, 6));
        p.mantle.omega = 7.292115e-5; // modern 24h rotation -> westerly belt at 43°N
        p.state.co2Bar = 4.0e-4; p.state.oxygenBar = 0.21;
        p.ocean.surfaceWater = 1.0e18; p.ocean.seaLevel = 0.0; p.ocean.salinity = 35.0;
        p.climate.surfaceKelvin = 288.0; p.state.boilingKelvin = 373.15; p.state.surfacePressurePa = 101325.0;
        p.topography.elevation.assign(n4, -2000.0f);
        p.ocean.oceanWet.assign(n4, 1);
        p.ocean.marinePoolLevel.assign(n4, ocean::DryWaterLevel);
        p.hydrology.freshwaterLevel.assign(n4, float(ocean::DryWaterLevel));
        const geometry::Vec3 center = normalized(geometry::Vec3{std::cos(0.75), 0.0, std::sin(0.75)}); // 43°N westerlies
        const auto fr = geometry::geographicFrame(center);
        const geometry::Vec3 east = fr.first, north = fr.second;
        for (size_t i = 0; i < n4; ++i) {
            if (dot(g4.centre[i], center) < 0.5) continue;
            const geometry::Vec3 d = g4.centre[i] - center;
            const double xE = dot(d, east), yN = dot(d, north);
            if (xE > -0.22 && xE < 0.32 && std::abs(yN) < 0.30) {
                p.ocean.oceanWet[i] = 0;
                const double across = northSouth ? xE : yN;
                const double along = northSouth ? yN : xE;
                const double ridge = (std::abs(along) < 0.24) ? 3500.0 * std::exp(-(across * across) / (0.05 * 0.05)) : 0.0;
                p.topography.elevation[i] = float(200.0 + ridge);
            }
        }
        const auto oro = weather::buildDirectionalOrography(g4, p.topography.elevation, g4);
        auto ctx = planet::planetClimateContext(p);
        ctx.orography = oro;
        weather::updateMeanRain(ctx);
        double leeSum = 0.0, leeArea = 0.0, windwardSum = 0.0, windwardArea = 0.0, crestBlockSum = 0.0, crestN = 0.0;
        for (size_t i = 0; i < n4; ++i) {
            if (dot(g4.centre[i], center) < 0.5) continue;
            const geometry::Vec3 d = g4.centre[i] - center;
            const double xE = dot(d, east), yN = dot(d, north);
            if (xE > 0.08 && xE < 0.24 && std::abs(yN) < 0.20 && !p.ocean.oceanWet[i] && p.topography.elevation[i] < 600.0f) {
                leeSum += g4.area[i] * double(p.climate.precipitation[i]);
                leeArea += g4.area[i];
            }
            if (xE > -0.16 && xE <= 0.0 && std::abs(yN) < 0.20 && !p.ocean.oceanWet[i]) {
                windwardSum += g4.area[i] * double(p.climate.precipitation[i]);
                windwardArea += g4.area[i];
            }
            if (p.topography.elevation[i] > 2000.0f) {
                crestBlockSum += weather::directionalRidgeBlocking(oro[i], east);
                crestN += 1.0;
            }
        }
        return std::array<double, 3>{
            leeArea > 0.0 ? leeSum / leeArea : 0.0,
            windwardArea > 0.0 ? windwardSum / windwardArea : 0.0,
            crestN > 0.0 ? crestBlockSum / crestN : 1.0,
        };
    };
    const auto ns = runRotatedRidge(true);
    const auto ew = runRotatedRidge(false);
    const double asymNS = ns[1] / std::max(1e-9, ns[0]);
    const double asymEW = ew[1] / std::max(1e-9, ew[0]);
    require(ns[2] > ew[2] + 0.35 && asymNS > asymEW * 1.15 && ns[0] < ew[0] * 0.90,
            "Gate B N-S ridge blocks zonal wind & produces stronger windward/leeward rain-shadow contrast than rotated E-W ridge",
            asymNS, asymEW);

    // 2c: Implicit moisture diffusion mass conservation, positivity, no CFL cap & 1v4 bit-exactness.
    std::vector<float> m1(nf, 0.0f);
    m1[0] = 100.0f;
    const double massBefore = 100.0 * fg.area[0];
    std::vector<float> m4 = m1;
    const double hugeTau = 2.0e11; // m^2 (~630 km sigma, >> explicit CFL on L5)
    core::Workers w4(4);
    weather::diffuseMoistureImplicit(fg, m1, hugeTau, nullptr);
    weather::diffuseMoistureImplicit(fg, m4, hugeTau, &w4);
    double massAfter = 0.0, minV = 1e9, maxV = 0.0;
    for (size_t i = 0; i < nf; ++i) {
        massAfter += double(m1[i]) * fg.area[i];
        minV = std::min(minV, double(m1[i]));
        maxV = std::max(maxV, double(m1[i]));
    }
    require(m1 == m4 && minV >= 0.0 && maxV < 50.0 && std::abs(massAfter - massBefore) / massBefore < 1.0e-5,
            "Gate B implicit moisture diffusion conserves mass, obeys max principle & is 1v4 bit-exact",
            std::abs(massAfter - massBefore) / massBefore, maxV);
    std::cout << "  [Gate B] Orography+ImplicitDiffusion PASS (subRelief=" << maxSubRelief << " m, NS/EW block="
              << ns[2] << "/" << ew[2] << ", windward/lee asym=" << asymNS << " vs " << asymEW << ")\n";
}

// Probe 3 — Spatial reactive basalt/Ca memory, warm vs cold kinetics, commit-only debit, checkpoint v28.
void probe3SpatialBasaltWeathering() {
    auto makeOceanBasaltWorld = [&](bool warmStockOnly) {
        planet::Planet p = planet::evolvePlanet(11, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
        const size_t n = size_t(p.grid->cells);
        p.ocean.surfaceWater = 1.4e18; p.ocean.seaLevel = 0.0; p.ocean.salinity = 35.0;
        p.climate.surfaceKelvin = 292.0; p.state.boilingKelvin = 373.15; p.state.surfacePressurePa = 101325.0;
        p.state.co2Bar = 0.1; p.state.ridgeMagmaKm3Yr = 0.0; p.state.lithosphereM = 40'000.0;
        p.lid.solidLid.assign(n, 40'000.0f);
        p.topography.elevation.assign(n, -25.0f); // shallow shelves so bottom T tracks surface T strongly
        p.ocean.oceanWet.assign(n, 1);
        p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.freshwaterLevel.assign(n, float(ocean::DryWaterLevel));
        p.crust.magmaShare.assign(n, 0.0f);
        p.crust.felsic.assign(n, 0.0);
        p.crust.sediment.assign(n, 0.0);
        p.crust.basaltSediment.assign(n, 0.0);
        p.climate.temperature.resize(n);
        p.climate.precipitation.assign(n, 1.0f);
        p.carbon.reactiveSeafloorCaCellMol.assign(n, 0.0);
        std::vector<size_t> targetCells;
        for (size_t i = 0; i < n; ++i) {
            p.crust.basalt[i] = 7000.0 * p.grid->area[i];
            const bool eqWarm = std::abs(p.grid->centre[i].z) < 0.35;
            p.climate.temperature[i] = eqWarm ? 315.0f : 275.0f;
            if (warmStockOnly == eqWarm) targetCells.push_back(i);
        }
        const double totalStock = 5.0e18;
        for (size_t idx : targetCells) p.carbon.reactiveSeafloorCaCellMol[idx] = totalStock / double(targetCells.size());
        p.carbon.reactiveSeafloorCaMol = totalStock;
        p.carbon.silicateCalciumMol = 1.0e23;
        p.carbon.calciumInventoryMol = 1.0e23;
        p.carbon.dissolvedCalciumMol = 0.0;
        p.carbon.carbonateMol = 0.0;
        p.carbon.mantleMol = 1.0e22;
        p.carbon.inventoryMol = carbon::atmosphericCarbonMol(planet::planetCarbonView(p)) + p.carbon.mantleMol;
        return p;
    };

    planet::Planet pWarm = makeOceanBasaltWorld(true);
    planet::Planet pCold = makeOceanBasaltWorld(false);
    const auto cacheWarm = carbon::prepareCarbonWeathering(planet::planetCarbonView(pWarm));
    const auto cacheCold = carbon::prepareCarbonWeathering(planet::planetCarbonView(pCold));
    const auto stepWarm = carbon::stepCarbonWeathering(cacheWarm, pWarm.carbon.reactiveSeafloorCaMol, 10'000.0, 7.2, 5.0e5);
    const auto stepCold = carbon::stepCarbonWeathering(cacheCold, pCold.carbon.reactiveSeafloorCaMol, 10'000.0, 7.2, 5.0e5);
    require(stepWarm.marineMol > 3.0 * stepCold.marineMol,
            "Spatial basalt weathering separates warm-only vs cold-only reactive stocks (>3x Arrhenius contrast)",
            stepWarm.marineMol, stepCold.marineMol);

    // Commit-only debit + exact conservation + spatial depletion tracking.
    auto ctxWarm = planet::planetCarbonContext(pWarm);
    carbon::stepCarbon(ctxWarm, 2.0e6, nullptr);
    double cellSum = 0.0;
    for (double v : pWarm.carbon.reactiveSeafloorCaCellMol) cellSum += v;
    require(carbon::carbonBudgetError(planet::planetCarbonView(pWarm)) < 1.0e-12
                && carbon::calciumBudgetError(planet::planetCarbonView(pWarm)) < 1.0e-12,
            "Spatial stepCarbon conserves C and Ca to <1e-12");
    require(std::abs(cellSum - pWarm.carbon.reactiveSeafloorCaMol) <= 1.0e-12 * std::max(1.0, cellSum),
            "Sum of per-cell reactive basalt stock matches scalar reactiveSeafloorCaMol identically",
            cellSum, pWarm.carbon.reactiveSeafloorCaMol);

    // Live SlabCarbonLedger subduction recycling scales per-cell reactive seafloor Ca even for tiny sinkFrac <= 1e-6.
    const double preSubScalar = pWarm.carbon.reactiveSeafloorCaMol;
    tectonics::SlabCarbonLedger subLedger{
        &pWarm.carbon.carbonateMol, &pWarm.carbon.slabMol, &pWarm.carbon.mantleMol,
        &pWarm.carbon.reactiveSeafloorCaMol, &pWarm.carbon.silicateCalciumMol,
        &pWarm.state.co2Bar, pWarm.state.oxygenBar, 0.0,
        &pWarm.state.surfacePressurePa, &pWarm.state.boilingKelvin,
        nullptr, &pWarm.carbon.reactiveSeafloorCaCellMol,
    };
    carbon::applySubductionCarbon(subLedger, {.sinkingFraction = 1.0e-7, .drainedFraction = 0.0});
    double postSubCellSum = 0.0;
    for (double v : pWarm.carbon.reactiveSeafloorCaCellMol) postSubCellSum += v;
    require(std::abs(postSubCellSum - pWarm.carbon.reactiveSeafloorCaMol) <= 1.0e-12 * preSubScalar
                && std::abs(postSubCellSum - preSubScalar * (1.0 - 1.0e-7)) <= 1.0e-12 * preSubScalar,
            "applySubductionCarbon scales reactiveSeafloorCaCellMol in lockstep with reactiveSeafloorCaMol",
            postSubCellSum, pWarm.carbon.reactiveSeafloorCaMol);

    // Local subduction debit: applySubductionCarbon(ledger, step, localSubductedFraction) & stepSlabCarbon
    // debit each subducting cell strictly by its own local subducted fraction in [0, 1], independent of
    // remote cells' stock or global carbonate sinking fraction.
    {
        planet::Planet pSub = makeOceanBasaltWorld(true);
        const size_t n = size_t(pSub.grid->cells);
        pSub.carbon.reactiveSeafloorCaCellMol.assign(n, 0.0);
        pSub.carbon.reactiveSeafloorCaCellMol[0] = 4.0e15;
        pSub.carbon.reactiveSeafloorCaCellMol[1] = 6.0e15;
        pSub.carbon.reactiveSeafloorCaMol = 1.0e16;
        std::vector<double> localFracs(n, 0.0);
        localFracs[0] = 0.05; // 5% of cell 0 basalt subducted; cell 1 passive
        tectonics::SlabCarbonLedger localLedger{
            &pSub.carbon.carbonateMol, &pSub.carbon.slabMol, &pSub.carbon.mantleMol,
            &pSub.carbon.reactiveSeafloorCaMol, &pSub.carbon.silicateCalciumMol,
            &pSub.state.co2Bar, pSub.state.oxygenBar, 0.0,
            &pSub.state.surfacePressurePa, &pSub.state.boilingKelvin,
            nullptr, &pSub.carbon.reactiveSeafloorCaCellMol,
        };
        carbon::applySubductionCarbon(localLedger, {.sinkingFraction = 0.05, .drainedFraction = 0.0}, localFracs);
        require(std::abs(pSub.carbon.reactiveSeafloorCaCellMol[0] - 3.8e15) <= 1.0e-12 * 3.8e15
                    && pSub.carbon.reactiveSeafloorCaCellMol[1] == 6.0e15
                    && std::abs(pSub.carbon.reactiveSeafloorCaMol - 9.8e15) <= 1.0e-12 * 9.8e15,
                "Local applySubductionCarbon debits strictly by cell 0 local fraction while leaving passive cell 1 untouched",
                pSub.carbon.reactiveSeafloorCaCellMol[0], pSub.carbon.reactiveSeafloorCaCellMol[1]);

        // Independence regression (Review #3): 100 mol donor subducting 25% of its basalt must leave
        // IDENTICAL 75.0 mol regardless of remote stock (0 vs 9900 mol) or carbonate fraction (0.01 vs 0.0).
        auto runLocalIndep = [](double remoteStock, double carbFrac) {
            double carbonate = 1.0e20, slab = 0.0, mantle = 0.0, reactive = 100.0 + remoteStock, silicate = 1.0e21;
            std::vector<double> stocks{100.0, remoteStock};
            const tectonics::SlabCarbonLedger l{
                .carbonateMol = &carbonate, .slabMol = &slab, .mantleMol = &mantle,
                .reactiveSeafloorCaMol = &reactive, .silicateCalciumMol = &silicate,
                .reactiveSeafloorCaCellMol = &stocks,
            };
            const double fracs[] = {0.25, 0.0};
            carbon::applySubductionCarbon(l, {.sinkingFraction = carbFrac}, fracs);
            return std::pair{stocks[0], stocks[1]};
        };
        const auto [d0, r0] = runLocalIndep(0.0, 0.01);
        const auto [d1, r1] = runLocalIndep(9900.0, 0.01);
        const auto [d2, r2] = runLocalIndep(9900.0, 0.0);
        require(d0 == 75.0 && d1 == 75.0 && d2 == 75.0 && r0 == 0.0 && r1 == 9900.0 && r2 == 9900.0,
                "Local Ca subduction debit is strictly independent of remote cell stock and carbonate fraction",
                d1, d2);

        // Basalt-host advection of reactiveSeafloorCaCellMol (repro of ca_advection.cpp):
        // advecting 25% of homogeneous basalt moves exact 25% (2.5e14 mol) of reactive Ca to receiver,
        // conserves global Ca to <1e-13, and is 1-vs-4 worker bit-exact.
        {
            auto pAdv = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec{2, 2, 2});
            const auto& gA = *pAdv.grid;
            const size_t nA = size_t(gA.cells);
            pAdv.crust.felsic.assign(nA, 0.0);
            pAdv.crust.basalt.assign(nA, 0.0);
            pAdv.crust.basaltSediment.assign(nA, 0.0);
            pAdv.crust.sediment.assign(nA, 0.0);
            pAdv.lid.solidLid.assign(nA, 1000.0f);
            pAdv.carbon.reactiveSeafloorCaCellMol.assign(nA, 0.0);
            const size_t donor = size_t(gA.edges.front().left), receiver = size_t(gA.edges.front().right);
            const double initBasalt = 100.0 * gA.area[donor];
            pAdv.crust.basalt[donor] = initBasalt;
            pAdv.carbon.reactiveSeafloorCaCellMol[donor] = 1.0e15;
            pAdv.carbon.reactiveSeafloorCaMol = 1.0e15;
            std::vector<double> flux(gA.edges.size(), 0.0);
            flux[0] = gA.area[donor] * 0.25;
            auto pAdv4 = pAdv;
            core::Workers w4Ca(4);
            auto ctx1 = planet::planetCrustTransportContext(pAdv);
            ctx1.reactiveSeafloorCaCellMol = &pAdv.carbon.reactiveSeafloorCaCellMol;
            tectonics::moveCrust(ctx1, flux, 1.0, nullptr);
            auto ctx4 = planet::planetCrustTransportContext(pAdv4);
            ctx4.reactiveSeafloorCaCellMol = &pAdv4.carbon.reactiveSeafloorCaCellMol;
            tectonics::moveCrust(ctx4, flux, 1.0, &w4Ca);
            double totalCa = 0.0;
            for (double v : pAdv.carbon.reactiveSeafloorCaCellMol) totalCa += v;
            require(std::abs(pAdv.crust.basalt[receiver] / initBasalt - 0.25) < 1.0e-12
                        && std::abs(pAdv.carbon.reactiveSeafloorCaCellMol[donor] - 7.5e14) < 1.0e-13 * 1.0e15
                        && std::abs(pAdv.carbon.reactiveSeafloorCaCellMol[receiver] - 2.5e14) < 1.0e-13 * 1.0e15
                        && std::abs(totalCa - 1.0e15) <= 1.0e-13 * 1.0e15
                        && pAdv.carbon.reactiveSeafloorCaCellMol == pAdv4.carbon.reactiveSeafloorCaCellMol,
                    "moveCrust advects reactiveSeafloorCaCellMol with exact basalt host fraction (<1e-13, 1v4 bit-exact)",
                    pAdv.carbon.reactiveSeafloorCaCellMol[donor], pAdv.carbon.reactiveSeafloorCaCellMol[receiver]);
        }

        // Also verify stepSlabCarbon derives local fractions from tectonics.underthrust donor cells.
        tectonics::SlabPathContact contact{};
        contact.donor = 0;
        tectonics::SlabPathParcel parcel{};
        parcel.intake.material.basalt = 1.0e12;
        contact.path.pending.push_back(parcel);
        pSub.tectonics.underthrust.push_back(contact);
        auto scCtx = planet::planetCarbonContext(pSub);
        carbon::stepSlabCarbon(scCtx, 0.10, 0.0);
        require(pSub.carbon.reactiveSeafloorCaCellMol[0] < 3.8e15
                    && pSub.carbon.reactiveSeafloorCaCellMol[1] == 6.0e15,
                "stepSlabCarbon debits locally on underthrust donor cell 0 without touching remote passive cell 1",
                pSub.carbon.reactiveSeafloorCaCellMol[0], pSub.carbon.reactiveSeafloorCaCellMol[1]);

        // Live tectonics::subductCrustInto -> applySlabCarbon passes per-cell donor subducted basalt weights
        // so only active subducting donor cells are debited while remote passive cells stay bit-exact untouched.
        planet::Planet pLive = makeOceanBasaltWorld(true);
        const auto& gLive = *pLive.grid;
        const size_t nLive = size_t(gLive.cells);
        pLive.state.lithosphereM = 90'000.0;
        pLive.state.mantlePotentialKelvin = 1620.0;
        pLive.climate.surfaceKelvin = 285.0;
        pLive.lid.solidLid.assign(nLive, 90'000.0f);
        pLive.crust.magmaShare.assign(nLive, 0.0f);
        pLive.crust.sediment.assign(nLive, 0.0);
        pLive.crust.basaltSediment.assign(nLive, 0.0);
        pLive.crust.felsic.assign(nLive, 0.0);
        pLive.crust.basalt.assign(nLive, 0.0);
        pLive.tectonics.slabBasalt.assign(nLive, {});
        pLive.tectonics.slabBasalt[0][0] = 1.0;
        pLive.tectonics.underthrust.clear();
        pLive.lid.velocity.assign(nLive, geometry::Vec3{});
        const auto& face0 = gLive.edges[size_t(gLive.cellEdges[0][0])];
        pLive.lid.velocity[0] = face0.normal * (face0.left == 0 ? 0.1 : -0.1);
        // Make cell 0 dense oceanic basalt while all other cells are buoyant felsic continents so only cell 0 subducts.
        const size_t passiveIdx = nLive - 1;
        for (size_t i = 0; i < nLive; ++i) {
            if (i == 0) {
                pLive.crust.basalt[i] = gLive.area[i] * 7'000.0;
            } else {
                pLive.crust.felsic[i] = gLive.area[i] * 35'000.0;
                pLive.crust.basalt[i] = gLive.area[i] * 1'000.0;
            }
        }
        pLive.carbon.carbonateMol = 1.0e20;
        pLive.carbon.reactiveSeafloorCaCellMol.assign(nLive, 0.0);
        pLive.carbon.reactiveSeafloorCaCellMol[0] = 4.0e15;
        pLive.carbon.reactiveSeafloorCaCellMol[passiveIdx] = 6.0e15;
        pLive.carbon.reactiveSeafloorCaMol = 1.0e16;
        tectonics::subductCrust(planet::planetSubductionContext(pLive), 5.0e6);
        double liveSum = 0.0;
        for (double v : pLive.carbon.reactiveSeafloorCaCellMol) liveSum += v;
        require(pLive.carbon.reactiveSeafloorCaCellMol[0] < 4.0e15
                    && pLive.carbon.reactiveSeafloorCaCellMol[passiveIdx] == 6.0e15
                    && std::abs(liveSum - pLive.carbon.reactiveSeafloorCaMol) <= 1.0e-12 * 1.0e16,
                "Live subductCrustInto debits reactiveSeafloorCaCellMol locally on subducting donor cell 0 only",
                pLive.carbon.reactiveSeafloorCaCellMol[0], pLive.carbon.reactiveSeafloorCaCellMol[passiveIdx]);
    }

    // EXT-P1-C: Emergent dry cell preserves its dormant rock stock across emergence & re-flooding
    // without weathering while dry or teleporting Ca into distant empty marine cells.
    {
        planet::Planet pDry = makeOceanBasaltWorld(true);
        const size_t n = size_t(pDry.grid->cells);
        pDry.carbon.reactiveSeafloorCaCellMol.assign(n, 0.0);
        pDry.carbon.reactiveSeafloorCaCellMol[0] = 1.0e15;
        pDry.carbon.reactiveSeafloorCaMol = 1.0e15;
        pDry.ocean.oceanWet[0] = 0;
        pDry.topography.elevation[0] = 100.0f;
        const auto wc = carbon::prepareCarbonWeathering(planet::planetCarbonView(pDry));
        require(wc.initialReactiveSeafloorCaMol == 0.0,
                "EXT-P1-C emergent dry cell stock is excluded from marine weathering and not redistributed at prepare",
                wc.initialReactiveSeafloorCaMol);
        auto cc = planet::planetCarbonContext(pDry);
        carbon::stepCarbon(cc, 1.0e3, nullptr);
        double remoteSum = 0.0;
        size_t remoteNonzero = 0;
        for (size_t i = 1; i < n; ++i) {
            if (pDry.carbon.reactiveSeafloorCaCellMol[i] > 0.0) { ++remoteNonzero; remoteSum += pDry.carbon.reactiveSeafloorCaCellMol[i]; }
        }
        require(remoteNonzero == 0 && remoteSum == 0.0
                    && pDry.carbon.reactiveSeafloorCaCellMol[0] == 1.0e15
                    && pDry.carbon.reactiveSeafloorCaMol == 1.0e15,
                "EXT-P1-C stepCarbon preserves dormant dry cell stock and teleports zero Ca to remote marine cells",
                pDry.carbon.reactiveSeafloorCaCellMol[0], remoteSum);
        pDry.ocean.oceanWet[0] = 1;
        pDry.topography.elevation[0] = -25.0f;
        const auto wetReload = carbon::prepareCarbonWeathering(planet::planetCarbonView(pDry));
        require(std::abs(wetReload.initialReactiveSeafloorCaMol - 1.0e15) <= 1.0e-12 * 1.0e15,
                "EXT-P1-C re-flooded basalt cell retains its full 1e15 mol reactive Ca stock without ridge supply",
                wetReload.initialReactiveSeafloorCaMol);
    }

    // Checkpoint v34 bit-exact round-trip of spatial reactiveSeafloorCaCellMol.
    const auto bytes = planet::serializePlanet(pWarm);
    const auto hdr = planet::peekCheckpoint(bytes);
    const auto loaded = planet::deserializePlanet(bytes);
    require(hdr.has_value() && hdr->schemaVersion == planet::CheckpointSchemaVersion && loaded.has_value()
                && loaded->carbon.reactiveSeafloorCaCellMol == pWarm.carbon.reactiveSeafloorCaCellMol,
            "Checkpoint round-trips reactiveSeafloorCaCellMol bit-identically",
            hdr ? double(hdr->schemaVersion) : -1.0);

    // Audit P1/P2/P3 (Task 3):
    // 3a. Zero-dt stepCarbon(0) runs timeless gas-aqueous speciation ONLY (zero mineral calcite jump).
    {
        planet::Planet pZero = makeOceanBasaltWorld(false);
        pZero.climate.surfaceKelvin = 295.0;
        pZero.state.co2Bar = 0.001;
        pZero.carbon.dissolvedMol = 3.0e18;
        pZero.carbon.dissolvedCalciumMol = 2.5e18;
        pZero.carbon.carbonateMol = 0.0;
        pZero.carbon.buriedCarbonateMol = 0.0;
        pZero.carbon.silicateCalciumMol = 0.0;
        const double atm0 = carbon::atmosphericCarbonMol(planet::planetCarbonView(pZero));
        pZero.carbon.inventoryMol = atm0 + pZero.carbon.dissolvedMol + pZero.carbon.mantleMol;
        pZero.carbon.calciumInventoryMol = pZero.carbon.dissolvedCalciumMol;

        auto c0 = planet::planetCarbonContext(pZero);
        carbon::stepCarbon(c0, 0.0, nullptr);
        require(pZero.carbon.calciteSaturation > 2.0 && pZero.carbon.carbonateMol == 0.0
                    && pZero.carbon.dissolvedCalciumMol == 2.5e18
                    && carbon::carbonBudgetError(planet::planetCarbonView(pZero)) < 1.0e-12
                    && carbon::calciumBudgetError(planet::planetCarbonView(pZero)) < 1.0e-12,
                "stepCarbon(dt=0) performs zero mineral calcite precipitation on oversaturated ocean",
                pZero.carbon.carbonateMol, pZero.carbon.calciteSaturation);

        planet::Planet pOneYr = pZero;
        auto c1 = planet::planetCarbonContext(pOneYr);
        carbon::stepCarbon(c1, 1.0, nullptr);
        require(pOneYr.carbon.carbonateMol > 0.0 && pOneYr.carbon.carbonateMol < 1.0e-3 * pZero.carbon.dissolvedCalciumMol,
                "stepCarbon(dt=1 yr) precipitates only tiny kinetic fraction approaching 0 as dt -> 0+",
                pOneYr.carbon.carbonateMol);
    }

    // 3b. Partial-ice-cover CO2 gas exchange is step-size invariant: 1 step of dt == 2 steps of dt/2.
    {
        auto makePartialIce = [&] {
            planet::Planet p = makeOceanBasaltWorld(false);
            p.climate.surfaceKelvin = 248.5; // inside Abbot (2011) waterbelt (0 < lidOpen < 1)
            p.state.co2Bar = 0.05;
            p.carbon.dissolvedMol = 0.0;
            p.carbon.dissolvedCalciumMol = 0.0;
            p.carbon.carbonateMol = 0.0;
            p.carbon.buriedCarbonateMol = 0.0;
            p.carbon.silicateCalciumMol = 0.0;
            p.carbon.inventoryMol = carbon::atmosphericCarbonMol(planet::planetCarbonView(p)) + p.carbon.mantleMol;
            p.carbon.calciumInventoryMol = 0.0;
            return p;
        };
        planet::Planet pZero = makePartialIce();
        { auto cc = planet::planetCarbonContext(pZero); cc.vaporWaterM3 = 0.0; carbon::stepCarbon(cc, 0.0, nullptr); }
        require(pZero.carbon.dissolvedMol == 0.0, "Partial sea-ice dt=0 transfers zero DIC instantaneously");

        planet::Planet pSingle = makePartialIce();
        { auto cc = planet::planetCarbonContext(pSingle); cc.vaporWaterM3 = 0.0; carbon::stepCarbon(cc, 1000.0, nullptr); }
        planet::Planet pSplit = makePartialIce();
        for (int k = 0; k < 2; ++k) {
            auto cc = planet::planetCarbonContext(pSplit); cc.vaporWaterM3 = 0.0; carbon::stepCarbon(cc, 500.0, nullptr);
        }
        const double relErr = std::abs(pSingle.carbon.dissolvedMol - pSplit.carbon.dissolvedMol)
            / std::max(1.0, pSingle.carbon.dissolvedMol);
        require(pSingle.carbon.dissolvedMol > 1.0e15 && relErr < 1.0e-12,
                "Partial sea-ice CO2 gas exchange is step-size invariant (1x1000 yr == 2x500 yr)",
                pSingle.carbon.dissolvedMol, relErr);
    }

    // 3c. WeatheringStep mobile-C limit scales ONLY the weathering sink (preserving replenishment)
    //     and x = 38 residual tail uses direct exp(-x) instead of prematurely rounding to 0.
    {
        carbon::CarbonWeatheringCache wc{};
        wc.valid = true;
        wc.marineReactiveCapacityMol = 500.0;
        wc.initialReactiveSeafloorCaMol = 100.0;
        wc.marineCells.push_back(carbon::MarineCellWeathering{
            .cell = 0,
            .capacityMol = 500.0,
            .initialStockMol = 100.0,
            .kineticBase = 100.0 / (0.45e12 / 3.61e14),
            .supplyMolYr = 30.0,
            .poreKelvin = 284.5,
        });
        std::vector<double> stocks{100.0};
        const auto prop = carbon::stepCarbonWeatheringSpatial(wc, stocks, 28.0, 8.2, 1.0, 0.0, nullptr, nullptr);
        require(prop.marineMol > 0.0 && prop.marineReplenishedMol > prop.marineMol,
                "Test fixture has positive net replenishment (replenished > proposed weathering)",
                prop.marineReplenishedMol, prop.marineMol);
        const double accepted = 0.5 * prop.marineMol;
        const double committed = carbon::commitMarineWeatheringStep(
            wc, stocks, 28.0, 8.2, 1.0, 0.0, accepted, prop.marineMol, 1.0e6, nullptr);
        const double expectedStock = 100.0 + prop.marineReplenishedMol - accepted;
        require(std::abs(committed - expectedStock) < 1.0e-12 * expectedStock && stocks[0] == committed,
                "Mobile-C limited commit scales ONLY weathering sink while preserving full replenishment",
                committed, expectedStock);

        // Tail check at x = alpha * dt = 38.0 (zero supply): exp(-38) ~ 3.139e-17 > 0.
        carbon::CarbonWeatheringCache tailWc{};
        tailWc.valid = true;
        tailWc.marineReactiveCapacityMol = 1.0;
        tailWc.marineBaseTotal = 38.0 / (0.45e12 / 3.61e14);
        tailWc.marineRidgeSupplyMolYr = 0.0;
        const auto tailStep = carbon::stepCarbonWeathering(tailWc, 1.0, 28.0, 8.2, 1.0, 0.0);
        require(tailStep.nextReactiveSeafloorCaMol > 1.0e-17 && tailStep.nextReactiveSeafloorCaMol < 1.0e-16,
                "WeatheringStep analytical tail at x=38 preserves direct exp(-38) (~3.14e-17) instead of 0",
                tailStep.nextReactiveSeafloorCaMol);
    }

    std::cout << "  [Carbon] SpatialBasalt PASS (warm/cold ratio=" << (stepWarm.marineMol / stepCold.marineMol)
              << "x, schema=v" << hdr->schemaVersion << ")\n";
}

// Probe 4 — FlexuralSolver GMG-PCG resolution-bounded iterations across L3/L4/L5 + 1v4 bit-exactness.
void probe4FlexuralMultigrid() {
    constexpr double E = 70.0e9, Nu = 0.25, Te = 30'000.0, RhoM = 3300.0;
    const double dFlex = E * Te * Te * Te / (12.0 * (1.0 - Nu * Nu));
    const double rNorm = dFlex / (RhoM * physics::Gravity);
    auto legendreP = [](int l, double z) {
        double p0 = 1.0, p1 = z;
        for (int k = 2; k <= l; ++k) {
            const double pk = ((2 * k - 1) * z * p1 - (k - 1) * p0) / k;
            p0 = p1; p1 = pk;
        }
        return p1;
    };

    int iters[3] = {};
    for (int idx = 0; idx < 3; ++idx) {
        const int level = 3 + idx;
        const grid::IcoGrid g = grid::makeIcoGrid(level);
        const size_t n = size_t(g.cells);
        std::vector<double> rhs(n), kNorm(n, 1.0), rig(n, rNorm * 64.0), sol(n, 0.0);
        for (size_t i = 0; i < n; ++i)
            rhs[i] = 1000.0 * (legendreP(6, g.centre[i].z) + 0.5 * legendreP(10, g.centre[i].x));
        isostasy::FlexWorkspace ws{};
        const auto st = isostasy::solveFlexuralPlate(g, ws, sol, rhs, kNorm, rig, {}, false, nullptr);
        require(st.converged && st.relativeResidual < 1.0e-7 && st.iterations <= 24,
                "GMG-PCG flexure converges in bounded iterations across L3/L4/L5",
                double(st.iterations), st.relativeResidual);
        iters[idx] = st.iterations;

        if (level == 5) {
            std::vector<double> sol4(n, 0.0);
            isostasy::FlexWorkspace ws4{};
            core::Workers w4(4);
            const auto st4 = isostasy::solveFlexuralPlate(g, ws4, sol4, rhs, kNorm, rig, {}, false, &w4);
            require(st4.converged && sol == sol4 && st4.iterations == st.iterations,
                    "GMG-PCG flexure is 1-vs-4 worker bit-exact on L5");
        }
    }
    std::cout << "  [Flexure] GMG-PCG PASS (iters L3=" << iters[0] << " L4=" << iters[1] << " L5=" << iters[2]
              << ", 1v4 bit-exact)\n";
}

// Probe 5 — Glaciology unconditionally stable IMEX/implicit SIA: Bueler dome, large-dt, dt vs 2*dt/2, calving, 1v4.
void probe5GlaciologyImplicitSia() {
    const grid::IcoGrid g = grid::makeIcoGrid(4);
    const size_t n = size_t(g.cells);
    std::vector<float> bed(n, 500.0f);
    std::vector<uint8_t> dryMask(n, 0u);
    std::vector<double> surfT(n, 260.0), geoQ(n, 0.06), warmF(n, 0.0);
    size_t apex = 0;
    for (size_t i = 0; i < n; ++i) if (g.centre[i].z > g.centre[apex].z) apex = i;

    auto runDome = [&](double totalDt, int chunks, core::Workers* workers) {
        std::vector<double> h(n, 0.0);
        h[apex] = 3500.0;
        std::vector<float> flux(n, 0.0f);
        glaciology::ShallowIceScratch sc{};
        for (int c = 0; c < chunks; ++c)
            glaciology::stepShallowIceFlow(g, bed, dryMask, -1000.0, surfT, geoQ, h, flux,
                                           totalDt / double(chunks), sc, workers, warmF);
        return h;
    };

    // 5a: Huge dt = 2,000,000 yr (orders of magnitude beyond explicit CFL) stays unconditionally stable & conservative.
    const auto hHuge = runDome(2.0e6, 1, nullptr);
    const double initVol = 3500.0 * g.area[apex];
    double volHuge = 0.0, minH = 1e9, maxNb = 0.0;
    for (size_t i = 0; i < n; ++i) {
        require(std::isfinite(hHuge[i]) && hHuge[i] >= 0.0, "Implicit SIA stays finite and non-negative at dt=2 Myr");
        volHuge += hHuge[i] * g.area[i];
        minH = std::min(minH, hHuge[i]);
    }
    for (uint8_t k = 0; k < g.degree[apex]; ++k) maxNb = std::max(maxNb, hHuge[size_t(g.neighbors[apex][k])]);
    require(std::abs(volHuge - initVol) < 1.0e-12 * initVol && hHuge[apex] >= maxNb,
            "Implicit SIA conserves volume (<1e-12) and remains monotonic at extreme dt=2 Myr",
            std::abs(volHuge - initVol) / initVol, hHuge[apex] - maxNb);

    // 5b: Temporal convergence: dt vs 2*(dt/2) vs 16*(dt/16) against 64-step reference on 40 kyr Bueler dome.
    const auto h1 = runDome(40'000.0, 1, nullptr);
    const auto h2 = runDome(40'000.0, 2, nullptr);
    const auto h16 = runDome(40'000.0, 16, nullptr);
    const auto h64 = runDome(40'000.0, 64, nullptr);
    const double err1 = std::abs(h1[apex] - h64[apex]) / h64[apex];
    const double err2 = std::abs(h2[apex] - h64[apex]) / h64[apex];
    const double err16 = std::abs(h16[apex] - h64[apex]) / h64[apex];
    require(err1 < 0.03 && err2 < 0.03 && err16 < 0.005 && err16 < err1,
            "Implicit SIA converges cleanly under timestep refinement (dt -> 2*dt/2 -> 16*dt/16 -> 64*dt/64)", err1, err16);

    // 5c: Calving mass conservation (<1e-12) + 1v4 bit-exactness.
    std::vector<uint8_t> coastMask(n, 0u);
    std::vector<float> coastBed(n, 200.0f);
    for (size_t i = 0; i < n; ++i) {
        if (g.centre[i].z < 0.88) { coastMask[i] = 1u; coastBed[i] = -1000.0f; }
    }
    std::vector<double> hc1(n, 0.0), hc4(n, 0.0);
    for (size_t i = 0; i < n; ++i) if (!coastMask[i]) hc1[i] = hc4[i] = 2500.0;
    double calvInitVol = 0.0;
    for (size_t i = 0; i < n; ++i) calvInitVol += hc1[i] * g.area[i];
    std::vector<float> f1(n, 0.0f), f4(n, 0.0f);
    glaciology::ShallowIceScratch sc1{}, sc4{};
    core::Workers w4(4);
    const auto res1 = glaciology::stepShallowIceFlow(g, coastBed, coastMask, 0.0, surfT, geoQ, hc1, f1, 50'000.0, sc1, nullptr, warmF);
    const auto res4 = glaciology::stepShallowIceFlow(g, coastBed, coastMask, 0.0, surfT, geoQ, hc4, f4, 50'000.0, sc4, &w4, warmF);
    double remVol = 0.0;
    for (size_t i = 0; i < n; ++i) remVol += hc1[i] * g.area[i];
    require(res1.calvedIceVolM3 > 0.0 && std::abs((remVol + res1.calvedIceVolM3) - calvInitVol) < 1.0e-12 * calvInitVol,
            "Implicit SIA conserves grounded ice + calved volume to <1e-12",
            std::abs((remVol + res1.calvedIceVolM3) - calvInitVol) / calvInitVol, res1.calvedIceVolM3);
    require(res1.converged && res4.converged && res1.maxRelativeResidual < 1.0e-7,
            "Implicit SIA calving solve reports converged status", res1.maxRelativeResidual);
    require(hc1 == hc4 && res1.calvedIceVolM3 == res4.calvedIceVolM3,
            "Implicit SIA calving solve is 1-vs-4 worker bit-exact");

    // 5d: Implicit SIA non-convergence status propagation through ShallowIceFlow -> StepGlaciology -> IceState.
    {
        std::vector<double> hFail(n, 0.0);
        for (size_t i = 0; i < n; ++i) if (g.centre[i].z > 0.70) hFail[i] = 3500.0;
        std::vector<float> fFail(n, 0.0f);
        glaciology::ShallowIceScratch scFail{};
        const auto failRes = glaciology::stepShallowIceFlow(
            g, bed, dryMask, -1000.0, surfT, geoQ, hFail, fFail, 2.0e6, scFail, nullptr, warmF, {}, 1);
        require(!failRes.converged && failRes.maxRelativeResidual > 1.0e-7,
                "Implicit SIA reports non-convergence when PCG iteration budget is exhausted",
                failRes.maxRelativeResidual);

        ocean::OceanState ocIce{};
        ocIce.surfaceWater = 1.0e17; ocIce.seaLevel = -1000.0; ocIce.oceanWet.assign(n, 0u);
        glaciology::IceState ice{};
        ice.thicknessM.assign(n, 0.0f);
        double iceWater = 0.0;
        for (size_t i = 0; i < n; ++i) {
            if (g.centre[i].z > 0.70) {
                ice.thicknessM[i] = 3500.0f;
                iceWater += double(ice.thicknessM[i]) * g.area[i] * 0.917;
            }
        }
        const auto savedThick = ice.thicknessM;
        const double savedOcean = ocIce.surfaceWater, savedIceWater = iceWater;
        std::vector<float> coldT(n, 260.0f), zeroPrecip(n, 0.0f);
        glaciology::GlaciologyContext gCtx{
            .grid = g, .elevation = bed, .precipitation = zeroPrecip, .temperature = coldT,
            .ocean = ocIce, .ice = ice, .iceSheetWaterM3 = iceWater,
            .co2Bar = 0.0003, .oxygenBar = 0.21, .surfacePressurePa = 101325.0,
            .surfaceKelvin = 260.0, .tropopauseKelvin = 200.0, .mantlePotentialKelvin = 1600.0,
            .maxSiaCgIters = 1,
        };
        const double dWaterFail = glaciology::stepGlaciology(gCtx, 2.0e6);
        require(!ice.lastSolveConverged && dWaterFail == 0.0 && ice.thicknessM == savedThick
                    && ocIce.surfaceWater == savedOcean && iceWater == savedIceWater,
                "stepGlaciology propagates lastSolveConverged=false and aborts without mutating ice/ocean on PCG failure",
                dWaterFail);

        // Atomic multi-substep rollback (Review #3 ice_rollback.log): failing on a later substep
        // (e.g. iters=6 at dt=2e6) must leave thicknessM, fluxIntegralM2, flowFluxVecM2, occupancyYears untouched.
        int observedMidFail = 0;
        for (const double dtTest : {2.0e6, 5.0e5, 1.0e5, 4.0e4}) {
            for (int iters = 1; iters <= 12; ++iters) {
                auto ocRun = ocIce;
                glaciology::IceState iceRun{};
                glaciology::clearIceState(iceRun, n);
                iceRun.thicknessM = savedThick;
                const auto initFlux = iceRun.fluxIntegralM2;
                const auto initAge = iceRun.occupancyYears;
                const auto initFlow = iceRun.flowFluxVecM2;
                double wRun = savedIceWater;
                glaciology::GlaciologyContext rCtx{
                    .grid = g, .elevation = bed, .precipitation = zeroPrecip, .temperature = coldT,
                    .ocean = ocRun, .ice = iceRun, .iceSheetWaterM3 = wRun,
                    .co2Bar = 0.0003, .oxygenBar = 0.21, .surfacePressurePa = 101325.0,
                    .surfaceKelvin = 260.0, .tropopauseKelvin = 200.0, .mantlePotentialKelvin = 1600.0,
                    .maxSiaCgIters = iters,
                };
                const double dw = glaciology::stepGlaciology(rCtx, dtTest);
                if (!iceRun.lastSolveConverged) {
                    ++observedMidFail;
                    require(dw == 0.0 && iceRun.thicknessM == savedThick
                                && iceRun.fluxIntegralM2 == initFlux && iceRun.occupancyYears == initAge
                                && iceRun.flowFluxVecM2 == initFlow && ocRun.surfaceWater == savedOcean,
                            "Failed stepGlaciology must leave all IceState fields bit-exact untouched",
                            dtTest, double(iters));
                }
            }
        }
        require(observedMidFail > 0, "Atomic rollback sweep exercised at least one non-convergent SIA step");

        // Substep 15% accuracy guard: never silently accept a >15% final jump when substep budget is exhausted.
        {
            std::vector<double> hSteep(n, 0.0), warmSlide(n, 1.0);
            for (size_t i = 0; i < n; ++i) if (g.centre[i].z > 0.85) hSteep[i] = 5000.0;
            const auto savedH = hSteep;
            std::vector<float> fSteep(n, 0.0f);
            glaciology::ShallowIceScratch scSteep{};
            const auto overRes = glaciology::stepShallowIceFlow(
                g, bed, dryMask, -1000.0, surfT, geoQ, hSteep, fSteep, 1.0e12, scSteep, nullptr, warmSlide);
            require(!overRes.converged && hSteep == savedH && *std::max_element(fSteep.begin(), fSteep.end()) == 0.0f,
                    "Exhausted SIA substep budget reports converged=false and rolls back instead of accepting >15% jump",
                    double(overRes.substepsUsed));
        }

        gCtx.maxSiaCgIters = 192;
        glaciology::stepGlaciology(gCtx, 1.0e4);
        require(ice.lastSolveConverged, "stepGlaciology resets lastSolveConverged=true on converged solve");
    }
    std::cout << "  [Glaciology] ImplicitSIA PASS (2Myr apex=" << hHuge[apex] << " m, dt/2dt err="
              << (100.0 * err1) << "%/" << (100.0 * err2) << "%, calved=" << (res1.calvedIceVolM3 * 1e-12) << "e12 m^3)\n";
}

} // namespace

void testMultiResPreGatesContracts() {
    probe1GateAOcean();
    probe2GateBOrographyAndDiffusion();
    probe3SpatialBasaltWeathering();
    probe4FlexuralMultigrid();
    probe5GlaciologyImplicitSia();
}
