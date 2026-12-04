// Quantitative paper-truth benchmarks for @simulation/src/tectonics/ (Wave 1).
// Locks Cloos (1993), Jaupart & Mareschal (2015), Schutt & Lesher (2006), Watts (2001),
// Wu et al. (2008), Conrad & Molnar (1997), Athy sediment scraping parity, and megathrust symmetry.
#include "core/fn/Exact.hpp"
#include "grid/type/IcoGrid.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/SedimentCompaction.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/fn/ElasticThickness.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/SlabGeometry.hpp"
#include "tectonics/fn/Subduction.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numbers>
#include <vector>

using namespace derivean;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "TectonicsBenchmarks failed: " << message << '\n';
    std::exit(1);
}

void requireNear(double got, double expected, double relTol, const char* label) {
    const double scale = std::max(1.0e-30, std::abs(expected));
    const double relErr = std::abs(got - expected) / scale;
    if (relErr <= relTol) return;
    std::cerr << "TectonicsBenchmarks failed [" << label << "]: got=" << got
              << " expected=" << expected << " relErr=" << relErr << " tol=" << relTol << '\n';
    std::exit(1);
}

void checkCloosGeothermAndSchuttLesher() {
    // Bug T1 lock: Cloos (1993) Fig. 6 mass-conserving basalt -> eclogite jam thickness (12,979.2 m at dT=1212 K).
    requireNear(tectonics::continentalJamThicknessM(1212.0), 12'979.16, 5.0e-4, "Cloos93 mass-conserving jam thickness");

    // Jaupart & Mareschal (2015) two-layer steady conductive + radiogenic geotherm & exact inverse.
    const double tMohoCraton = tectonics::conductiveGeothermAt(41'500.0, 200'000.0, 41'500.0, 288.0, 1500.0, 0.42e-6);
    requireNear(tMohoCraton, 722.86, 5.0e-4, "JM15 craton Moho T");
    const double z600Craton = tectonics::crustalIsothermDepthM(600.0, 200'000.0, 41'500.0, 288.0, 1500.0, 0.42e-6);
    const double z800Craton = tectonics::crustalIsothermDepthM(800.0, 200'000.0, 41'500.0, 288.0, 1500.0, 0.42e-6);
    requireNear(z600Craton, 26'290.0, 1.0e-3, "JM15 craton z600");
    requireNear(z800Craton, 57'230.0, 1.0e-3, "JM15 craton z800");
    requireNear(tectonics::conductiveGeothermAt(z800Craton, 200'000.0, 41'500.0, 288.0, 1500.0, 0.42e-6),
                800.0, 1.0e-6, "JM15 geotherm/isotherm exact inverse");

    const double tMohoBelt = tectonics::conductiveGeothermAt(41'500.0, 120'000.0, 41'500.0, 288.0, 1500.0, 1.05e-6);
    requireNear(tMohoBelt, 1024.26, 5.0e-4, "JM15 mobile belt Moho T");

    // Schutt & Lesher (2006) §5.1 [20] depleted peridotite compositional density anomaly (F = 30%).
    requireNear(tectonics::mantleRootDensityAnomalyKgM3(30.0, 2.0e9), -32.52, 2.0e-3, "SL06 30% depletion 2 GPa");
    requireNear(tectonics::mantleRootDensityAnomalyKgM3(30.0, 4.0e9), -37.84, 2.0e-3, "SL06 30% depletion 4 GPa");
    requireNear(tectonics::mantleRootDensityAnomalyKgM3(30.0, 6.0e9), -42.7335, 1.0e-4, "SL06 30% depletion 6 GPa");
}

void checkSlabGeometryFlexureAndRT() {
    // Wu et al. (2008) trench-hinge circular bend radius R = max(100 km, H_arc / (1 - cos(dip))).
    requireNear(tectonics::slabBendRadiusM(petrology::SlabDefaultDipRad), 1'182'844.0, 1.0e-3, "Wu08 R_bend(23.73 deg)");
    requireNear(tectonics::slabBendRadiusM(std::numbers::pi * 0.25), 341'421.0, 1.0e-3, "Wu08 R_bend(45 deg)");
    requireNear(tectonics::slabBendRadiusM(72.0 * std::numbers::pi / 180.0), 144'721.0, 1.0e-3, "Wu08 R_bend(72 deg)");
    requireNear(tectonics::slabBendRadiusM(), tectonics::slabBendRadiusM(petrology::SlabDefaultDipRad),
                1.0e-12, "Default dip overload matches SlabDefaultDipRad");

    // Watts (2001) Eq. 3.16 / Turcotte & Schubert (2014) Eq. 3.128 outer-rise flexural half-wavelength pi*alpha.
    requireNear(tectonics::outerRiseFlexuralHalfWaveM(20'000.0), 171'696.0, 1.0e-3, "Watts01 outer-rise Te=20 km");
    requireNear(tectonics::outerRiseFlexuralHalfWaveM(40'000.0), 288'758.0, 1.0e-3, "Watts01 outer-rise Te=40 km");
    requireNear(tectonics::outerRiseFlexuralHalfWaveM(50'000.0), 341'363.0, 1.0e-3, "Watts01 outer-rise Te=50 km");

    // Conrad & Molnar (1997) Eq. 61 Rayleigh-Taylor unstable root critical thickness (Ra_c = 100).
    // Verify a thick unstable bare root thins toward critical thickness while a sub-critical root stays intact.
    const double bareCrit20 = 20'405.0; // eta = 1e20 Pa s, dT = 1212 K
    const double afterSub = tectonics::unstableLidAfter(15'000.0, 0.0, 1212.0, 1.0e20, 1.0e14);
    const double afterSuper = tectonics::unstableLidAfter(80'000.0, 0.0, 1212.0, 1.0e20, 1.0e15);
    requireNear(afterSub, 15'000.0, 1.0e-9, "CM97 sub-critical root does not drip");
    require(afterSuper < 50'000.0 && afterSuper >= bareCrit20 * 0.99,
            "CM97 super-critical root drips toward ~20.4 km critical thickness");
}

void checkAthySedimentScrapingAndMegathrustSymmetry() {
    // Bug T3 lock: ColumnLoad stores exact Athy-compacted sedimentExcessKgM2 so 100% scraping leaves 0 phantom buoyancy.
    auto p = planet::evolvePlanet(42, 0.0, 1);
    const size_t n = size_t(p.grid->cells);
    p.crust.magmaShare.assign(n, 0.0f);
    p.crust.felsic.assign(n, 0.0);
    p.crust.basalt.assign(n, 7'100.0 * p.grid->area[0]);
    p.crust.sediment.assign(n, 0.0);
    p.crust.basaltSediment.assign(n, 0.0);
    p.crust.alteredCrust.assign(n, {});
    p.crust.magmaticCrust.assign(n, {});
    p.lid.solidLid.assign(n, 95'000.0f);
    p.state.mantlePotentialKelvin = 1500.0;
    p.climate.surfaceKelvin = 288.0;
    p.state.surfaceThermalResponse = 0.0;
    std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 0.0f);

    p.crust.sediment[0] = 2'000.0 * p.grid->area[0];
    const auto sedLoad = tectonics::subductionColumnAt(planet::planetColumnLoadView(p), 0, 95'000.0);
    const double scrapedExcess = sedLoad.sinking.excessKgM2 - sedLoad.sinking.sedimentExcessKgM2;
    const double basaltPlusRoot = 7'100.0 * (petrology::BasaltDensity - petrology::MantleDensity)
        + sedLoad.sinking.thermalExcessKgM2;
    require(sedLoad.sinking.sedimentExcessKgM2 < -2.0e6, "2 km sandstone has strong Athy-compacted buoyancy");
    requireNear(scrapedExcess, basaltPlusRoot, 1.0e-10,
                "100% Athy sediment scraping leaves exact zero phantom buoyancy");

    // Bug T4 lock: detectStepMegathrustRupture must be symmetric to edge.left vs edge.right orientation.
    auto pA = planet::evolvePlanet(42, 0.0, 2);
    auto pB = pA;
    const auto& g = *pA.grid;
    const int eIdx = 0;
    const int cL = g.edges[size_t(eIdx)].left, cR = g.edges[size_t(eIdx)].right;
    pA.lid.solidLid.assign(size_t(g.cells), 20'000.0f);
    pB.lid.solidLid.assign(size_t(g.cells), 20'000.0f);
    pA.lid.solidLid[size_t(cL)] = 95'000.0f; // thick plate on edge.left
    pB.lid.solidLid[size_t(cR)] = 95'000.0f; // thick plate on edge.right
    pA.lid.velocity.assign(size_t(g.cells), {});
    pB.lid.velocity.assign(size_t(g.cells), {});
    pA.lid.velocity[size_t(cL)] = g.edges[size_t(eIdx)].normal * 0.10;
    pB.lid.velocity[size_t(cL)] = g.edges[size_t(eIdx)].normal * 0.10;
    std::vector<double> slip(g.edges.size(), 0.0);
    slip[size_t(eIdx)] = 1000.0;
    const auto qA = tectonics::detectStepMegathrustRupture(&g, pA.lid, 95'000.0, 1.0e8, true, slip, nullptr);
    const auto qB = tectonics::detectStepMegathrustRupture(&g, pB.lid, 95'000.0, 1.0e8, true, slip, nullptr);
    require(qA.has_value() && qB.has_value(), "10 cm/yr 95 km subduction triggers >= Mw 8.3 megathrust");
    requireNear(qA->momentMagnitudeMw, qB->momentMagnitudeMw, 1.0e-12, "Megathrust Mw symmetric to edge.left/edge.right");
}

} // namespace

void testTectonicsBenchmarks() {
    checkCloosGeothermAndSchuttLesher();
    checkSlabGeometryFlexureAndRT();
    checkAthySedimentScrapingAndMegathrustSymmetry();
    std::cout << "  [Papers] TectonicsBenchmarks PASS (Cloos93, JM15, SL06, Wu08, Watts01, CM97, AthyScraping, MegathrustSymmetry)\n";
}
