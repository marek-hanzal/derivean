// Issue #64 ([MR-5]) Mandatory Landscape-Reconstructability Architectural Gate.
// Ensures global-to-local layers never silently destroy geological prerequisites from
// docs/reference-landscapes.md across all 9 required scenarios:
//   1. Two orthogonal fracture sets survive transport & query without collapsing to isotropic average.
//   2. Sandstone over mudstone: layer order, thickness, grain size, competence, & age survive transport/compaction.
//   3. Stratigraphic pinch-out & erosional truncation (docs/reference-landscapes.md:249): resistant sandstone
//      crosses tile boundary, holds knickpoint contrast, genuinely pinches out downstream, never regenerated.
//   4. Advected fossil fault: identity, drifted location (>500 km), throw polarity & orientation survive drift.
//   5. Multi-region mountain belt / geological object continuity across region boundaries.
//   6. River & canyon across layers: discharge, bed profile, composition+grain-size load, zero double-counting, contacts.
//   7. Fjord at fixed sea level: sub-cell coastline preserves allocated V_water(H) and marine connectivity.
//   8. Ancient glaciation memory: occupancy, flux, AND paleoglacial flow direction survive complete meltdown + checkpoint.
//   9. Order-independent materialization & structural distinguishability for regions with identical coarse scalars.
#include "channels/fn/ChannelEvolution.hpp"
#include "channels/type/Channels.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "geomorphology/fn/Landform.hpp"
#include "glaciology/fn/StepGlaciology.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "grid/type/PlanetaryGrids.hpp"
#include "hydrology/fn/Rivers.hpp"
#include "hydrology/fn/RiversInternal.hpp"
#include "hydrology/type/HydrologyState.hpp"
#include "landform/fn/LandformCoastline.hpp"
#include "landform/fn/LandformFlow.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/WorldSnapshot.hpp"
#include "tectonics/fn/CrustTransport.hpp"
#include "tectonics/fn/GeologicalMemory.hpp"
#include "terrain/fn/StructuralQuery.hpp"
#include "terrain/fn/Terrain.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numbers>
#include <numeric>
#include <vector>

using namespace derivean;

namespace {

void require(bool ok, const char* msg, double a = 0.0, double b = 0.0) {
    if (ok) return;
    std::fprintf(stderr, "testLandscapeReconstructability FAILED: %s (a=%.12g, b=%.12g)\n", msg, a, b);
    std::exit(1);
}

planet::Planet makeContinentPlanet(int level, uint64_t seed) {
    planet::Planet p = planet::evolvePlanet(seed, 0.0, grid::PlanetaryGridSpec::fromLevels(level, level, level <= 5 ? level + 2 : (level == 6 ? 7 : level)));
    const size_t n = size_t(p.grid->cells);
    p.state.magmaOceanClosed = true;
    p.state.lithosphereM = 90'000.0;
    p.state.mantlePotentialKelvin = 1600.0;
    p.state.surfacePressurePa = 101'325.0;
    p.climate.surfaceKelvin = 288.0;
    p.tectonics.nucleated = true;
    p.lid.solidLid.assign(n, 90'000.0f);
    p.lid.velocity.assign(n, geometry::Vec3{});
    p.crust.magmaShare.assign(n, 0.0f);
    p.crust.basement.assign(n, petrology::Basement::Orogen);
    p.crust.cratonKeel.assign(n, 0.0f);
    p.crust.felsic.assign(n, 0.0);
    p.crust.basalt.assign(n, 0.0);
    p.crust.sediment.assign(n, 0.0);
    p.crust.basaltSediment.assign(n, 0.0);
    p.crust.geotherm.assign(n, 0.025f);
    p.topography.elevation.assign(n, 600.0f);
    p.tectonics.fabric = {};
    p.tectonics.fabric.cells.assign(n, tectonics::CellFabric{});
    p.tectonics.fabric.edges.assign(p.grid->edges.size(), tectonics::EdgeKinematics{});
    for (size_t i = 0; i < n; ++i) {
        p.crust.felsic[i] = 28'000.0 * p.grid->area[i];
        p.crust.basalt[i] = 7'000.0 * p.grid->area[i];
    }
    return p;
}

std::vector<double> solidRotationFlux(const grid::IcoGrid& g, geometry::Vec3 omega,
                                      std::vector<geometry::Vec3>& outVel) {
    outVel.resize(size_t(g.cells));
    for (int i = 0; i < g.cells; ++i)
        outVel[size_t(i)] = cross(omega, g.centre[size_t(i)]) * geometry::PlanetRadius;
    std::vector<double> flux(g.edges.size(), 0.0);
    for (size_t e = 0; e < g.edges.size(); ++e) {
        const auto& edge = g.edges[e];
        const geometry::Vec3 mid = normalized(g.centre[size_t(edge.left)] + g.centre[size_t(edge.right)]);
        flux[e] = dot(cross(omega, mid) * geometry::PlanetRadius, edge.normal) * edge.length;
    }
    return flux;
}

geometry::Vec3 rotateZ(geometry::Vec3 v, double rad) {
    const double c = core::exact::cos(rad), s = core::exact::sin(rad);
    return {v.x * c - v.y * s, v.x * s + v.y * c, v.z};
}

// 1. Two orthogonal fracture sets survive transport & query without collapsing to isotropic average.
void gate1OrthogonalFractureSets() {
    auto p = makeContinentPlanet(3, 6411);
    const auto& g = *p.grid;
    const float deg = float(std::numbers::pi / 180.0);
    for (int i = 0; i < g.cells; ++i) {
        const auto u = g.centre[size_t(i)];
        if (u.x > 0.35 && std::abs(u.z) < 0.45) {
            const auto east = normalized(cross(geometry::Vec3{0.0, 0.0, 1.0}, u));
            const auto north = normalized(cross(u, east));
            auto& cf = p.tectonics.fabric.cells[size_t(i)];
            tectonics::recordStructuralFamily(cf, u, {
                .strikeAxis = east, .dipRad = 88.0f * deg, .dipAzimuthSign = 1.0f,
                .intensity = 0.90f, .spacingM = 3.0f, .continuity = 0.92f,
                .competenceContrast = 0.72f, .phaseAgeYears = 120.0e6f,
                .kind = tectonics::StructuralFamilyKind::JointSet,
            });
            tectonics::recordStructuralFamily(cf, u, {
                .strikeAxis = north, .dipRad = 86.0f * deg, .dipAzimuthSign = 1.0f,
                .intensity = 0.85f, .spacingM = 6.0f, .continuity = 0.88f,
                .competenceContrast = 0.68f, .phaseAgeYears = 240.0e6f,
                .kind = tectonics::StructuralFamilyKind::JointSet,
            });
        }
    }
    const geometry::Vec3 omega{0.0, 0.0, 4.0e-9};
    const auto flux = solidRotationFlux(g, omega, p.lid.velocity);
    tectonics::moveCrust(planet::planetCrustTransportContext(p), flux, 15.0e6, nullptr);

    const geometry::Vec3 probe = rotateZ(normalized(geometry::Vec3{1.0, 0.0, 0.02}), omega.z * 15.0e6);
    const auto sc = terrain::sampleStructuralContract(planet::planetTerrainContext(p), probe);
    int joints = 0;
    geometry::Vec3 s0{}, s1{};
    for (uint8_t k = 0; k < sc.familyCount; ++k) {
        if (sc.families[k].kind == tectonics::StructuralFamilyKind::JointSet && sc.families[k].intensity > 0.25f) {
            if (joints == 0) s0 = sc.families[k].strikeAxis;
            else if (joints == 1) s1 = sc.families[k].strikeAxis;
            ++joints;
        }
    }
    require(joints >= 2, "Gate 1: both orthogonal fracture sets survive transport & query", double(joints));
    const double orthoDot = std::abs(dot(s0, s1));
    require(orthoDot < 0.15, "Gate 1: orthogonal fracture sets do not collapse to isotropic average", orthoDot);
}

// 2. Sandstone over mudstone: layer order, thickness, grain size, competence, & age survive transport & compaction.
void gate2SandstoneOverMudstone() {
    auto p = makeContinentPlanet(3, 6412);
    const auto& g = *p.grid;
    for (int i = 0; i < g.cells; ++i) {
        if (g.centre[size_t(i)].x <= 0.30) continue;
        auto& cf = p.tectonics.fabric.cells[size_t(i)];
        tectonics::depositStratigraphicUnit(cf, {
            .unitId = 201, .lithology = tectonics::StratigraphicLithology::Mudstone,
            .grainClass = tectonics::StratigraphicGrainClass::FelsicFine,
            .depositionAgeYears = 2.0e8f, .thicknessM = 600.0f,
            .provenanceFelsicShare = 0.85f, .porosity = 0.42f, .cementation = 0.20f,
        });
        tectonics::depositStratigraphicUnit(cf, {
            .unitId = 202, .lithology = tectonics::StratigraphicLithology::Sandstone,
            .grainClass = tectonics::StratigraphicGrainClass::FelsicCoarse,
            .depositionAgeYears = 3.2e8f, .thicknessM = 240.0f,
            .provenanceFelsicShare = 0.95f, .porosity = 0.26f, .cementation = 0.72f,
        });
        tectonics::updateStratigraphicBurialAndDiagenesis(cf, 288.0, 0.025, 101325.0, 0.02, {0, 1, 0}, 5.0e7);
        tectonics::syncFaciesFromStrata(cf);
    }
    const geometry::Vec3 omega{0.0, 0.0, 3.0e-9};
    const auto flux = solidRotationFlux(g, omega, p.lid.velocity);
    tectonics::moveCrust(planet::planetCrustTransportContext(p), flux, 12.0e6, nullptr);

    const geometry::Vec3 probe = rotateZ(normalized(geometry::Vec3{1.0, 0.0, 0.0}), omega.z * 12.0e6);
    const auto sc = terrain::sampleStructuralContract(planet::planetTerrainContext(p), probe);
    require(sc.strataCount >= 2, "Gate 2: both sandstone and mudstone units survive compaction & transport", double(sc.strataCount));
    const auto& baseUnit = sc.strata[0];
    const auto& capUnit = sc.strata[sc.strataCount - 1];
    require(baseUnit.lithology == tectonics::StratigraphicLithology::Mudstone
                && baseUnit.grainClass == tectonics::StratigraphicGrainClass::FelsicFine
                && capUnit.lithology == tectonics::StratigraphicLithology::Sandstone
                && capUnit.grainClass == tectonics::StratigraphicGrainClass::FelsicCoarse,
            "Gate 2: sandstone remains atop mudstone with preserved grain-size provenance");
    require(capUnit.depositionAgeYears > baseUnit.depositionAgeYears
                && capUnit.thicknessM > 150.0f && baseUnit.thicknessM > 400.0f
                && capUnit.competence > baseUnit.competence + 0.15f,
            "Gate 2: layer chronology, thickness, and sandstone>mudstone competence contrast preserved",
            capUnit.competence, baseUnit.competence);

    // Production deposition 3-layer sandstone(1 Myr) -> mudstone(2 Myr) -> sandstone(3 Myr) cycle:
    // distinct depositional cycles must get non-colliding unitIds and StratigraphicQuery must
    // preserve all 3 beds in exact vertical order without merging the two sandstones.
    {
        auto pc = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec{2, 2, 2});
        const size_t n = pc.grid->centre.size();
        const size_t site = 0;
        pc.tectonics.fabric.cells.resize(n);
        pc.hydrology.landformExchange.resize(n);
        pc.hydrology.sedimentBudgetM3.resize(n);
        std::vector<tectonics::SurfaceExchange> exchange(n);
        exchange[site].depositedM3[0] = 25.0 * pc.grid->area[site];
        for (const int ageMyr : {1, 2, 3}) {
            pc.time = double(ageMyr) * 1.0e6;
            auto& classes = pc.hydrology.sedimentBudgetM3[site].volumeM3;
            classes.fill(0.0);
            classes[ageMyr == 2 ? 1 : 0] = exchange[site].depositedM3[0];
            planet::applySurfaceStratigraphyStep(pc, exchange, 1.0e6);
        }
        const auto& cell = pc.tectonics.fabric.cells[site];
        const auto q = terrain::sampleStructuralContract(planet::planetTerrainContext(pc), pc.grid->centre[site]);
        require(cell.strataCount == 3 && q.strataCount == 3
                    && cell.strata[0].unitId != cell.strata[2].unitId
                    && q.strata[0].lithology == tectonics::StratigraphicLithology::Sandstone
                    && q.strata[1].lithology == tectonics::StratigraphicLithology::Mudstone
                    && q.strata[2].lithology == tectonics::StratigraphicLithology::Sandstone
                    && q.strata[0].depositionAgeYears < q.strata[1].depositionAgeYears
                    && q.strata[1].depositionAgeYears < q.strata[2].depositionAgeYears,
                "Gate 2: production sandstone-mudstone-sandstone 3-layer cycle preserves distinct unitIds and vertical order",
                double(cell.strataCount), double(q.strataCount));
    }
}

// 3. Stratigraphic pinch-out & erosional truncation (docs/reference-landscapes.md:249):
//    Resistant sandstone crosses tile boundary, holds knickpoint contrast upstream, genuinely terminates
//    downstream after erosion, and finer layers never regenerate eroded sandstone from coarse averages.
void gate3PinchOutAndErosionalTruncation() {
    auto p = makeContinentPlanet(4, 6413);
    const auto& g = *p.grid;
    const int upCell = grid::locateCellUnit(g, normalized(geometry::Vec3{1.0, 0.0, 0.0}));
    const int midCell = g.neighbors[size_t(upCell)][0];
    int downCell = -1;
    for (uint8_t k = 0; k < g.degree[size_t(midCell)]; ++k) {
        const int nb = g.neighbors[size_t(midCell)][k];
        if (nb != upCell && dot(g.centre[size_t(nb)], g.centre[size_t(upCell)]) < dot(g.centre[size_t(midCell)], g.centre[size_t(upCell)])) {
            downCell = nb;
            break;
        }
    }
    require(downCell >= 0, "Gate 3: located 3-cell upstream->mid->downstream transect");

    // Upstream & mid cells host resistant sandstone caprock (unitId=302) over weak mudstone (unitId=301).
    // Downstream cell also originally had unit 302, then river/canyon erosion strips 300 m, truncating unit 302!
    for (int c : {upCell, midCell, downCell}) {
        auto& cf = p.tectonics.fabric.cells[size_t(c)];
        tectonics::depositStratigraphicUnit(cf, {
            .unitId = 301, .lithology = tectonics::StratigraphicLithology::Mudstone,
            .grainClass = tectonics::StratigraphicGrainClass::FelsicFine,
            .depositionAgeYears = 1.0e8f, .thicknessM = 500.0f, .cementation = 0.15f,
        });
        tectonics::depositStratigraphicUnit(cf, {
            .unitId = 302, .lithology = tectonics::StratigraphicLithology::Sandstone,
            .grainClass = tectonics::StratigraphicGrainClass::FelsicCoarse,
            .depositionAgeYears = 2.0e8f, .thicknessM = (c == midCell ? 90.0f : 180.0f), .cementation = 0.85f,
        });
        tectonics::updateStratigraphicBurialAndDiagenesis(cf, 288.0, 0.025, 101325.0, 0.0, {0, 1, 0}, 2.0e7);
    }
    // Truncate sandstone caprock completely on downCell.
    tectonics::erodeStratigraphicColumn(p.tectonics.fabric.cells[size_t(downCell)], 260.0);

    const auto tCtx = planet::planetTerrainContext(p);
    // Sample strictly at upstream cell, across the shared upCell-midCell boundary, and in eroded downCell.
    const auto scUp = terrain::sampleStructuralContract(tCtx, g.centre[size_t(upCell)]);
    const geometry::Vec3 bndDir = normalized(g.centre[size_t(upCell)] * 0.55 + g.centre[size_t(midCell)] * 0.45);
    const auto scBnd = terrain::sampleStructuralContract(tCtx, bndDir);
    const auto scDown = terrain::sampleStructuralContract(tCtx, g.centre[size_t(downCell)]);
    // Probe inside downCell's Voronoi half where midCell still has 0.35 barycentric weight —
    // proves cellTruncatedUnit prevents regenerating eroded sandstone from adjacent intact parent cells.
    const geometry::Vec3 truncBndDir = normalized(g.centre[size_t(downCell)] * 0.65 + g.centre[size_t(midCell)] * 0.35);
    const auto scTruncBnd = terrain::sampleStructuralContract(tCtx, truncBndDir);

    require(scUp.strataCount == 2 && scUp.strata[1].unitId == 302 && scUp.maxCompetenceContrast > 0.20f,
            "Gate 3: upstream hosts intact resistant sandstone caprock with knickpoint contrast", scUp.maxCompetenceContrast);
    require(scBnd.strataCount >= 2 && scBnd.strata[scBnd.strataCount - 1].unitId == 302,
            "Gate 3: resistant sandstone unit 302 continues smoothly across cell boundary");
    bool downHasSandstone = false, truncBndHasSandstone = false;
    for (uint8_t k = 0; k < scDown.strataCount; ++k)
        if (scDown.strata[k].unitId == 302) downHasSandstone = true;
    for (uint8_t k = 0; k < scTruncBnd.strataCount; ++k)
        if (scTruncBnd.strata[k].unitId == 302) truncBndHasSandstone = true;
    require(!downHasSandstone && !truncBndHasSandstone && scDown.truncatedUnitId == 302 && scDown.erodedStrataTopM >= 250.0f
                && scDown.surfaceCompetence < scUp.surfaceCompetence - 0.15f,
            "Gate 3: downstream truncation permanently removes sandstone across boundary (never regenerated)",
            scDown.surfaceCompetence, scUp.surfaceCompetence);

    // Also verify RegionalFieldPatch::stratigraphicUnits respects the non-regenerating erodedWeight >= 0.5
    // truncation guard even at a triple junction where the intact cell is the nearestCell (w=0.45 vs 0.30+0.25),
    // and that MaterialMemoryBlock::stratigraphy preserves truncatedUnitId & truncatedAgeYears.
    int thirdCell = -1;
    for (uint8_t k = 0; k < g.degree[size_t(midCell)]; ++k) {
        const int nb = g.neighbors[size_t(midCell)][k];
        if (nb == downCell) continue;
        for (uint8_t j = 0; j < g.degree[size_t(downCell)]; ++j) {
            if (g.neighbors[size_t(downCell)][j] == nb) { thirdCell = nb; break; }
        }
        if (thirdCell >= 0) break;
    }
    require(thirdCell >= 0, "Gate 3: located shared triple-junction neighbor of midCell and downCell");
    {
        auto& cf3 = p.tectonics.fabric.cells[size_t(thirdCell)];
        tectonics::depositStratigraphicUnit(cf3, {
            .unitId = 301, .lithology = tectonics::StratigraphicLithology::Mudstone,
            .grainClass = tectonics::StratigraphicGrainClass::FelsicFine,
            .depositionAgeYears = 1.0e8f, .thicknessM = 500.0f, .cementation = 0.15f,
        });
        tectonics::depositStratigraphicUnit(cf3, {
            .unitId = 302, .lithology = tectonics::StratigraphicLithology::Sandstone,
            .grainClass = tectonics::StratigraphicGrainClass::FelsicCoarse,
            .depositionAgeYears = 2.0e8f, .thicknessM = 180.0f, .cementation = 0.85f,
        });
        tectonics::erodeStratigraphicColumn(cf3, 260.0);
    }
    const geometry::Vec3 tripleDir = normalized(
        g.centre[size_t(midCell)] * 0.45 + g.centre[size_t(downCell)] * 0.30 + g.centre[size_t(thirdCell)] * 0.25);
    planet::World w{};
    w.planet = p;
    const auto patch = planet::sampleRegionalPatch(w, tripleDir, 50'000.0);
    bool patchHasSandstone = false;
    for (const auto& u : patch.stratigraphicUnits)
        if (u.unitId == 302) patchHasSandstone = true;
    require(!patchHasSandstone && patch.stratigraphicUnits.size() == patch.structural.strataCount,
            "Gate 3: RegionalFieldPatch::stratigraphicUnits enforces non-regenerating erodedWeight >= 0.5 guard",
            double(patch.stratigraphicUnits.size()), double(patch.structural.strataCount));
    require(patch.materialMemory && size_t(downCell) < patch.materialMemory->stratigraphy.size()
                && patch.materialMemory->stratigraphy[size_t(downCell)].truncatedUnitId == 302
                && patch.materialMemory->stratigraphy[size_t(downCell)].truncatedAgeYears > 0.0f,
            "Gate 3: MaterialMemoryBlock::stratigraphy preserves truncatedUnitId and truncatedAgeYears");
}

// 4. Advected fossil fault: identity, location (>500 km drift), throw polarity & orientation survive drift.
void gate4AdvectedFossilFault() {
    auto p = makeContinentPlanet(4, 6414);
    const auto& g = *p.grid;
    const geometry::Vec3 mid0 = normalized(geometry::Vec3{1.0, 0.0, 0.1});
    const geometry::Vec3 north0 = normalized(cross(mid0, normalized(cross(geometry::Vec3{0, 0, 1}, mid0))));
    const geometry::Vec3 east0 = normalized(cross(north0, mid0));
    const double halfArc = 120'000.0 / geometry::PlanetRadius;
    tectonics::AdvectedFault f{};
    f.id = 64001;
    f.pA = normalized(mid0 - north0 * halfArc);
    f.pB = normalized(mid0 + north0 * halfArc);
    f.hangNormal = east0;
    f.cumulativeThrowM = 4200.0f;
    f.cumulativeStrikeSlipM = -1500.0f;
    f.dipRad = 0.55f;
    f.boundary = tectonics::BoundaryClass::Suture;
    f.active = false;
    p.tectonics.fabric.faults.push_back(f);
    tectonics::rebuildFaultIndex(g, p.tectonics.fabric);

    // Drift 560 km eastward via rigid rotation around Z.
    const double driftRad = 560'000.0 / geometry::PlanetRadius;
    const double dtYears = 14.0e6;
    const geometry::Vec3 omega{0.0, 0.0, driftRad / dtYears};
    solidRotationFlux(g, omega, p.lid.velocity);
    tectonics::advectFaults(planet::planetCrustTransportContext(p), dtYears);

    const geometry::Vec3 expectedMid = rotateZ(mid0, driftRad);
    const geometry::Vec3 expectedHang = rotateZ(east0, driftRad);
    const geometry::Vec3 expectedStrike = rotateZ(north0, driftRad);
    const geometry::Vec3 probeHang = normalized(expectedMid + expectedHang * (8'000.0 / geometry::PlanetRadius));
    const geometry::Vec3 probeFoot = normalized(expectedMid - expectedHang * (8'000.0 / geometry::PlanetRadius));

    const auto tCtx = planet::planetTerrainContext(p);
    const auto scHang = terrain::sampleStructuralContract(tCtx, probeHang);
    const auto scFoot = terrain::sampleStructuralContract(tCtx, probeFoot);
    require(scHang.faultId == 64001 && scFoot.faultId == 64001, "Gate 4: advected fossil fault keeps persistent ID after 560 km drift");
    require(scHang.signedEdgeDistanceM > 0.0 && scFoot.signedEdgeDistanceM < 0.0,
            "Gate 4: hanging-wall vs footwall throw polarity preserved across drift",
            scHang.signedEdgeDistanceM, scFoot.signedEdgeDistanceM);
    require(std::abs(dot(scHang.faultStrike, expectedStrike)) > 0.99 && std::abs(scHang.edgeThrowM - 4200.0f) < 1.0f,
            "Gate 4: parallel-transported strike orientation & throw magnitude preserved",
            std::abs(dot(scHang.faultStrike, expectedStrike)), scHang.edgeThrowM);
}

// 5. Multi-region mountain belt / geological object continuity across region boundaries.
void gate5MultiRegionMountainBeltContinuity() {
    auto p = makeContinentPlanet(4, 6415);
    const auto& g = *p.grid;
    // Stamp a continuous 900 km E-W orogenic belt (shared unitId=501 + continuous multi-segment fault).
    const geometry::Vec3 p0 = normalized(geometry::Vec3{1.0, -0.07, 0.05});
    const geometry::Vec3 p1 = normalized(geometry::Vec3{1.0, 0.00, 0.05});
    const geometry::Vec3 p2 = normalized(geometry::Vec3{1.0, 0.07, 0.05});
    for (int i = 0; i < g.cells; ++i) {
        const auto u = g.centre[size_t(i)];
        if (u.x > 0.90 && std::abs(u.y) < 0.25 && std::abs(u.z - 0.05) < 0.20) {
            auto& cf = p.tectonics.fabric.cells[size_t(i)];
            tectonics::depositStratigraphicUnit(cf, {
                .unitId = 501, .lithology = tectonics::StratigraphicLithology::Metamorphic,
                .grainClass = tectonics::StratigraphicGrainClass::FelsicCoarse,
                .depositionAgeYears = 1.5e8f, .thicknessM = 1800.0f, .cementation = 0.90f,
            });
            cf.regime = tectonics::TectonicRegime::CollisionalOrogen;
        }
    }
    const geometry::Vec3 north{0.0, 0.0, 1.0};
    p.tectonics.fabric.faults.push_back({
        .id = 50001, .pA = p0, .pB = p1, .hangNormal = north,
        .cumulativeThrowM = 6000.0f, .dipRad = 0.52f, .boundary = tectonics::BoundaryClass::Suture, .active = true,
    });
    p.tectonics.fabric.faults.push_back({
        .id = 50001, .pA = p1, .pB = p2, .hangNormal = north,
        .cumulativeThrowM = 6000.0f, .dipRad = 0.52f, .boundary = tectonics::BoundaryClass::Suture, .active = true,
    });
    tectonics::rebuildFaultIndex(g, p.tectonics.fabric);

    const auto tCtx = planet::planetTerrainContext(p);
    int distinctCellsVisited = 0;
    int32_t lastCell = -1;
    for (int s = 0; s <= 12; ++s) {
        const double y = -0.06 + 0.12 * (double(s) / 12.0);
        const geometry::Vec3 dir = normalized(geometry::Vec3{1.0, y, 0.052});
        const int32_t cell = grid::locateCellUnit(g, dir);
        if (cell != lastCell) { ++distinctCellsVisited; lastCell = cell; }
        const auto sc = terrain::sampleStructuralContract(tCtx, dir);
        require(sc.faultId == 50001 && sc.strataCount >= 1 && sc.strata[0].unitId == 501
                    && sc.signedEdgeDistanceM > 0.0,
                "Gate 5: shared mountain belt unitId & suture faultId persist across region boundaries", double(s), sc.signedEdgeDistanceM);
    }
    require(distinctCellsVisited >= 3, "Gate 5: transect crossed >= 3 distinct coarse regions", double(distinctCellsVisited));
}

// 6. River & canyon across layers: discharge monotonicity, continuous bed profile, composition + grain-size
//    sediment load, zero double-counting of materialized erosion, and exposed bedrock contacts.
void gate6RiverAndCanyonAcrossLayers() {
    planet::Planet p = planet::evolvePlanet(6416, 0.0, grid::PlanetaryGridSpec{2, 2, 4});
    const auto& g = *p.grid;
    const size_t n = size_t(g.cells);
    p.crust.felsic.assign(n, 0.0);
    p.crust.basalt.assign(n, 0.0);
    p.crust.sediment.assign(n, 0.0);
    p.crust.basaltSediment.assign(n, 0.0);
    p.crust.magmaShare.assign(n, 0.0f);
    p.climate.temperature.assign(n, 290.0f);
    p.climate.precipitation.assign(n, 2.5f);
    p.ocean.seaLevel = 0.0;
    p.ocean.surfaceWater = 1.0e18;
    p.ocean.oceanWet.assign(n, 0);
    p.ocean.oceanMask.assign(n, 0.0f);
    p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
    p.hydrology.freshwaterCellM3.assign(n, 0.0);
    p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
    p.hydrology.landformExchange.assign(n, tectonics::SurfaceExchange{});
    p.hydrology.sedimentBudgetM3.assign(n, hydrology::SedimentClassBudget{});
    p.tectonics.fabric.cells.assign(n, tectonics::CellFabric{});
    for (size_t i = 0; i < n; ++i) {
        const auto u = g.centre[i];
        if (u.x < -0.35) {
            p.ocean.oceanWet[i] = 1;
            p.ocean.oceanMask[i] = 1.0f;
            p.topography.elevation[i] = -2000.0f;
            p.crust.basalt[i] = 7'000.0 * g.area[i];
        } else {
            p.topography.elevation[i] = float(250.0 + 3200.0 * (u.x + 0.35) + 1200.0 * std::abs(u.z));
            p.crust.felsic[i] = 15'000.0 * g.area[i];
            p.crust.basalt[i] = 8'000.0 * g.area[i];
            tectonics::depositStratigraphicUnit(p.tectonics.fabric.cells[i], {
                .unitId = 601, .lithology = tectonics::StratigraphicLithology::Sandstone,
                .grainClass = tectonics::StratigraphicGrainClass::FelsicCoarse,
                .depositionAgeYears = 1.0e8f, .thicknessM = 300.0f, .cementation = 0.8f,
            });
        }
    }
    // Run live fluvial erosion solver to populate composition x grain-size sedimentBudgetM3 & landformExchange.
    {
        auto hctx = planet::planetHydrologyContext(p);
        hydrology::erodeSurface(hctx, 2.0e5, p.hydrology.landformExchange);
    }
    p.time = 16.0e6;
    { auto ctx = planet::planetAdvanceLandformContext(p); geomorphology::advanceLandform(ctx, nullptr, 0.0); }
    require(p.landform && p.landform->channels && !p.landform->channels->cuts.empty(),
            "Gate 6: canyon river channel materialized over layered bedrock");

    // Verify discharge increases monotonically along active drainage reach & mass balance has zero double-counting.
    const auto cols = landform::readRiverTerrain(planet::planetLandformColumnContext(p), nullptr);
    const auto drain = landform::routeLandformChannels(*p.landform->grid, cols, p.landform->relief, nullptr);
    int monotonicLinks = 0;
    for (size_t v = 0; v < drain.reach.size(); ++v) {
        const int32_t d = drain.reach[v].downstream;
        if (d >= 0 && drain.reach[v].dischargeM3Yr > 0.0) {
            require(drain.reach[size_t(d)].dischargeM3Yr + 1e-6 >= drain.reach[v].dischargeM3Yr,
                    "Gate 6: river discharge non-decreasing downstream",
                    drain.reach[v].dischargeM3Yr, drain.reach[size_t(d)].dischargeM3Yr);
            ++monotonicLinks;
        }
    }
    const auto cutByOwner = channels::channelCutBulkByOwner(g, *p.landform->channels);
    double totalCut = 0.0, reliefSum = 0.0, totalSedClass = 0.0, coarseSum = 0.0, fineSum = 0.0;
    for (const auto& c : cutByOwner) for (int l = 0; l < 4; ++l) totalCut += c[size_t(l)];
    for (size_t v = 0; v < p.landform->grid->centre.size(); ++v)
        for (int l = 0; l < 4; ++l)
            reliefSum += double(p.landform->relief[v][size_t(l)]) * p.landform->grid->area[v];
    for (const auto& sb : p.hydrology.sedimentBudgetM3) {
        totalSedClass += sb.totalM3();
        coarseSum += sb.volumeM3[0] + sb.volumeM3[2];
        fineSum += sb.volumeM3[1] + sb.volumeM3[3];
    }
    const int landCell = grid::locateCellUnit(g, {1.0, 0.0, 0.0});
    const auto sc = terrain::sampleStructuralContract(planet::planetTerrainContext(p), g.centre[size_t(landCell)]);
    require(monotonicLinks > 100 && totalCut > 1.0e8 && std::abs(reliefSum - totalCut) <= 1.0e-4 * totalCut
                && totalSedClass > 1.0e8 && coarseSum > 0.0 && fineSum > 0.0 && sc.strataCount == 1,
            "Gate 6: live river/canyon discharge, zero double-erosion, grain-size budget, & bedrock contact verified",
            totalSedClass, totalCut);

    // 6b. Clear-water marine outlet must record mouthDischargeM3Yr > 0 even when sediment == 0.
    {
        auto g2 = std::make_shared<grid::IcoGrid>();
        g2->cells = 2;
        g2->area = {1.0e10, 1.0e10};
        g2->degree = {1, 1};
        g2->neighbors = {{{1}}, {{0}}};
        g2->cellEdges = {{{0}}, {{0}}};
        g2->edges = {{.left = 0, .right = 1, .length = 100'000.0, .distance = 100'000.0}};
        g2->centre = {{1.0, 0.0, 0.0}, {0.99, 0.14106735979665885, 0.0}};
        g2->meanSpacing = 100'000.0;
        planet::Planet cw{};
        cw.grid = g2;
        cw.ocean.seaLevel = 0.0;
        cw.ocean.surfaceWater = 1.0e15;
        cw.ocean.salinity = 35.0;
        cw.ocean.oceanWet = {0, 1};
        cw.topography.elevation = {50.0f, -200.0f};
        cw.climate.temperature = {290.0f, 290.0f};
        cw.climate.precipitation = {2.0f, 0.0f};
        cw.crust.felsic = {0.0, 0.0};
        cw.crust.basalt = {0.0, 0.0};
        cw.crust.sediment = {0.0, 0.0};
        cw.crust.basaltSediment = {0.0, 0.0};
        cw.hydrology.freshwaterLevel = {ocean::DryWaterLevel, ocean::DryWaterLevel};
        cw.hydrology.freshwaterCellM3 = {0.0, 0.0};
        cw.hydrology.riverDischarge.assign(2, 0.0f);
        cw.hydrology.riverLevel.assign(2, 0.0f);
        std::vector<tectonics::SurfaceExchange> cwEx(2);
        {
            auto hctx = planet::planetHydrologyContext(cw);
            hydrology::erodeSurface(hctx, 1.0e5, cwEx);
        }
        require(cw.crust.sediment[1] == 0.0 && cw.crust.basaltSediment[1] == 0.0
                    && cw.hydrology.mouthDischargeM3Yr.size() == 2 && cw.hydrology.mouthDischargeM3Yr[1] > 1.0e9,
                "Gate 6b: clear-water marine outlet records mouthDischargeM3Yr > 0 with zero sediment",
                cw.hydrology.mouthDischargeM3Yr.size() == 2 ? cw.hydrology.mouthDischargeM3Yr[1] : 0.0);
        const auto crossings = planet::buildPlanetRiverCrossings(cw, 1);
        bool foundClearOutlet = false;
        for (const auto& c : *crossings)
            if (c.reachId == 2 && c.isMarineOutlet && c.dischargeM3Yr == cw.hydrology.mouthDischargeM3Yr[1])
                foundClearOutlet = true;
        require(foundClearOutlet, "Gate 6b: RiverCrossingContract exposes clear-water marine outlet");
    }

    // 6c. 4-class Ferguson & Church (2004) Eq. 4 differential grain-size sorting along a 6-cell
    //     mountain-to-sea transect: gravel settles upstream before sand, silt, and clay, with
    //     exact mass conservation (< 1e-13) and 1-vs-4 worker bit-exactness.
    {
        auto gt = std::make_shared<grid::IcoGrid>();
        gt->cells = 6;
        gt->area = {2.0e10, 2.0e10, 2.0e10, 2.0e10, 2.0e10, 2.0e10};
        gt->degree = {1, 2, 2, 2, 2, 1};
        gt->neighbors = {{{1}}, {{0, 2}}, {{1, 3}}, {{2, 4}}, {{3, 5}}, {{4}}};
        gt->cellEdges = {{{0}}, {{0, 1}}, {{1, 2}}, {{2, 3}}, {{3, 4}}, {{4}}};
        gt->edges = {
            {.left = 0, .right = 1, .length = 120'000.0, .distance = 120'000.0},
            {.left = 1, .right = 2, .length = 120'000.0, .distance = 120'000.0},
            {.left = 2, .right = 3, .length = 120'000.0, .distance = 120'000.0},
            {.left = 3, .right = 4, .length = 120'000.0, .distance = 120'000.0},
            {.left = 4, .right = 5, .length = 120'000.0, .distance = 120'000.0},
        };
        gt->meanSpacing = 120'000.0;
        planet::Planet tr{};
        tr.grid = gt;
        tr.ocean.seaLevel = 0.0;
        tr.ocean.surfaceWater = 1.0e16;
        tr.ocean.salinity = 35.0;
        tr.ocean.oceanWet = {0, 0, 0, 0, 0, 1};
        tr.topography.elevation = {2600.0f, 1500.0f, 650.0f, 180.0f, 25.0f, -300.0f};
        tr.climate.temperature = {285.0f, 288.0f, 290.0f, 292.0f, 293.0f, 293.0f};
        tr.climate.precipitation = {2.5f, 0.8f, 0.5f, 0.4f, 0.3f, 0.0f};
        tr.crust.felsic = {20'000.0 * gt->area[0], 0.0, 0.0, 0.0, 0.0, 0.0};
        tr.crust.basalt.assign(6, 0.0);
        tr.crust.sediment.assign(6, 0.0);
        tr.crust.basaltSediment.assign(6, 0.0);
        tr.hydrology.freshwaterLevel.assign(6, ocean::DryWaterLevel);
        tr.hydrology.freshwaterCellM3.assign(6, 0.0);
        tr.hydrology.riverDischarge.assign(6, 0.0f);
        tr.hydrology.riverLevel.assign(6, 0.0f);
        const double initialFelsic = tr.crust.felsic[0];
        std::vector<tectonics::SurfaceExchange> trEx(6);
        {
            auto hctx = planet::planetHydrologyContext(tr);
            hydrology::erodeSurface(hctx, 1.0e5, trEx);
        }
        const auto& wsDep = hydrology::detail::riverWorkspace().depositedLoad;
        require(wsDep.size() == 6, "Gate 6c: workspace records per-cell 4-class deposition");
        double totalDepF = 0.0, totalBudgetF = 0.0, totalExDepF = 0.0;
        std::array<double, 4> classSum{}, classPos{};
        for (size_t i = 0; i < 6; ++i) {
            totalDepF += tr.crust.sediment[i];
            totalBudgetF += tr.hydrology.sedimentBudgetM3[i].totalFelsicM3();
            totalExDepF += trEx[i].depositedM3[0];
            require(std::abs(tr.hydrology.sedimentBudgetM3[i].totalFelsicM3() - trEx[i].depositedM3[0])
                        <= 1.0e-13 * std::max(1.0, trEx[i].depositedM3[0]),
                    "Gate 6c: per-cell sedimentBudgetM3 matches exact deposited exchange");
            for (size_t c = 0; c < 4; ++c) {
                classSum[c] += wsDep[i].felsic[c];
                classPos[c] += double(i) * wsDep[i].felsic[c];
            }
        }
        const double removedF = initialFelsic - tr.crust.felsic[0];
        require(removedF > 1.0e10
                    && std::abs(totalDepF - removedF) / removedF < 1.0e-13
                    && std::abs(totalBudgetF - removedF) / removedF < 1.0e-13
                    && std::abs(totalExDepF - removedF) / removedF < 1.0e-13,
                "Gate 6c: 4-class fluvial transport conserves total sediment mass to < 1e-13",
                std::abs(totalBudgetF - removedF) / std::max(1.0, removedF));
        std::array<double, 4> meanReach{};
        for (size_t c = 0; c < 4; ++c) {
            require(classSum[c] > 0.0, "Gate 6c: every grain class has positive transported mass");
            meanReach[c] = classPos[c] / classSum[c];
        }
        // Strict downstream fining: gravel settles farthest upstream, then sand, then silt, then clay.
        require(meanReach[hydrology::detail::GrainGravel] < meanReach[hydrology::detail::GrainSand]
                    && meanReach[hydrology::detail::GrainSand] < meanReach[hydrology::detail::GrainSilt]
                    && meanReach[hydrology::detail::GrainSilt] < meanReach[hydrology::detail::GrainClay],
                "Gate 6c: Ferguson & Church (2004) Eq. 4 sorts gravel < sand < silt < clay downstream",
                meanReach[hydrology::detail::GrainGravel], meanReach[hydrology::detail::GrainClay]);
        const double upCoarseShare = tr.hydrology.sedimentBudgetM3[0].volumeM3[0]
            / std::max(1.0, tr.hydrology.sedimentBudgetM3[0].totalFelsicM3());
        const double seaCoarseShare = tr.hydrology.sedimentBudgetM3[5].volumeM3[0]
            / std::max(1.0, tr.hydrology.sedimentBudgetM3[5].totalFelsicM3());
        require(upCoarseShare > seaCoarseShare + 0.15,
                "Gate 6c: published sedimentBudgetM3 is coarse-enriched upstream and fine-enriched at sea",
                upCoarseShare, seaCoarseShare);

        // 1-vs-4 worker bit-exactness of full planet step with 4-class fluvial transport & marine outlets.
        core::Workers w1(1), w4(4);
        const auto p1 = planet::seekPlanet(p, p.time + 2.0e5, &w1);
        const auto p4 = planet::seekPlanet(p, p.time + 2.0e5, &w4);
        require(p1.hydrology.mouthDischargeM3Yr == p4.hydrology.mouthDischargeM3Yr
                    && p1.hydrology.sedimentBudgetM3 == p4.hydrology.sedimentBudgetM3
                    && p1.hydrology.downstreamCell == p4.hydrology.downstreamCell
                    && p1.hydrology.transportedSedimentM3 == p4.hydrology.transportedSedimentM3
                    && p1.crust.surfaceGrainShares == p4.crust.surfaceGrainShares
                    && p1.crust.basaltSurfaceGrainShares == p4.crust.basaltSurfaceGrainShares,
                "Gate 6c: 4-class sediment budgets, transported flux, downstreamCell, and felsic/basalt grain shares are bit-exact 1 vs 4 workers");

        // 6d. Persistent 4-class surface grain-size memory across re-entrainment steps:
        //     Verify both persisted surfaceGrainShares from Step 1 (coarse upstream vs fine downstream)
        //     AND pure gravel vs pure clay (and sedimentBudgetM3 fallback from rivers.cpp sortedCover).
        require(tr.crust.surfaceGrainShares.size() == 6,
                "Gate 6d: erodeSurface populates persistent 4-class crust.surfaceGrainShares");
        const auto& upShares = tr.crust.surfaceGrainShares[0];
        const auto& seaShares = tr.crust.surfaceGrainShares[5];
        const double upSum = double(upShares[0]) + double(upShares[1]) + double(upShares[2]) + double(upShares[3]);
        const double seaSum = double(seaShares[0]) + double(seaShares[1]) + double(seaShares[2]) + double(seaShares[3]);
        require(std::abs(upSum - 1.0) < 1.0e-5 && std::abs(seaSum - 1.0) < 1.0e-5
                    && (upShares[2] + upShares[3]) > (seaShares[2] + seaShares[3]) + 0.15f,
                "Gate 6d: persisted surfaceGrainShares is normalized and coarser upstream than at marine shelf",
                double(upShares[2] + upShares[3]), double(seaShares[2] + seaShares[3]));
        // Re-entrain persisted upstream vs persisted downstream cover under identical hydraulic conditions.
        tr.crust.felsic.assign(6, 0.0);
        tr.crust.sediment[0] = 1.0e14;
        tr.crust.sediment[5] = 1.0e14;
        tr.ocean.oceanWet[5] = 0;
        tr.topography.elevation[5] = 1200.0f;
        {
            auto hctx = planet::planetHydrologyContext(tr);
            const auto reUp = hydrology::detail::entrainRiverBed(hctx, 0, 1200.0, 100'000.0, 1.0e10, 0.0, 1.0e5, nullptr).load;
            const auto reSea = hydrology::detail::entrainRiverBed(hctx, 5, 1200.0, 100'000.0, 1.0e10, 0.0, 1.0e5, nullptr).load;
            const double reUpCoarse = reUp.felsicCoarse() / std::max(1.0, reUp.totalFelsic());
            const double reSeaCoarse = reSea.felsicCoarse() / std::max(1.0, reSea.totalFelsic());
            require(reUpCoarse > reSeaCoarse + 0.15,
                    "Gate 6d: step-2 re-entrainment retains distinct upstream-coarse vs downstream-fine grain composition",
                    reUpCoarse, reSeaCoarse);
        }
        // Pure coarse vs pure fine fallback (rivers.cpp sortedCover regression) + direct 4-class gravel vs clay.
        {
            planet::Planet coarseP = tr;
            coarseP.crust.surfaceGrainShares.clear();
            coarseP.hydrology.sedimentBudgetM3.assign(6, {});
            coarseP.hydrology.sedimentBudgetM3[0].volumeM3 = {1.0e14, 0.0, 0.0, 0.0};
            planet::Planet fineP = coarseP;
            fineP.hydrology.sedimentBudgetM3[0].volumeM3 = {0.0, 1.0e14, 0.0, 0.0};
            auto hc = planet::planetHydrologyContext(coarseP);
            auto hf = planet::planetHydrologyContext(fineP);
            const auto scLoad = hydrology::detail::entrainRiverBed(hc, 0, 1200.0, 100'000.0, 1.0e10, 0.0, 1.0e5, nullptr).load;
            const auto sfLoad = hydrology::detail::entrainRiverBed(hf, 0, 1200.0, 100'000.0, 1.0e10, 0.0, 1.0e5, nullptr).load;
            require(scLoad.felsicCoarse() > 1.0e11 && scLoad.felsicFine() == 0.0
                        && sfLoad.felsicFine() > 1.0e11 && sfLoad.felsicCoarse() == 0.0
                        && scLoad.felsic != sfLoad.felsic,
                    "Gate 6d: re-entraining 100% coarse vs 100% fine cover produces distinct grain-class loads",
                    scLoad.felsicCoarse(), sfLoad.felsicFine());
            // Direct 4-class Wentworth persistence: pure gravel vs pure clay.
            coarseP.crust.surfaceGrainShares.assign(6, {});
            coarseP.crust.surfaceGrainShares[0] = {0.0f, 0.0f, 0.0f, 1.0f};
            fineP.crust.surfaceGrainShares.assign(6, {});
            fineP.crust.surfaceGrainShares[0] = {1.0f, 0.0f, 0.0f, 0.0f};
            const auto gLoad = hydrology::detail::entrainRiverBed(hc, 0, 1200.0, 100'000.0, 1.0e10, 0.0, 1.0e5, nullptr).load;
            const auto cLoad = hydrology::detail::entrainRiverBed(hf, 0, 1200.0, 100'000.0, 1.0e10, 0.0, 1.0e5, nullptr).load;
            require(gLoad.felsic[hydrology::detail::GrainGravel] > 1.0e11
                        && gLoad.felsic[hydrology::detail::GrainClay] == 0.0
                        && cLoad.felsic[hydrology::detail::GrainClay] > 1.0e11
                        && cLoad.felsic[hydrology::detail::GrainGravel] == 0.0,
                    "Gate 6d: pure gravel vs pure clay surfaceGrainShares re-entrain with exact Wentworth class fidelity");

            // Separate felsic vs basalt 4-class histograms (repro of rivers.cpp sortedComposition):
            // pure felsic gravel + pure basalt clay must NEVER cross-contaminate into felsic clay or basalt gravel.
            planet::Planet mixP = tr;
            mixP.crust.felsic.assign(6, 0.0);
            mixP.crust.basalt.assign(6, 0.0);
            mixP.crust.sediment.assign(6, 0.0);
            mixP.crust.basaltSediment.assign(6, 0.0);
            mixP.crust.surfaceGrainShares.clear();
            mixP.crust.basaltSurfaceGrainShares.clear();
            auto hMix = planet::planetHydrologyContext(mixP);
            hydrology::detail::SedimentLoad mixed{};
            mixed.felsic[hydrology::detail::GrainGravel] = 1.0e14;
            mixed.basalt[hydrology::detail::GrainClay] = 1.0e14;
            hydrology::detail::RiverWorkspace mixWs{};
            mixWs.depositedLoad.resize(6);
            hydrology::detail::depositRiverLoad(hMix, mixWs, 0, 1, mixed, {});
            const auto mixCut = hydrology::detail::entrainRiverBed(hMix, 0, 1200.0, 100'000.0, 1.0e10, 0.0, 1.0e5, nullptr).load;
            require(mixCut.felsic[hydrology::detail::GrainGravel] > 1.0e11
                        && mixCut.felsic[hydrology::detail::GrainClay] == 0.0
                        && mixCut.basalt[hydrology::detail::GrainClay] > 1.0e11
                        && mixCut.basalt[hydrology::detail::GrainGravel] == 0.0,
                    "Gate 6d: separate felsic/basalt 4-class grain histograms prevent cross-composition contamination",
                    mixCut.felsic[hydrology::detail::GrainClay], mixCut.basalt[hydrology::detail::GrainGravel]);
        }

        // 6e. Authoritative downstreamCell and transportedSedimentM3 on HydrologyBudgetState
        //     (repro of rivers.cpp coastal mouth flux vs local deposit & dry endorheic topology).
        {
            auto g3 = std::make_shared<grid::IcoGrid>();
            g3->cells = 3;
            g3->area = {1.0e10, 1.0e10, 1.0e10};
            g3->degree = {1, 2, 1};
            g3->neighbors = {{{1}}, {{0, 2}}, {{1}}};
            g3->cellEdges = {{{0}}, {{0, 1}}, {{1}}};
            g3->edges = {
                {.left = 0, .right = 1, .length = 100'000.0, .distance = 100'000.0},
                {.left = 1, .right = 2, .length = 100'000.0, .distance = 100'000.0},
            };
            g3->meanSpacing = 100'000.0;
            planet::Planet c3{};
            c3.grid = g3;
            c3.ocean.seaLevel = 0.0;
            c3.ocean.surfaceWater = 1.0e15;
            c3.ocean.salinity = 35.0;
            c3.ocean.oceanWet = {0, 1, 1};
            c3.topography.elevation = {1200.0f, -0.01f, -2000.0f};
            c3.climate.temperature = {290.0f, 290.0f, 290.0f};
            c3.climate.precipitation = {2.0f, 0.0f, 0.0f};
            c3.crust.felsic = {1.0e14, 0.0, 0.0};
            c3.crust.basalt.assign(3, 0.0);
            c3.crust.sediment.assign(3, 0.0);
            c3.crust.basaltSediment.assign(3, 0.0);
            c3.hydrology.freshwaterLevel.assign(3, ocean::DryWaterLevel);
            c3.hydrology.freshwaterCellM3.assign(3, 0.0);
            std::array<tectonics::SurfaceExchange, 3> ex3{};
            {
                auto hctx = planet::planetHydrologyContext(c3);
                hydrology::erodeSurface(hctx, 1.0e5, ex3);
            }
            const auto& ws3 = hydrology::detail::riverWorkspace();
            const double mouthLoad = ws3.marineMouthLoad[1].total();
            require(c3.hydrology.downstreamCell == std::vector<int32_t>({1, -1, -1})
                        && c3.hydrology.transportedSedimentM3.size() == 3
                        && std::abs(c3.hydrology.transportedSedimentM3[0].totalM3() - mouthLoad) <= 1.0e-12 * mouthLoad
                        && std::abs(c3.hydrology.transportedSedimentM3[1].totalM3() - mouthLoad) <= 1.0e-12 * mouthLoad
                        && c3.hydrology.transportedSedimentM3[2].totalM3() == 0.0
                        && c3.hydrology.transportedSedimentM3[1].totalM3() > c3.hydrology.sedimentBudgetM3[1].totalM3() + 1.0e10,
                    "Gate 6e: HydrologyBudgetState publishes authoritative downstreamCell and transportedSedimentM3 distinct from deposited sedimentBudgetM3",
                    c3.hydrology.transportedSedimentM3.size() == 3 ? c3.hydrology.transportedSedimentM3[1].totalM3() : 0.0,
                    mouthLoad);

            // Endorheic dry topology: routeWater publishes exact downstreamCell {1, 2, -1}.
            planet::Planet d3 = c3;
            d3.ocean.seaLevel = ocean::DryWaterLevel;
            d3.ocean.oceanWet = {0, 0, 0};
            d3.ocean.marineSourceCell = 2;
            d3.topography.elevation = {0.0f, 100.0f, 10.0f};
            d3.climate.precipitation = {2.0f, 2.0f, 2.0f};
            d3.hydrology.freshwaterLevel[2] = 11.0;
            d3.hydrology.freshwaterCellM3[2] = g3->area[2];
            auto hdry = planet::planetHydrologyContext(d3);
            const auto actualDry = hydrology::detail::routeWater(hdry, 0.0);
            require(d3.hydrology.downstreamCell == actualDry.downstream
                        && d3.hydrology.downstreamCell == std::vector<int32_t>({1, 2, -1}),
                    "Gate 6e: HydrologyBudgetState::downstreamCell matches authoritative endorheic Priority-Flood route");

            // Coastline retreat + zero-dt publication consistency (repro of rivers.cpp stalePublishedRoute):
            // retreating seaLevel from 0 to -1000 and calling erodeSurface(ctx, 0.0) must move marine outlet
            // from newly dry cell 1 to wet cell 2 and clear stale transportedSedimentM3 on changed reaches.
            planet::Planet ret = c3;
            ret.ocean.seaLevel = -1000.0;
            ret.ocean.oceanWet = {0, 0, 1};
            ret.climate.precipitation = {2.0f, 2.0f, 0.0f};
            {
                auto hret = planet::planetHydrologyContext(ret);
                hydrology::erodeSurface(hret, 0.0, {});
            }
            require(ret.hydrology.downstreamCell == std::vector<int32_t>({1, 2, -1})
                        && ret.hydrology.mouthDischargeM3Yr.size() == 3
                        && ret.hydrology.mouthDischargeM3Yr[0] == 0.0
                        && ret.hydrology.mouthDischargeM3Yr[1] == 0.0
                        && ret.hydrology.mouthDischargeM3Yr[2] > 1.0e10
                        && ret.hydrology.transportedSedimentM3.size() == 3
                        && ret.hydrology.transportedSedimentM3[1].totalM3() == 0.0,
                    "Gate 6e: zero-dt erodeSurface after coastline retreat updates mouthDischargeM3Yr and clears stale sediment",
                    ret.hydrology.mouthDischargeM3Yr.size() == 3 ? ret.hydrology.mouthDischargeM3Yr[1] : -1.0,
                    ret.hydrology.mouthDischargeM3Yr.size() == 3 ? ret.hydrology.mouthDischargeM3Yr[2] : -1.0);
        }

        // 6f. Multi-inlet Brune (1953) open lake sediment routing invariance & exact mass conservation:
        //     a 2-cell open lake {2 (outlet), 3 (non-outlet wet member)} spilling over sill 1 to ocean 0.
        //     Moving the river inlet from outlet cell 2 to non-outlet wet cell 3 (or splitting across both)
        //     must yield identical Brune clay passage (~55% at V/Q = 0.01 yr) and <1e-13 mass error.
        {
            struct LakeRun {
                double incomingClay{};
                double outletClay{};
                double lakeDep2{};
                double lakeDep3{};
                double totalErodedF{};
                double totalDepositedF{};
                double lakeVol{};
                double outletQ{};
                double expectedBrune{};
            };
            const auto runLake = [](int mode) -> LakeRun {
                // mode 0: single inlet -> outlet cell 2
                // mode 1: single inlet -> non-outlet wet lake cell 3
                // mode 2: two equal inlets -> cell 2 AND cell 3 (multi-inlet)
                const bool split = (mode == 2);
                auto g = std::make_shared<grid::IcoGrid>();
                const size_t n = split ? 6 : 5;
                g->cells = int32_t(n);
                g->meanSpacing = 100'000.0;
                // Lake cells 2 & 3: 1 m deep x 1e8 m² each -> total lake V = 2e8 m³.
                // Highland inlet(s) deliver ~2.0e10 m³/yr -> V / Q ≈ 0.01 yr -> Brune clay pass ≈ 0.54955.
                const double inletArea = split ? 5.0e9 : 1.0e10;
                g->area = split
                    ? std::vector<double>{1.0e10, 1.0e10, 1.0e8, 1.0e8, inletArea, inletArea}
                    : std::vector<double>{1.0e10, 1.0e10, 1.0e8, 1.0e8, inletArea};
                g->degree.assign(n, 0);
                g->neighbors.assign(n, {});
                g->cellEdges.assign(n, {});
                const auto addEdge = [&](int32_t a, int32_t b) {
                    const int32_t ei = int32_t(g->edges.size());
                    g->edges.push_back({.left = a, .right = b, .length = 100'000.0, .distance = 100'000.0});
                    g->neighbors[size_t(a)][g->degree[size_t(a)]] = b;
                    g->cellEdges[size_t(a)][g->degree[size_t(a)]++] = ei;
                    g->neighbors[size_t(b)][g->degree[size_t(b)]] = a;
                    g->cellEdges[size_t(b)][g->degree[size_t(b)]++] = ei;
                };
                addEdge(0, 1);
                addEdge(1, 2);
                addEdge(2, 3);
                if (mode == 0) addEdge(2, 4);
                else if (mode == 1) addEdge(3, 4);
                else { addEdge(2, 4); addEdge(3, 5); }

                planet::Planet p{};
                p.grid = g;
                p.ocean.seaLevel = 0.0;
                p.ocean.surfaceWater = 1.0e16;
                p.ocean.salinity = 35.0;
                p.ocean.oceanWet.assign(n, 0);
                p.ocean.oceanWet[0] = 1;
                p.topography.elevation = split
                    ? std::vector<float>{-1000.0f, 100.0f, 99.0f, 99.0f, 200.0f, 200.0f}
                    : std::vector<float>{-1000.0f, 100.0f, 99.0f, 99.0f, 200.0f};
                p.climate.temperature.assign(n, 274.15f); // 1 C -> low evaporation
                p.climate.precipitation.assign(n, 0.0f);
                p.climate.precipitation[4] = 2.38f; // runoffOf(2.38, 1C) ≈ 2.00 m/yr -> Q ≈ 2.0e10 m³/yr
                if (split) p.climate.precipitation[5] = 2.38f;
                p.crust.felsic.assign(n, 0.0);
                p.crust.basalt.assign(n, 0.0);
                p.crust.sediment.assign(n, 0.0);
                p.crust.basaltSediment.assign(n, 0.0);
                p.crust.surfaceGrainShares.assign(n, {1.0f, 0.0f, 0.0f, 0.0f}); // 100% clay cover
                p.crust.sediment[4] = 1.0e8 * (split ? 0.5 : 1.0); // < 0.5 * lakeVol so Brune never saturates basin
                if (split) p.crust.sediment[5] = 1.0e8 * 0.5;
                const double beforeF = std::accumulate(p.crust.sediment.begin(), p.crust.sediment.end(), 0.0);
                p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
                p.hydrology.freshwaterCellM3.assign(n, 0.0);
                p.hydrology.freshwaterLevel[2] = 100.0; p.hydrology.freshwaterCellM3[2] = 1.0e8;
                p.hydrology.freshwaterLevel[3] = 100.0; p.hydrology.freshwaterCellM3[3] = 1.0e8;

                std::vector<tectonics::SurfaceExchange> ex(n);
                {
                    auto hctx = planet::planetHydrologyContext(p);
                    hydrology::erodeSurface(hctx, 1000.0, ex);
                }
                const double afterF = std::accumulate(p.crust.sediment.begin(), p.crust.sediment.end(), 0.0);
                const auto& ws = hydrology::detail::riverWorkspace();
                double erF = 0.0, depF = 0.0;
                for (size_t i = 0; i < n; ++i) {
                    erF += ex[i].removedM3[2];
                    depF += ex[i].depositedM3[0];
                }
                require(std::abs(afterF - beforeF) <= 1.0e-15 * beforeF,
                        "Gate 6f: global crust.sediment stock conserved to <1e-15",
                        afterF - beforeF, beforeF);
                const double incomingClay = ws.transportedLoad[4].felsic[hydrology::detail::GrainClay]
                    + (split ? ws.transportedLoad[5].felsic[hydrology::detail::GrainClay] : 0.0);
                const double lakeVol = ws.flow.lakeVolumeM3[2];
                const double q = ws.flow.discharge[2];
                const double tau = lakeVol / q;
                return {
                    incomingClay,
                    ws.transportedLoad[2].felsic[hydrology::detail::GrainClay],
                    ex[2].depositedM3[0],
                    ex[3].depositedM3[0],
                    erF, depF, lakeVol, q,
                    (0.012 + 0.02 * tau) / (0.012 + 1.02 * tau),
                };
            };

            const auto rOutlet = runLake(0);
            const auto rMember = runLake(1);
            const auto rMulti = runLake(2);
            const double passOutlet = rOutlet.outletClay / rOutlet.incomingClay;
            const double passMember = rMember.outletClay / rMember.incomingClay;
            const double passMulti = rMulti.outletClay / rMulti.incomingClay;
            require(rOutlet.incomingClay > 0.0 && std::abs(rOutlet.lakeVol / rOutlet.outletQ - 0.01) < 0.001,
                    "Gate 6f: multi-cell open lake achieves V/Q ≈ 0.01 yr",
                    rOutlet.lakeVol / rOutlet.outletQ, rOutlet.incomingClay);
            require(std::abs(passOutlet - rOutlet.expectedBrune) <= 1.0e-13
                        && std::abs(passOutlet - 0.55) < 0.02
                        && std::abs(passMember - rMember.expectedBrune) <= 1.0e-13
                        && std::abs(passMulti - rMulti.expectedBrune) <= 1.0e-13,
                    "Gate 6f: Brune (1953) clay passage matches (0.012+0.02*tau)/(0.012+1.02*tau) (~55%) for outlet, member, and multi-inlet",
                    passOutlet, rOutlet.expectedBrune);
            require(std::abs(rOutlet.outletClay - rMember.outletClay) <= 1.0e-13 * rOutlet.outletClay
                        && std::abs((rOutlet.lakeDep2 + rOutlet.lakeDep3) - (rMember.lakeDep2 + rMember.lakeDep3))
                            <= 1.0e-13 * (rOutlet.lakeDep2 + rOutlet.lakeDep3),
                    "Gate 6f: moving river inlet from outlet cell 2 to non-outlet wet cell 3 yields identical clay passage & total lake deposit",
                    rOutlet.outletClay, rMember.outletClay);
            require(std::abs(rOutlet.totalErodedF - rOutlet.totalDepositedF) <= 1.0e-13 * rOutlet.totalErodedF
                        && std::abs(rMember.totalErodedF - rMember.totalDepositedF) <= 1.0e-13 * rMember.totalErodedF
                        && std::abs(rMulti.totalErodedF - rMulti.totalDepositedF) <= 1.0e-13 * rMulti.totalErodedF,
                    "Gate 6f: exact sediment mass conservation (<1e-13) across all lake inlet configurations",
                    std::abs(rMember.totalErodedF - rMember.totalDepositedF) / rMember.totalErodedF,
                    std::abs(rMulti.totalErodedF - rMulti.totalDepositedF) / rMulti.totalErodedF);
        }
    }
}

// 7. Fjord at fixed sea level: sub-cell coastline preserves allocated V_water(H) and marine connectivity.
void gate7FjordVolumetricCoastline() {
    const auto coarse = grid::cachedIcoGrid(3);
    const auto detail = grid::makeDetailGrid(coarse, 5);
    const int owner = grid::locateCellUnit(*coarse, normalized(geometry::Vec3{1.0, 0.0, 0.0}));
    const int oceanNbr = coarse->neighbors[size_t(owner)][0];
    std::vector<uint8_t> coarseWet(size_t(coarse->cells), 0);
    coarseWet[size_t(oceanNbr)] = 1;

    const size_t nv = detail->centre.size();
    std::vector<landform::LandformColumn> cols(nv);
    std::vector<landform::LandformLayers> relief(nv, landform::LandformLayers{});
    const double seaLevel = 0.0;
    const geometry::Vec3 seaDir = normalized(coarse->centre[size_t(oceanNbr)] - coarse->centre[size_t(owner)]);
    for (size_t v = 0; v < nv; ++v) {
        const int ow = detail->anchors[v].owner;
        cols[v].solid = true;
        cols[v].base = {5000.0f, 3000.0f, 100.0f, 50.0f};
        if (ow == oceanNbr) {
            cols[v].ground = -200.0f;
            cols[v].submerged = true;
        } else if (ow == owner) {
            const double proj = dot(detail->centre[v] - coarse->centre[size_t(owner)], seaDir);
            cols[v].ground = float(proj > 0.0 ? -40.0 : 120.0);
            cols[v].coastalMarine = true;
            cols[v].submerged = false;
        } else {
            cols[v].ground = 300.0f;
        }
    }
    const auto owned = landform::ownedVertices(*detail, owner);
    const double vAllocBefore = landform::volumetricMarineWaterM3(*detail, owned, cols, relief, seaLevel);
    require(vAllocBefore > 1.0e9, "Gate 7: coastal cell starts with positive allocated marine water volume", vAllocBefore);

    // Carve a deep fjord embayment into the landward side + uplift headland on the opposite flank.
    for (int32_t v : owned) {
        const double proj = dot(detail->centre[size_t(v)] - coarse->centre[size_t(owner)], seaDir);
        relief[size_t(v)][0] = float(proj > -0.01 ? -110.0 : 95.0);
    }
    landform::projectCoastalVolumetricEquilibrium(*detail, owner, seaLevel, cols, relief, {}, coarseWet);
    const double vAllocAfter = landform::volumetricMarineWaterM3(*detail, owned, cols, relief, seaLevel);
    const bool connected = landform::marineSubmergedConnected(*detail, owned, cols, relief, seaLevel, coarseWet);
    double netRock = 0.0;
    for (int32_t v : owned) netRock += double(relief[size_t(v)][0]) * detail->area[size_t(v)];
    const double volRelErr = std::abs(vAllocAfter - vAllocBefore) / vAllocBefore;
    require(volRelErr < 1.0e-4 && std::abs(netRock) < 1.0e6 && connected,
            "Gate 7: fjord preserves V_water(H), rock volume, and marine connectivity at fixed sea level",
            volRelErr, netRock);
}

// 8. Ancient glaciation memory: occupancy, flux, AND paleoglacial ice-flow direction survive complete meltdown + checkpoint.
void gate8AncientGlaciationMemory() {
    auto p = makeContinentPlanet(3, 6418);
    const auto& g = *p.grid;
    const size_t n = size_t(g.cells);
    p.ocean.seaLevel = -5000.0;
    p.ocean.surfaceWater = 1.0e18;
    p.ocean.oceanWet.assign(n, 0);
    p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
    p.climate.precipitation.assign(n, 1.5f);
    p.climate.temperature.assign(n, 245.0f);
    p.climate.surfaceKelvin = 245.0;
    p.state.co2Bar = 0.0003;
    p.state.oxygenBar = 0.21;
    p.ledger.iceSheetWater = 0.0;
    p.ice.thicknessM.assign(n, 0.0f);
    p.ice.giaEffectiveLoadM.assign(n, 0.0f);
    p.ice.occupancyYears.assign(n, 0.0f);
    p.ice.fluxIntegralM2.assign(n, 0.0f);
    p.ice.flowFluxVecM2.assign(n, geometry::Vec3{});

    // High polar dome sloping southward so ice flows strictly equatorward (-z tangent).
    for (size_t i = 0; i < n; ++i) {
        p.topography.elevation[i] = float(200.0 + 3200.0 * std::max(0.0, g.centre[i].z));
        if (g.centre[i].z > 0.78) p.ice.thicknessM[i] = 1800.0f;
    }
    for (size_t i = 0; i < n; ++i)
        p.ledger.iceSheetWater += double(p.ice.thicknessM[i]) * g.area[i] * (917.0 / 1000.0);

    auto makeGlacCtx = [&]() -> glaciology::GlaciologyContext {
        return {
            .grid = g, .elevation = p.topography.elevation, .mantleTemp = {},
            .geotherm = p.crust.geotherm, .precipitation = p.climate.precipitation,
            .temperature = p.climate.temperature, .ocean = p.ocean,
            .ice = p.ice, .iceSheetWaterM3 = p.ledger.iceSheetWater,
            .co2Bar = p.state.co2Bar, .oxygenBar = p.state.oxygenBar,
            .surfacePressurePa = p.state.surfacePressurePa, .surfaceKelvin = p.climate.surfaceKelvin,
            .tropopauseKelvin = 200.0, .surfaceThermalResponse = 0.0,
            .mantlePotentialKelvin = p.state.mantlePotentialKelvin,
        };
    };

    // Phase 1: glacial advance & flow down the polar dome slope.
    auto ctx1 = makeGlacCtx();
    glaciology::stepGlaciology(ctx1, 3.0e4);
    const geometry::Vec3 flankDir = normalized(geometry::Vec3{0.55, 0.0, 0.835});
    const auto scGlaciated = terrain::sampleStructuralContract(planet::planetTerrainContext(p), flankDir);
    // Expected downslope equatorward unit tangent at flankDir (decreasing z):
    const geometry::Vec3 southRaw{0.0, 0.0, -1.0};
    const geometry::Vec3 expectedDownslope = normalized(southRaw - flankDir * dot(southRaw, flankDir));
    const double alignCold = dot(scGlaciated.glacialFlowDirection, expectedDownslope);
    require(scGlaciated.iceThicknessM > 200.0f && scGlaciated.glacialOccupancyYears > 1.0e4f
                && scGlaciated.glacialFluxIntegralM2 > 1.0e5f && alignCold > 0.85,
            "Gate 8: active ice sheet records occupancy, flux, and downslope flow direction",
            alignCold, scGlaciated.glacialFluxIntegralM2);

    // Phase 2: warm greenhouse -> complete meltdown (thicknessM -> 0), memory MUST survive!
    p.climate.temperature.assign(n, 318.0f);
    p.climate.surfaceKelvin = 318.0;
    for (int k = 0; k < 4; ++k) {
        auto ctxWarm = makeGlacCtx();
        glaciology::stepGlaciology(ctxWarm, 5.0e4);
    }
    const auto scMelted = terrain::sampleStructuralContract(planet::planetTerrainContext(p), flankDir);
    const double alignMelted = dot(scMelted.glacialFlowDirection, expectedDownslope);
    require(scMelted.iceThicknessM < 1.0e-3f, "Gate 8: ice sheet completely melted in warm phase", scMelted.iceThicknessM);
    require(scMelted.glacialOccupancyYears >= scGlaciated.glacialOccupancyYears
                && scMelted.glacialFluxIntegralM2 >= scGlaciated.glacialFluxIntegralM2
                && alignMelted > 0.85,
            "Gate 8: occupancy, flux, and paleoglacial flow direction survive complete meltdown",
            alignMelted, scMelted.glacialOccupancyYears);

    // Checkpoint round-trip preserves flowFluxVecM2 bit-identically.
    const auto bytes = planet::serializePlanet(p);
    const auto loaded = planet::deserializePlanet(bytes);
    require(loaded.has_value() && loaded->ice.flowFluxVecM2 == p.ice.flowFluxVecM2,
            "Gate 8: checkpoint round-trips paleoglacial ice-flow direction memory bit-identically");

    // 8b. Glacial ablation meltwater routes into local catchment rivers (Review.md P2):
    //     (i) pure ablation with zero rain drives positive local & downstream river discharge,
    //     (ii) balanced ablation + simultaneous accumulation (net deltaIceWater ≈ 0) still feeds
    //          the ablating catchment's rivers while conserving global water to < 1e-14,
    //     (iii) 1-vs-4 worker bit-exactness of ablationMeltM3Yr on L4 (>= 2048 cells).
    {
        auto gt = std::make_shared<grid::IcoGrid>();
        gt->cells = 4;
        gt->area = {1.0e10, 1.0e10, 1.0e10, 1.0e10};
        gt->degree = {1, 2, 2, 1};
        gt->neighbors = {{{1}}, {{0, 2}}, {{1, 3}}, {{2}}};
        gt->cellEdges = {{{0}}, {{0, 1}}, {{1, 2}}, {{2}}};
        gt->edges = {
            {.left = 0, .right = 1, .length = 100'000.0, .distance = 100'000.0, .weight = 1.0},
            {.left = 1, .right = 2, .length = 100'000.0, .distance = 100'000.0, .weight = 1.0},
            {.left = 2, .right = 3, .length = 100'000.0, .distance = 100'000.0, .weight = 1.0},
        };
        gt->centre = {{0.0, 0.0, 0.99}, {0.1, 0.0, 0.95}, {0.2, 0.0, 0.90}, {0.3, 0.0, 0.85}};
        gt->meanSpacing = 100'000.0;

        auto makeAblationCase = [&](bool withColdAccum) {
            planet::Planet pm{};
            pm.grid = gt;
            pm.state.co2Bar = 0.0003;
            pm.state.oxygenBar = 0.21;
            pm.state.surfacePressurePa = 101'325.0;
            pm.state.mantlePotentialKelvin = 1600.0;
            pm.ocean.seaLevel = 0.0;
            pm.ocean.oceanWet = {0, 0, 1, 0};
            pm.ocean.marinePoolLevel.assign(4, ocean::DryWaterLevel);
            pm.ocean.marineCellM3 = {0.0, 0.0, 1.0e15, 0.0};
            pm.ocean.surfaceWater = 1.0e15;
            pm.ocean.salinity = 35.0;
            pm.topography.elevation = {800.0f, 300.0f, -500.0f, 900.0f};
            pm.climate.temperature = {284.0f, 284.0f, 270.0f, withColdAccum ? 250.0f : 284.0f};
            pm.climate.surfaceKelvin = withColdAccum ? 275.0 : 284.0;
            pm.climate.precipitation = {0.0f, 0.0f, 0.0f, withColdAccum ? 1.5f : 0.0f};
            pm.crust.felsic.assign(4, 1.0e13);
            pm.crust.basalt.assign(4, 1.0e13);
            pm.crust.sediment.assign(4, 0.0);
            pm.crust.basaltSediment.assign(4, 0.0);
            pm.crust.geotherm.assign(4, 0.025f);
            pm.hydrology.freshwaterLevel.assign(4, ocean::DryWaterLevel);
            pm.hydrology.freshwaterCellM3.assign(4, 0.0);
            glaciology::clearIceState(pm.ice, 4);
            pm.ice.thicknessM[0] = 500.0f;
            pm.ledger.iceSheetWater = double(pm.ice.thicknessM[0]) * gt->area[0] * (917.0 / 1000.0);
            return pm;
        };

        for (bool balanced : {false, true}) {
            auto pm = makeAblationCase(balanced);
            const double wBefore = pm.ocean.surfaceWater + pm.ledger.iceSheetWater;
            glaciology::GlaciologyContext gctx{
                .grid = *gt, .elevation = pm.topography.elevation, .mantleTemp = {},
                .geotherm = pm.crust.geotherm, .precipitation = pm.climate.precipitation,
                .temperature = pm.climate.temperature, .ocean = pm.ocean,
                .freshwaterLevel = pm.hydrology.freshwaterLevel, .freshwaterCellM3 = pm.hydrology.freshwaterCellM3,
                .freshwaterVolumeM3 = &pm.hydrology.freshwaterVolume,
                .ice = pm.ice, .iceSheetWaterM3 = pm.ledger.iceSheetWater,
                .co2Bar = pm.state.co2Bar, .oxygenBar = pm.state.oxygenBar,
                .surfacePressurePa = pm.state.surfacePressurePa, .surfaceKelvin = pm.climate.surfaceKelvin,
                .tropopauseKelvin = 200.0, .surfaceThermalResponse = 0.0,
                .mantlePotentialKelvin = pm.state.mantlePotentialKelvin, .localSurface = true,
            };
            const double dtYr = 200.0;
            const double deltaIce = glaciology::stepGlaciology(gctx, dtYr);
            const double wAfter = pm.ocean.surfaceWater + pm.ledger.iceSheetWater;
            require(std::abs(wAfter - wBefore) <= 1.0e-14 * wBefore,
                    "Gate 8b: glaciology ablation/accumulation conserves ocean + iceSheetWater to < 1e-14",
                    wAfter - wBefore, wBefore);
            require(pm.ice.ablationMeltM3Yr.size() == 4 && pm.ice.ablationMeltM3Yr[0] > 1.0e9
                        && pm.ice.ablationMeltM3Yr[3] == 0.0,
                    "Gate 8b: ablating cell records positive ablationMeltM3Yr while accumulating/ice-free cells stay 0",
                    pm.ice.ablationMeltM3Yr[0], deltaIce);
            if (balanced) {
                require(pm.ice.thicknessM[3] > 0.0f && pm.ice.thicknessM[0] < 500.0f,
                        "Gate 8b: balanced scenario simultaneously ablates cell 0 and accumulates on cold cell 3");
            }
            std::vector<tectonics::SurfaceExchange> ex(4);
            {
                auto hctx = planet::planetHydrologyContext(pm);
                hydrology::erodeSurface(hctx, dtYr, ex);
            }
            require(pm.hydrology.riverDischarge[0] >= float(pm.ice.ablationMeltM3Yr[0] * 0.999)
                        && pm.hydrology.riverDischarge[1] >= pm.hydrology.riverDischarge[0]
                        && pm.hydrology.mouthDischargeM3Yr[2] >= pm.ice.ablationMeltM3Yr[0] * 0.999
                        && pm.hydrology.riverDischarge[3] == 0.0f,
                    "Gate 8b: glacial ablation meltwater routes into local catchment rivers and marine mouth even with zero rain",
                    double(pm.hydrology.riverDischarge[0]), pm.hydrology.mouthDischargeM3Yr[2]);
        }

        // L4 (>= 2048 cells) 1-vs-4 worker bit-exactness of ablationMeltM3Yr.
        auto makeL4Melt = []() {
            auto pm = makeContinentPlanet(4, 6488);
            const size_t n4 = size_t(pm.grid->cells);
            pm.ocean.seaLevel = -5000.0;
            pm.ocean.surfaceWater = 1.0e18;
            pm.ocean.oceanWet.assign(n4, 0);
            pm.ocean.marinePoolLevel.assign(n4, ocean::DryWaterLevel);
            pm.climate.precipitation.assign(n4, 0.0f);
            pm.climate.temperature.assign(n4, 286.0f);
            pm.climate.surfaceKelvin = 286.0;
            pm.state.co2Bar = 0.0003; pm.state.oxygenBar = 0.21;
            glaciology::clearIceState(pm.ice, n4);
            pm.ledger.iceSheetWater = 0.0;
            for (size_t i = 0; i < n4; ++i) {
                if (pm.grid->centre[i].z > 0.3) {
                    pm.ice.thicknessM[i] = 800.0f;
                    pm.ledger.iceSheetWater += 800.0 * pm.grid->area[i] * (917.0 / 1000.0);
                }
            }
            return pm;
        };
        auto m1 = makeL4Melt(), m4 = makeL4Melt();
        core::Workers w1(1), w4(4);
        auto runMelt = [](planet::Planet& pm, core::Workers* wk) {
            glaciology::GlaciologyContext gc{
                .grid = *pm.grid, .elevation = pm.topography.elevation, .mantleTemp = {},
                .geotherm = pm.crust.geotherm, .precipitation = pm.climate.precipitation,
                .temperature = pm.climate.temperature, .ocean = pm.ocean,
                .ice = pm.ice, .iceSheetWaterM3 = pm.ledger.iceSheetWater,
                .co2Bar = pm.state.co2Bar, .oxygenBar = pm.state.oxygenBar,
                .surfacePressurePa = pm.state.surfacePressurePa, .surfaceKelvin = pm.climate.surfaceKelvin,
                .tropopauseKelvin = 200.0, .surfaceThermalResponse = 0.0,
                .mantlePotentialKelvin = pm.state.mantlePotentialKelvin,
            };
            glaciology::stepGlaciology(gc, 500.0, wk);
        };
        runMelt(m1, &w1);
        runMelt(m4, &w4);
        require(m1.ice.ablationMeltM3Yr == m4.ice.ablationMeltM3Yr
                    && *std::max_element(m1.ice.ablationMeltM3Yr.begin(), m1.ice.ablationMeltM3Yr.end()) > 0.0,
                "Gate 8b: L4 glacial ablationMeltM3Yr is bit-exact across 1 vs 4 workers");
    }
}

// 9. Order-independent materialization & structural distinguishability for two regions with
//    IDENTICAL coarse scalar averages (elevation, felsic, basalt, sediment, solidLid, temperature).
void gate9OrderIndependenceAndDistinguishability() {
    auto p = makeContinentPlanet(4, 6419);
    const auto& g = *p.grid;
    const geometry::Vec3 dirA = normalized(geometry::Vec3{1.0, 0.0, 0.0});
    const geometry::Vec3 dirB = normalized(geometry::Vec3{-1.0, 0.0, 0.0});
    const float deg = float(std::numbers::pi / 180.0);

    // Both hemispheres have IDENTICAL coarse scalar averages (already set identically by makeContinentPlanet),
    // but Region A (+x) carries orthogonal sandstone joint sets + layered sandstone/mudstone caprock,
    // while Region B (-x) is unfractured homogeneous mudstone.
    for (int i = 0; i < g.cells; ++i) {
        const auto u = g.centre[size_t(i)];
        auto& cf = p.tectonics.fabric.cells[size_t(i)];
        if (u.x > 0.7) {
            const auto east = normalized(cross(geometry::Vec3{0, 0, 1}, u));
            const auto north = normalized(cross(u, east));
            tectonics::recordStructuralFamily(cf, u, {
                .strikeAxis = east, .dipRad = 88.0f * deg, .intensity = 0.90f,
                .spacingM = 4.0f, .continuity = 0.92f, .kind = tectonics::StructuralFamilyKind::JointSet,
            });
            tectonics::recordStructuralFamily(cf, u, {
                .strikeAxis = north, .dipRad = 87.0f * deg, .intensity = 0.85f,
                .spacingM = 6.0f, .continuity = 0.88f, .kind = tectonics::StructuralFamilyKind::JointSet,
            });
            cf.principalAxis = east;
            cf.anisotropy = 0.82f;
            tectonics::depositStratigraphicUnit(cf, {
                .unitId = 901, .lithology = tectonics::StratigraphicLithology::Mudstone,
                .grainClass = tectonics::StratigraphicGrainClass::FelsicFine,
                .depositionAgeYears = 1.0e8f, .thicknessM = 500.0f, .cementation = 0.15f,
            });
            tectonics::depositStratigraphicUnit(cf, {
                .unitId = 902, .lithology = tectonics::StratigraphicLithology::Sandstone,
                .grainClass = tectonics::StratigraphicGrainClass::FelsicCoarse,
                .depositionAgeYears = 2.0e8f, .thicknessM = 200.0f, .cementation = 0.85f,
            });
            tectonics::updateStratigraphicBurialAndDiagenesis(cf, 288.0, 0.025, 101325.0, 0.0, east, 1.0e7);
        } else if (u.x < -0.7) {
            tectonics::depositStratigraphicUnit(cf, {
                .unitId = 903, .lithology = tectonics::StratigraphicLithology::Mudstone,
                .grainClass = tectonics::StratigraphicGrainClass::FelsicFine,
                .depositionAgeYears = 1.0e8f, .thicknessM = 700.0f, .cementation = 0.15f,
            });
            tectonics::updateStratigraphicBurialAndDiagenesis(cf, 288.0, 0.025, 101325.0, 0.0, {0, 1, 0}, 1.0e7);
        }
    }

    const int cA = grid::locateCellUnit(g, dirA), cB = grid::locateCellUnit(g, dirB);
    require(p.topography.elevation[size_t(cA)] == p.topography.elevation[size_t(cB)]
                && std::abs(p.crust.felsic[size_t(cA)] / g.area[size_t(cA)] - p.crust.felsic[size_t(cB)] / g.area[size_t(cB)]) < 1.0e-9
                && p.lid.solidLid[size_t(cA)] == p.lid.solidLid[size_t(cB)],
            "Gate 9: Region A and Region B share identical coarse scalar averages");

    const auto tCtx = planet::planetTerrainContext(p);
    // Query order 1: A then B
    const auto scA1 = terrain::sampleStructuralContract(tCtx, dirA);
    const auto scB1 = terrain::sampleStructuralContract(tCtx, dirB);
    const auto colA1 = terrain::sampleTerrain(tCtx, dirA);
    const auto colB1 = terrain::sampleTerrain(tCtx, dirB);
    // Query order 2: B then A (strictly order-independent)
    const auto scB2 = terrain::sampleStructuralContract(tCtx, dirB);
    const auto scA2 = terrain::sampleStructuralContract(tCtx, dirA);
    const auto colB2 = terrain::sampleTerrain(tCtx, dirB);
    const auto colA2 = terrain::sampleTerrain(tCtx, dirA);

    require(scA1.familyCount == scA2.familyCount && scA1.strataCount == scA2.strataCount
                && scA1.surfaceCompetence == scA2.surfaceCompetence && scA1.anisotropy == scA2.anisotropy
                && scB1.familyCount == scB2.familyCount && scB1.strataCount == scB2.strataCount
                && colA1.ground == colA2.ground && colB1.ground == colB2.ground,
            "Gate 9: materialization & structural queries are strictly order-independent");
    require(scA1.familyCount >= 2 && scB1.familyCount == 0
                && scA1.strataCount == 2 && scB1.strataCount == 1
                && scA1.maxCompetenceContrast > 0.20f && scB1.maxCompetenceContrast < 0.01f
                && scA1.surfaceCompetence > scB1.surfaceCompetence + 0.20f
                && scA1.anisotropy > 0.70f && scB1.anisotropy < 0.05f,
            "Gate 9: finer layers sharply distinguish Region A vs Region B despite identical coarse scalars",
            scA1.surfaceCompetence, scB1.surfaceCompetence);
}

} // namespace

void testLandscapeReconstructability() {
    gate1OrthogonalFractureSets();
    gate2SandstoneOverMudstone();
    gate3PinchOutAndErosionalTruncation();
    gate4AdvectedFossilFault();
    gate5MultiRegionMountainBeltContinuity();
    gate6RiverAndCanyonAcrossLayers();
    gate7FjordVolumetricCoastline();
    gate8AncientGlaciationMemory();
    gate9OrderIndependenceAndDistinguishability();
    std::cout << "  [MR-5] testLandscapeReconstructability (all 9 reference-landscape prerequisites) PASS\n";
}
