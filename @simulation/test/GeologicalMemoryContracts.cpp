// Issue #67 ([MR-7]) Lossless Geological Memory Contract probes:
//   Probe 1: Orthogonal multi-family fracture/bedding preservation through transport & query.
//   Probe 2: Drifting continent material-advected fault (550 km rigid drift, polarity & identity).
//   Probe 3: Four-episode stratigraphic chronology over 300+ Myr, cross-tile pinch-out, & non-regenerating truncation.
//   Probe 4: True peak burial depth vs cumulative thrust slip (two 5 km burial/exhumation cycles).
//   Probe 5: Hydrothermal & intrusive contact-metamorphic pulses without erasing depositional chronology.
//   Probe 6: Checkpoint round-trip & 1-vs-4 worker bit-exact determinism.
#include "aeolian/fn/AeolianWind.hpp"
#include "coast/fn/CoastErosion.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "magmatism/fn/HeatPipes.hpp"
#include "material/constant/Materials.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Water.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/PlanetEvolution.hpp"
#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "tectonics/fn/CrustTransport.hpp"
#include "tectonics/fn/CrustTransportInternal.hpp"
#include "tectonics/fn/GeologicalMemory.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/fn/StructuralFabric.hpp"
#include "tectonics/fn/Subduction.hpp"
#include "tectonics/fn/SubductionInternal.hpp"
#include "terrain/fn/StructuralQuery.hpp"
#include "terrain/fn/Terrain.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <numbers>
#include <numeric>
#include <vector>

using namespace derivean;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "GeologicalMemoryContracts check failed: " << message << '\n';
    std::exit(1);
}

planet::Planet makeMemoryPlanet(int level) {
    planet::Planet p = planet::evolvePlanet(6701, 0.0, grid::PlanetaryGridSpec::fromLevels(level, level, level <= 5 ? level + 2 : (level == 6 ? 7 : level)));
    const std::size_t n = std::size_t(p.grid->cells);
    p.state.magmaOceanClosed = true;
    p.state.lithosphereM = 80'000.0;
    p.state.mantlePotentialKelvin = 1600.0;
    p.state.surfacePressurePa = 101'325.0;
    p.climate.surfaceKelvin = 288.0;
    p.tectonics.nucleated = true;
    p.lid.solidLid.assign(n, 80'000.0f);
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
    for (std::size_t i = 0; i < n; ++i) {
        p.crust.felsic[i] = 28'000.0 * p.grid->area[i];
        p.crust.basalt[i] = 7'000.0 * p.grid->area[i];
    }
    return p;
}

std::vector<double> solidRotationFlux(const grid::IcoGrid& grid, geometry::Vec3 omega,
                                      std::vector<geometry::Vec3>& outVel) {
    outVel.resize(std::size_t(grid.cells));
    for (int i = 0; i < grid.cells; ++i)
        outVel[std::size_t(i)] = cross(omega, grid.centre[std::size_t(i)]) * geometry::PlanetRadius;
    std::vector<double> flux(grid.edges.size(), 0.0);
    for (std::size_t e = 0; e < grid.edges.size(); ++e) {
        const auto& edge = grid.edges[e];
        const geometry::Vec3 mid = normalized(grid.centre[std::size_t(edge.left)] + grid.centre[std::size_t(edge.right)]);
        const geometry::Vec3 vMid = cross(omega, mid) * geometry::PlanetRadius;
        flux[e] = dot(vMid, edge.normal) * edge.length;
    }
    return flux;
}

geometry::Vec3 rotateAroundZ(geometry::Vec3 v, double angleRad) {
    const double c = core::exact::cos(angleRad);
    const double s = core::exact::sin(angleRad);
    return {v.x * c - v.y * s, v.x * s + v.y * c, v.z};
}

void probe1OrthogonalFractureFamilies() {
    auto p = makeMemoryPlanet(3);
    const auto& grid = *p.grid;
    const std::size_t n = std::size_t(grid.cells);
    const float deg = float(std::numbers::pi / 180.0);

    // Stamp two perpendicular vertical joint sets (E-W and N-S) + gently dipping bedding on a continental patch.
    for (std::size_t i = 0; i < n; ++i) {
        const geometry::Vec3 u = grid.centre[i];
        if (u.x > 0.35 && std::abs(u.z) < 0.45) {
            const geometry::Vec3 east = normalized(cross(geometry::Vec3{0.0, 0.0, 1.0}, u));
            const geometry::Vec3 north = normalized(cross(u, east));
            auto& cf = p.tectonics.fabric.cells[i];
            tectonics::recordStructuralFamily(cf, u, {
                .strikeAxis = east, .dipRad = 88.0f * deg, .dipAzimuthSign = 1.0f,
                .intensity = 0.88f, .spacingM = 3.5f, .continuity = 0.92f,
                .competenceContrast = 0.72f, .phaseAgeYears = 120.0e6f,
                .kind = tectonics::StructuralFamilyKind::JointSet,
            });
            tectonics::recordStructuralFamily(cf, u, {
                .strikeAxis = north, .dipRad = 85.0f * deg, .dipAzimuthSign = 1.0f,
                .intensity = 0.84f, .spacingM = 5.5f, .continuity = 0.86f,
                .competenceContrast = 0.68f, .phaseAgeYears = 240.0e6f,
                .kind = tectonics::StructuralFamilyKind::JointSet,
            });
            tectonics::recordStructuralFamily(cf, u, {
                .strikeAxis = east, .dipRad = 12.0f * deg, .dipAzimuthSign = -1.0f,
                .intensity = 0.75f, .spacingM = 18.0f, .continuity = 0.95f,
                .competenceContrast = 0.80f, .phaseAgeYears = 80.0e6f,
                .kind = tectonics::StructuralFamilyKind::Bedding,
            });
        }
    }

    // Rotate the continent eastward by ~450 km via conservative crust transport.
    const double angleRad = 450'000.0 / geometry::PlanetRadius;
    const double dtYears = 10.0e6;
    const geometry::Vec3 omega{0.0, 0.0, angleRad / dtYears};
    const auto flux = solidRotationFlux(grid, omega, p.lid.velocity);
    auto trCtx = planet::planetCrustTransportContext(p);
    tectonics::moveCrust(trCtx, flux, dtYears, nullptr, false);

    // Sample at the rotated center of the patch.
    const geometry::Vec3 queryDir = normalized(rotateAroundZ({1.0, 0.0, 0.0}, angleRad));
    const auto sc = terrain::sampleStructuralContract(planet::planetTerrainContext(p), queryDir);
    require(sc.familyCount >= 3, "two orthogonal joint sets + bedding must survive transport & query as 3 distinct families");

    int steepJoints = 0, shallowBedding = 0;
    std::vector<geometry::Vec3> jointStrikes;
    for (uint8_t k = 0; k < sc.familyCount; ++k) {
        const auto& f = sc.families[k];
        require(f.intensity > 0.55f, "surviving orthogonal family must retain high intensity (no isotropic cancellation)");
        require(std::abs(dot(f.strikeAxis, queryDir)) < 1.0e-4, "family strikeAxis must lie in tangent plane");
        if (f.kind == tectonics::StructuralFamilyKind::JointSet && f.dipRad > 70.0f * deg) {
            ++steepJoints;
            jointStrikes.push_back(f.strikeAxis);
            require(f.spacingM > 2.0f && f.spacingM < 8.0f, "joint set spacing preserved");
            require(f.continuity > 0.75f && f.competenceContrast > 0.55f, "joint continuity and competence contrast preserved");
        } else if (f.kind == tectonics::StructuralFamilyKind::Bedding && f.dipRad < 25.0f * deg) {
            ++shallowBedding;
        }
    }
    require(steepJoints >= 2, "both steep orthogonal joint sets must survive");
    require(shallowBedding >= 1, "gently dipping bedding family must survive distinctly from vertical joints");
    const double orthoDot = std::abs(dot(jointStrikes[0], jointStrikes[1]));
    require(orthoDot < 0.20, "the two surviving joint families must remain nearly orthogonal");

    // Reviewer regressions (#1 monotonic intensity & #2 conjugate opposite-dipping 3D planes):
    tectonics::CellFabric monoCell{};
    const geometry::Vec3 u0{1.0, 0.0, 0.0};
    const geometry::Vec3 s0{0.0, 1.0, 0.0};
    tectonics::recordStructuralFamily(monoCell, u0, {
        .strikeAxis = s0, .dipRad = 45.0f * deg, .dipAzimuthSign = 1.0f,
        .intensity = 0.85f, .spacingM = 5.0f, .continuity = 0.8f, .kind = tectonics::StructuralFamilyKind::JointSet,
    });
    tectonics::recordStructuralFamily(monoCell, u0, {
        .strikeAxis = s0, .dipRad = 45.0f * deg, .dipAzimuthSign = 1.0f,
        .intensity = 0.20f, .spacingM = 5.0f, .continuity = 0.8f, .kind = tectonics::StructuralFamilyKind::JointSet,
    });
    require(monoCell.familyCount == 1 && monoCell.families[0].intensity > 0.87f && monoCell.families[0].intensity <= 1.0f,
            "repeated aligned deformation must monotonically increase intensity without dropping past w=1");
    // Conjugate 45 deg dipping set (same strike, opposite dipAzimuthSign -> orthogonal 3D plane normals).
    tectonics::recordStructuralFamily(monoCell, u0, {
        .strikeAxis = s0, .dipRad = 45.0f * deg, .dipAzimuthSign = -1.0f,
        .intensity = 0.80f, .spacingM = 6.0f, .continuity = 0.8f, .kind = tectonics::StructuralFamilyKind::JointSet,
    });
    require(monoCell.familyCount == 2 && monoCell.families[0].dipAzimuthSign * monoCell.families[1].dipAzimuthSign < 0.0f,
            "conjugate opposite-dipping 3D fracture planes must survive as two distinct families");

    std::cout << "  Probe1: familyCount=" << int(sc.familyCount) << " steepJoints=" << steepJoints
              << " orthoDot=" << orthoDot << " bedding=" << shallowBedding
              << " monoI=" << monoCell.families[0].intensity << " conjCount=" << int(monoCell.familyCount) << '\n';
}

void probe2DriftingContinentAdvectedFault() {
    auto p = makeMemoryPlanet(3);
    const auto& grid = *p.grid;
    const std::size_t n = std::size_t(grid.cells);

    // Build an E-W collisional suture around x > 0.55, z = 0 (north hanging wall thicker than south footwall).
    for (std::size_t i = 0; i < n; ++i) {
        const geometry::Vec3 u = grid.centre[i];
        const geometry::Vec3 north = normalized(geometry::Vec3{0.0, 0.0, 1.0} - u * u.z);
        if (u.x > 0.45 && std::abs(u.z) < 0.35) {
            p.crust.felsic[i] = (u.z >= 0.0 ? 38'000.0 : 20'000.0) * grid.area[i];
            p.topography.elevation[i] = u.z >= 0.0 ? 2400.0f : 500.0f;
            p.lid.velocity[i] = north * (u.z >= 0.0 ? -0.05 : 0.05);
        }
    }
    auto tctx = planet::planetTectonicsContext(p);
    const std::vector<double> noSlip(grid.edges.size(), 0.0);
    tectonics::updateStructuralFabric(tctx, 2.0e6, noSlip, nullptr);

    // Pick a central suture advected fault near the equator at x > 0.85.
    const tectonics::AdvectedFault* seedFault = nullptr;
    for (const auto& f : p.tectonics.fabric.faults) {
        if (f.boundary != tectonics::BoundaryClass::Suture) continue;
        const geometry::Vec3 mid = normalized(f.pA + f.pB);
        if (mid.x > 0.80 && std::abs(mid.z) < 0.20 && std::abs(f.cumulativeThrowM) > 10'000.0f) {
            seedFault = &f;
            break;
        }
    }
    require(seedFault != nullptr, "collision must spawn an AdvectedFault suture segment");
    const tectonics::AdvectedFault orig = *seedFault;
    const geometry::Vec3 origMid = normalized(orig.pA + orig.pB);
    const geometry::Vec3 origStrike = normalized(orig.pB - orig.pA);
    require(orig.hangNormal.z > 0.0 && orig.cumulativeThrowM > 0.0f,
            "suture fault hangNormal must physically point toward thicker north hanging wall with positive reverse throw");
    const double origSign = orig.cumulativeThrowM >= 0.0f ? 1.0 : -1.0;

    // Stop internal deformation and rigidly drift the entire continent 550 km eastward around Z.
    const double driftM = 550'000.0;
    const double driftAngle = driftM / geometry::PlanetRadius;
    const double driftDt = 12.0e6;
    const geometry::Vec3 omega{0.0, 0.0, driftAngle / driftDt};
    const auto flux = solidRotationFlux(grid, omega, p.lid.velocity);
    auto trCtx = planet::planetCrustTransportContext(p);
    tectonics::moveCrust(trCtx, flux, driftDt, nullptr, false);

    // Quiescent step after drift (zero relative velocity -> fault remains fossilized at new location).
    p.lid.velocity.assign(n, geometry::Vec3{});
    tectonics::updateStructuralFabric(tctx, 5.0e6, noSlip, nullptr);

    // Locate the fault by persistent identity and verify >= 500 km displacement.
    const tectonics::AdvectedFault* drifted = nullptr;
    for (const auto& f : p.tectonics.fabric.faults) {
        if (f.id == orig.id) { drifted = &f; break; }
    }
    require(drifted != nullptr, "advected fault must preserve its persistent identity after 550 km drift");
    const geometry::Vec3 newMid = normalized(drifted->pA + drifted->pB);
    const double actualDriftM = geometry::PlanetRadius * core::exact::atan2(length(cross(origMid, newMid)),
                                                                            std::clamp(dot(origMid, newMid), -1.0, 1.0));
    const geometry::Vec3 expectedMid = normalized(rotateAroundZ(origMid, driftAngle));
    const double posErrM = geometry::PlanetRadius * length(newMid - expectedMid);
    require(actualDriftM > 500'000.0 && posErrM < 5'000.0, "fault must travel ~550 km accurately with drifting crust");

    // Sample hanging wall (+) and footwall (-) across the drifted fault.
    const geometry::Vec3 expectedHang = normalized(rotateAroundZ(orig.hangNormal, driftAngle));
    const geometry::Vec3 expectedStrike = normalized(rotateAroundZ(origStrike, driftAngle));
    const double offsetRad = 1'500.0 / geometry::PlanetRadius;
    const geometry::Vec3 hangPt = normalized(expectedMid + expectedHang * offsetRad);
    const geometry::Vec3 footPt = normalized(expectedMid - expectedHang * offsetRad);
    const auto tqCtx = planet::planetTerrainContext(p);
    const auto qHang = terrain::sampleStructuralContract(tqCtx, hangPt);
    const auto qFoot = terrain::sampleStructuralContract(tqCtx, footPt);

    require(qHang.faultId == orig.id && qFoot.faultId == orig.id, "query at drifted continent returns original faultId");
    require(qHang.boundary == tectonics::BoundaryClass::Suture, "drifted fault preserves Suture class");
    require(qHang.edgeThrowM == orig.cumulativeThrowM, "drifted fault preserves exact cumulative throw");
    require(qHang.faultDipRad == orig.dipRad, "drifted fault preserves 3D dip angle");
    require(dot(drifted->hangNormal, expectedHang) > 0.98, "drifted fault hangNormal rotates rigidly with continent");
    const geometry::Vec3 hangPtLocal = normalized(newMid + expectedHang * offsetRad);
    const geometry::Vec3 footPtLocal = normalized(newMid - expectedHang * offsetRad);
    const auto qHangL = terrain::sampleStructuralContract(tqCtx, hangPtLocal);
    const auto qFootL = terrain::sampleStructuralContract(tqCtx, footPtLocal);
    require(qHangL.faultId == orig.id && qFootL.faultId == orig.id, "local query around drifted fault returns original faultId");
    require(qHangL.signedEdgeDistanceM > 1000.0 && qFootL.signedEdgeDistanceM < -1000.0,
            "drifted fault preserves hanging-wall vs footwall throw polarity");
    require((qHangL.edgeThrowM >= 0.0f ? 1.0 : -1.0) == origSign, "throw polarity sign preserved");
    require(std::abs(dot(qHangL.faultStrike, expectedStrike)) > 0.98, "drifted fault strike rotates rigidly with continent");

    // Verify vacated original grid edge no longer leaves a ghost fault behind.
    const auto qOld = terrain::sampleStructuralContract(tqCtx, origMid);
    require(qOld.faultId != orig.id && qOld.nearestEdge != orig.sourceEdge,
            "vacated original grid edge must not retain a ghost of the drifted fault");
    std::cout << "  Probe2: faultId=" << orig.id << " driftKm=" << (actualDriftM * 1.0e-3)
              << " posErrM=" << posErrM << " strikeAlign=" << std::abs(dot(qHang.faultStrike, expectedStrike)) << '\n';
}

void probe3StratigraphicChronologyPinchOutAndTruncation() {
    // Part A: 4 sequential depositional episodes survive 300 Myr + crust transport.
    {
        auto p = makeMemoryPlanet(3);
        const auto& grid = *p.grid;
        const std::size_t n = std::size_t(grid.cells);
        const auto makeUnit = [](uint32_t id, tectonics::StratigraphicLithology lith,
                                 tectonics::StratigraphicGrainClass grain, float age, float thick) {
            tectonics::StratigraphicUnit u{};
            u.unitId = id;
            u.lithology = lith;
            u.grainClass = grain;
            u.depositionAgeYears = age;
            u.thicknessM = thick;
            u.provenanceFelsicShare = (grain == tectonics::StratigraphicGrainClass::FelsicCoarse
                                       || grain == tectonics::StratigraphicGrainClass::FelsicFine) ? 0.9f : 0.1f;
            u.cementation = 0.55f;
            u.competence = tectonics::lithologyCompetence(lith, u.cementation, 320.0f, 0.0f);
            return u;
        };
        for (std::size_t i = 0; i < n; ++i) {
            auto& cf = p.tectonics.fabric.cells[i];
            tectonics::depositStratigraphicUnit(cf, makeUnit(1001, tectonics::StratigraphicLithology::Limestone, tectonics::StratigraphicGrainClass::Chemical, 100.0e6f, 300.0f));
            tectonics::depositStratigraphicUnit(cf, makeUnit(1002, tectonics::StratigraphicLithology::Mudstone, tectonics::StratigraphicGrainClass::FelsicFine, 200.0e6f, 220.0f));
            tectonics::depositStratigraphicUnit(cf, makeUnit(1003, tectonics::StratigraphicLithology::Sandstone, tectonics::StratigraphicGrainClass::FelsicCoarse, 300.0e6f, 180.0f));
            tectonics::depositStratigraphicUnit(cf, makeUnit(1004, tectonics::StratigraphicLithology::VolcanicBasalt, tectonics::StratigraphicGrainClass::Volcanic, 400.0e6f, 90.0f));
        }

        // Advance 300 Myr of quiescence (15x old 20 Myr decay time) + solid-body advection.
        auto tctx = planet::planetTectonicsContext(p);
        const std::vector<double> noSlip(grid.edges.size(), 0.0);
        for (int step = 0; step < 6; ++step) {
            p.time += 50.0e6;
            tctx.ageYears = p.time;
            tectonics::updateStructuralFabric(tctx, 50.0e6, noSlip, nullptr);
        }
        const double angleRad = 300'000.0 / geometry::PlanetRadius;
        const auto flux = solidRotationFlux(grid, {0.0, 0.0, angleRad / 10.0e6}, p.lid.velocity);
        auto trCtx = planet::planetCrustTransportContext(p);
        tectonics::moveCrust(trCtx, flux, 10.0e6, nullptr, false);

        const geometry::Vec3 probeDir = grid.centre[0];
        const auto tqCtx = planet::planetTerrainContext(p);
        const auto sc = terrain::sampleStructuralContract(tqCtx, probeDir);
        require(sc.strataCount == 4, "all 4 stratigraphic episodes must survive 300 Myr + transport");
        require(sc.strata[0].lithology == tectonics::StratigraphicLithology::Limestone
                && sc.strata[0].grainClass == tectonics::StratigraphicGrainClass::Chemical
                && std::abs(sc.strata[0].thicknessM - 300.0f) < 2.0f
                && std::abs(sc.strata[0].depositionAgeYears - 100.0e6f) < 1.0e6f,
                "bottom Limestone unit preserved");
        require(sc.strata[1].lithology == tectonics::StratigraphicLithology::Mudstone
                && sc.strata[1].grainClass == tectonics::StratigraphicGrainClass::FelsicFine
                && std::abs(sc.strata[1].thicknessM - 220.0f) < 2.0f,
                "second Mudstone unit preserved");
        require(sc.strata[2].lithology == tectonics::StratigraphicLithology::Sandstone
                && sc.strata[2].grainClass == tectonics::StratigraphicGrainClass::FelsicCoarse
                && std::abs(sc.strata[2].thicknessM - 180.0f) < 2.0f,
                "third Sandstone unit preserved");
        require(sc.strata[3].lithology == tectonics::StratigraphicLithology::VolcanicBasalt
                && sc.strata[3].grainClass == tectonics::StratigraphicGrainClass::Volcanic
                && std::abs(sc.strata[3].thicknessM - 90.0f) < 2.0f,
                "top VolcanicBasalt cap preserved");

        const auto col = terrain::sampleTerrain(tqCtx, probeDir);
        const double g = col.ground;
        require(terrain::solidAt(col, probeDir, g - 30.0) == material::Material::Basalt, "depth 30 m hits volcanic basalt cap");
        require(terrain::solidAt(col, probeDir, g - 150.0) == material::Material::Sandstone, "depth 150 m hits sandstone");
        const auto mudMat = terrain::solidAt(col, probeDir, g - 350.0);
        require(mudMat == material::Material::Mudstone || mudMat == material::Material::Shale, "depth 350 m hits mudstone/shale");
        require(terrain::solidAt(col, probeDir, g - 600.0) == material::Material::Limestone, "depth 600 m hits basal limestone");
    }

    // Part B: Cross-tile continuity, genuine downstream pinch-out, and non-regenerating erosional truncation.
    {
        auto p = makeMemoryPlanet(3);
        const auto& grid = *p.grid;
        const int32_t cellA = 0;
        const int32_t cellB = grid.neighbors[std::size_t(cellA)][0];
        // Pick cellC as a neighbor of cellB that is NOT cellA.
        int32_t cellC = -1;
        for (uint8_t k = 0; k < grid.degree[std::size_t(cellB)]; ++k) {
            const int32_t nb = grid.neighbors[std::size_t(cellB)][k];
            if (nb != cellA) {
                bool adjToA = false;
                for (uint8_t j = 0; j < grid.degree[std::size_t(cellA)]; ++j)
                    if (grid.neighbors[std::size_t(cellA)][j] == nb) adjToA = true;
                if (!adjToA) { cellC = nb; break; }
            }
        }
        require(cellC >= 0, "found 3-cell chain A-B-C");

        const auto populateBase = [&](int32_t c, bool withSandstone) {
            auto& cf = p.tectonics.fabric.cells[std::size_t(c)];
            tectonics::StratigraphicUnit lim{};
            lim.unitId = 701; lim.lithology = tectonics::StratigraphicLithology::Limestone;
            lim.grainClass = tectonics::StratigraphicGrainClass::Chemical;
            lim.depositionAgeYears = 100.0e6f; lim.thicknessM = 200.0f; lim.cementation = 0.6f;
            tectonics::depositStratigraphicUnit(cf, lim);

            tectonics::StratigraphicUnit mud{};
            mud.unitId = 702; mud.lithology = tectonics::StratigraphicLithology::Mudstone;
            mud.grainClass = tectonics::StratigraphicGrainClass::FelsicFine;
            mud.depositionAgeYears = 160.0e6f; mud.thicknessM = 180.0f; mud.cementation = 0.25f;
            tectonics::depositStratigraphicUnit(cf, mud);

            if (withSandstone) {
                tectonics::StratigraphicUnit sand{};
                sand.unitId = 777; sand.lithology = tectonics::StratigraphicLithology::Sandstone;
                sand.grainClass = tectonics::StratigraphicGrainClass::FelsicCoarse;
                sand.depositionAgeYears = 220.0e6f; sand.thicknessM = 120.0f; sand.cementation = 0.78f;
                tectonics::depositStratigraphicUnit(cf, sand);
            }
        };
        // Populate A and B with the resistant sandstone cap (unitId=777); C and other neighbors lack it (pinch-out).
        for (int c = 0; c < grid.cells; ++c) populateBase(c, c == cellA || c == cellB);

        const auto tqCtx = planet::planetTerrainContext(p);
        // 1. Midpoint across A-B boundary: sandstone unit 777 crosses continuously with knickpoint competence contrast.
        const geometry::Vec3 abMid = normalized(grid.centre[std::size_t(cellA)] + grid.centre[std::size_t(cellB)]);
        const auto scAB = terrain::sampleStructuralContract(tqCtx, abMid);
        bool found777AtAB = false;
        for (uint8_t k = 0; k < scAB.strataCount; ++k)
            if (scAB.strata[k].unitId == 777 && scAB.strata[k].thicknessM > 100.0f) found777AtAB = true;
        require(found777AtAB, "resistant sandstone unit 777 must cross tile boundary A-B continuously");
        require(scAB.maxCompetenceContrast > 0.35f, "sandstone over mudstone provides sharp waterfall/knickpoint competence step");

        // 2. Downstream at Cell C: unit 777 genuinely pinches out to 0 m.
        const auto scC = terrain::sampleStructuralContract(tqCtx, grid.centre[std::size_t(cellC)]);
        for (uint8_t k = 0; k < scC.strataCount; ++k)
            require(scC.strata[k].unitId != 777, "sandstone unit 777 must genuinely pinch out downstream at cell C");

        // 3. Erode completely through unit 777 in Cell B (150 m > 120 m sandstone).
        tectonics::erodeStratigraphicColumn(p.tectonics.fabric.cells[std::size_t(cellB)], 150.0);
        require(p.tectonics.fabric.cells[std::size_t(cellB)].truncatedUnitId == 777,
                "erosion through unit 777 must stamp truncatedUnitId=777");

        // Query inside Cell B AND on Cell B's side of the A-B boundary (65% B, 35% intact A):
        // finer layer MUST NOT regenerate the eroded sandstone from intact parent Cell A!
        const geometry::Vec3 nearB = normalized(grid.centre[std::size_t(cellB)] * 0.68 + grid.centre[std::size_t(cellA)] * 0.32);
        const auto scNearB = terrain::sampleStructuralContract(tqCtx, nearB);
        require(scNearB.truncatedUnitId == 777, "truncated unitId exposed on StructuralContract");
        for (uint8_t k = 0; k < scNearB.strataCount; ++k)
            require(scNearB.strata[k].unitId != 777, "eroded sandstone unit 777 must NEVER regenerate from intact neighbor cell A");
        const auto colNearB = terrain::sampleTerrain(tqCtx, nearB);
        const auto topMat = terrain::solidAt(colNearB, nearB, colNearB.ground - 15.0);
        require(topMat == material::Material::Mudstone || topMat == material::Material::Shale,
                "solidAt on truncated cell B exposes underlying mudstone, never regenerated sandstone");
        require(colNearB.surface == material::Material::Mudstone || colNearB.surface == material::Material::Shale,
                "bare outcrop column.surface agrees with exposed stratigraphic unit");

        // 4. Reviewer regression (#5 multi-bed truncation & triple-junction truncation):
        //    Erode Cell B completely through Mudstone 702 as well; verify NEITHER 777 nor 702 resurrects.
        tectonics::erodeStratigraphicColumn(p.tectonics.fabric.cells[std::size_t(cellB)], 200.0);
        const auto scMulti = terrain::sampleStructuralContract(tqCtx, nearB);
        for (uint8_t k = 0; k < scMulti.strataCount; ++k) {
            require(scMulti.strata[k].unitId != 777 && scMulti.strata[k].unitId != 702,
                    "multi-bed erosional truncation must never resurrect earlier eroded cap unit 777 or 702");
        }
        // Triple-junction test: find a triangle containing cellA and cellB, erode its third vertex too,
        // and sample at (0.25 A, 0.40 B, 0.35 C3) where domWeight = 0.40 < 0.50 but erodedWeight = 0.75 >= 0.50!
        for (const auto& triObj : grid.triangles) {
            int idxA = -1, idxB = -1, idxOther = -1;
            for (int k = 0; k < 3; ++k) {
                if (triObj.v[k] == cellA) idxA = k;
                else if (triObj.v[k] == cellB) idxB = k;
                else idxOther = k;
            }
            if (idxA >= 0 && idxB >= 0 && idxOther >= 0) {
                const int32_t cellThird = triObj.v[idxOther];
                tectonics::erodeStratigraphicColumn(p.tectonics.fabric.cells[std::size_t(cellThird)], 200.0);
                const geometry::Vec3 triplePt = normalized(
                    grid.centre[std::size_t(cellA)] * 0.25
                    + grid.centre[std::size_t(cellB)] * 0.40
                    + grid.centre[std::size_t(cellThird)] * 0.35);
                const auto scTriple = terrain::sampleStructuralContract(tqCtx, triplePt);
                for (uint8_t k = 0; k < scTriple.strataCount; ++k)
                    require(scTriple.strata[k].unitId != 777 && scTriple.strata[k].unitId != 702,
                            "triple-junction with 75% eroded barycentric support must suppress truncated beds");
                break;
            }
        }

        // 5. Reviewer regression (#6 volcanic cap stays Basalt & #8 exact 0 m Moho alignment):
        const auto colA = terrain::sampleTerrain(tqCtx, grid.centre[std::size_t(cellA)]);
        const double mohoDepthM = colA.preVolcanicCoverM + colA.felsicM + colA.basaltM;
        require(terrain::solidAt(colA, grid.centre[std::size_t(cellA)], colA.ground - (mohoDepthM - 50.0)) == material::Material::Basalt,
                "50 m above Moho must stay Basalt (0 m Moho shift)");
        require(terrain::solidAt(colA, grid.centre[std::size_t(cellA)], colA.ground - (mohoDepthM + 50.0)) == material::Material::Peridotite,
                "50 m below Moho must transition to Peridotite (0 m Moho shift)");
        std::cout << "  Probe3: 4-episode chronology + A-B contrast=" << scAB.maxCompetenceContrast
                  << " pinchOut=ok multiBedAndTripleTrunc=ok mohoAligned=0m\n";
    }
}

void probe4TruePeakBurialVsCumulativeThrust() {
    auto p = makeMemoryPlanet(3);
    const auto& grid = *p.grid;
    const std::size_t n = std::size_t(grid.cells);
    const std::vector<double> noSlip(grid.edges.size(), 0.0);

    // Choose a continental cell right next to the equator for two clean 5 km burial/exhumation cycles.
    auto runCycle = [&](double signVel, double dtYears) {
        for (std::size_t i = 0; i < n; ++i) {
            const geometry::Vec3 u = grid.centre[i];
            const geometry::Vec3 north = normalized(geometry::Vec3{0.0, 0.0, 1.0} - u * u.z);
            p.lid.velocity[i] = (u.x > 0.45) ? north * (u.z >= 0.0 ? -signVel : signVel) : geometry::Vec3{};
        }
        auto tctx = planet::planetTectonicsContext(p);
        tectonics::updateStructuralFabric(tctx, dtYears, noSlip, nullptr);
    };

    // Cycle 1: ~5 km tectonic burial, then full ~5 km exhumation.
    runCycle(0.012, 0.45e6);
    float peakAfter1 = 0.0f, thrustAfter1 = 0.0f;
    std::size_t watchCell = n;
    for (std::size_t i = 0; i < n; ++i) {
        const auto& cf = p.tectonics.fabric.cells[i];
        if (grid.centre[i].x > 0.65 && cf.peakBurialM > peakAfter1) {
            peakAfter1 = cf.peakBurialM;
            thrustAfter1 = cf.cumulativeThrustM;
            watchCell = i;
        }
    }
    require(watchCell < n && peakAfter1 > 3'500.0f && peakAfter1 < 7'500.0f,
            "cycle 1 must record ~5 km tectonic burial");

    // Exhume completely back to surface (0 m current burial).
    runCycle(-0.016, 0.45e6);
    require(p.tectonics.fabric.cells[watchCell].currentBurialM < 0.1f * peakAfter1,
            "exhumation must reduce currentBurialM toward surface");
    const float peakAfterExhum1 = p.tectonics.fabric.cells[watchCell].peakBurialM;
    const float peakPAfter1 = p.tectonics.fabric.cells[watchCell].peakPressurePa;

    // Cycle 2: identical ~5 km tectonic burial depth again!
    runCycle(0.012, 0.45e6);
    const auto& c2 = p.tectonics.fabric.cells[watchCell];
    require(c2.cumulativeThrustM > 1.85f * thrustAfter1,
            "cumulativeThrustM must accumulate both cycles (~2x)");
    require(c2.peakBurialM <= 1.15f * peakAfterExhum1,
            "two separate burial cycles must NOT sum peakBurialM to 2x depth");
    require(c2.peakPressurePa <= 1.15f * peakPAfter1,
            "peakPressurePa must track true max depth, not summed cycles");
    std::cout << "  Probe4: peakAfter1=" << peakAfter1 << " peakAfter2=" << c2.peakBurialM
              << " thrust1=" << thrustAfter1 << " thrust2=" << c2.cumulativeThrustM << '\n';
}

void probe5HydrothermalAndIntrusivePulses() {
    auto p = makeMemoryPlanet(2);
    const std::size_t c0 = 0;
    auto& cf = p.tectonics.fabric.cells[c0];
    const auto addUnit = [&](uint32_t id, tectonics::StratigraphicLithology lith, float age, float thick) {
        tectonics::StratigraphicUnit u{};
        u.unitId = id; u.lithology = lith; u.depositionAgeYears = age; u.thicknessM = thick; u.cementation = 0.5f;
        tectonics::depositStratigraphicUnit(cf, u);
    };
    addUnit(501, tectonics::StratigraphicLithology::Limestone, 100.0e6f, 120.0f);
    addUnit(502, tectonics::StratigraphicLithology::Mudstone, 180.0e6f, 120.0f);
    addUnit(503, tectonics::StratigraphicLithology::Sandstone, 260.0e6f, 120.0f);

    // Plutonic contact pulse from base (1080 K, 200 m thermal aureole -> bakes bottom Limestone & Mudstone, spares top Sandstone).
    tectonics::applyHydrothermalIntrusivePulse(cf, 1080.0, 0.25, 310.0e6, 200.0, true);
    require(cf.strataCount == 3, "intrusive pulse must preserve all 3 stratigraphic units");
    require(cf.strata[0].intrusivePulseTempK >= 820.0f, "basal limestone receives contact-metamorphic pulse");
    require(cf.strata[2].intrusivePulseTempK < 500.0f, "distant upper sandstone stays outside high-T hornfels aureole");

    const auto col = terrain::sampleTerrain(planet::planetTerrainContext(p), p.grid->centre[c0]);
    require(terrain::solidAt(col, p.grid->centre[c0], col.ground - 50.0) == material::Material::Sandstone,
            "unbaked upper sandstone stays Sandstone");
    require(terrain::solidAt(col, p.grid->centre[c0], col.ground - 300.0) == material::Material::Marble,
            "contact-baked basal limestone transforms to Marble");

    // Intense hydrothermal fluid pulse on top unit -> OreVein mineralization (#22, #23).
    tectonics::applyHydrothermalIntrusivePulse(cf, 620.0, 0.90, 320.0e6, 300.0, false);
    const auto colHydro = terrain::sampleTerrain(planet::planetTerrainContext(p), p.grid->centre[c0]);
    require(terrain::solidAt(colHydro, p.grid->centre[c0], colHydro.ground - 40.0) == material::Material::OreVein,
            "strong hydrothermal alteration produces OreVein while preserving depositional age");
    require(cf.strata[2].depositionAgeYears == 260.0e6f, "hydrothermal pulse preserves depositional age");
    std::cout << "  Probe5: contactMarble=ok hydroOreVein=ok\n";
}

void probe6CheckpointAndWorkerDeterminism() {
    // Use L4 (2562 cells, >= 512 faults) so parallelFor paths in updateStructuralFabric,
    // advectFaults, and moveCrust are all exercised under 1 vs 4 workers!
    const auto runOnce = [](core::Workers* workers) {
        auto p = makeMemoryPlanet(4);
        const auto& grid = *p.grid;
        const std::size_t n = std::size_t(grid.cells);
        for (std::size_t i = 0; i < n; ++i) {
            const geometry::Vec3 u = grid.centre[i];
            const geometry::Vec3 north = normalized(geometry::Vec3{0.0, 0.0, 1.0} - u * u.z);
            // Multi-latitude opposing convergence bands produce >= 512 active faults on L4.
            const double band = (std::abs(u.z) < 0.25 || std::abs(u.z) > 0.55) ? 1.0 : -1.0;
            p.lid.velocity[i] = north * (u.z >= 0.0 ? -0.04 * band : 0.04 * band);
            auto& cf = p.tectonics.fabric.cells[i];
            tectonics::StratigraphicUnit u1{};
            u1.unitId = 901; u1.lithology = tectonics::StratigraphicLithology::Limestone;
            u1.depositionAgeYears = 100.0e6f; u1.thicknessM = 150.0f;
            tectonics::depositStratigraphicUnit(cf, u1);
            tectonics::StratigraphicUnit u2{};
            u2.unitId = 902; u2.lithology = tectonics::StratigraphicLithology::Sandstone;
            u2.depositionAgeYears = 200.0e6f; u2.thicknessM = 100.0f;
            tectonics::depositStratigraphicUnit(cf, u2);
            if (i % 5 == 0) tectonics::erodeStratigraphicColumn(cf, 120.0);
        }
        auto tctx = planet::planetTectonicsContext(p);
        const std::vector<double> noSlip(grid.edges.size(), 0.0);
        tectonics::updateStructuralFabric(tctx, 2.0e6, noSlip, workers);

        const auto flux = solidRotationFlux(grid, {0.0, 0.0, 0.04 / 10.0e6}, p.lid.velocity);
        auto trCtx = planet::planetCrustTransportContext(p);
        tectonics::moveCrust(trCtx, flux, 5.0e6, workers, false);
        return p;
    };

    core::Workers w1(1), w4(4);
    const auto p1 = runOnce(&w1);
    const auto p4 = runOnce(&w4);
    require(p1.tectonics.fabric.faults.size() >= 512,
            "L4 determinism test must exceed 512 faults to exercise parallelFor in advectFaults");
    require(p1.tectonics.fabric.faults == p4.tectonics.fabric.faults,
            "AdvectedFaults must be bit-exact 1 vs 4 workers under parallelFor");
    require(p1.tectonics.fabric.faultCellOffsets == p4.tectonics.fabric.faultCellOffsets
            && p1.tectonics.fabric.faultCellIndices == p4.tectonics.fabric.faultCellIndices,
            "Fault CSR index must be bit-exact 1 vs 4 workers");
    for (std::size_t i = 0; i < p1.tectonics.fabric.cells.size(); ++i) {
        const auto& a = p1.tectonics.fabric.cells[i];
        const auto& b = p4.tectonics.fabric.cells[i];
        require(a.familyCount == b.familyCount && a.families == b.families
                && a.strataCount == b.strataCount && a.strata == b.strata
                && a.currentBurialM == b.currentBurialM && a.peakBurialM == b.peakBurialM
                && a.peakPressurePa == b.peakPressurePa && a.peakTempK == b.peakTempK
                && a.erodedStrataTopM == b.erodedStrataTopM && a.truncatedUnitId == b.truncatedUnitId
                && a.truncatedAgeYears == b.truncatedAgeYears,
                "CellFabric geological memory must be bit-exact 1 vs 4 workers");
    }

    // Checkpoint round-trip bit-exactness.
    const auto bytes = planet::serializePlanet(p1);
    const auto loaded = planet::deserializePlanet(bytes);
    require(loaded.has_value(), "checkpoint with #67 geological memory must deserialize");
    require(loaded->tectonics.fabric.nextFaultId == p1.tectonics.fabric.nextFaultId, "nextFaultId round-trip");
    require(loaded->tectonics.fabric.faults == p1.tectonics.fabric.faults, "AdvectedFaults round-trip bit-exact");
    require(loaded->tectonics.fabric.faultCellOffsets == p1.tectonics.fabric.faultCellOffsets
            && loaded->tectonics.fabric.faultCellIndices == p1.tectonics.fabric.faultCellIndices,
            "Fault CSR index rebuilt identically after checkpoint load");
    for (std::size_t i = 0; i < p1.tectonics.fabric.cells.size(); ++i) {
        const auto& a = p1.tectonics.fabric.cells[i];
        const auto& b = loaded->tectonics.fabric.cells[i];
        require(a.familyCount == b.familyCount && a.families == b.families
                && a.strataCount == b.strataCount && a.strata == b.strata
                && a.currentBurialM == b.currentBurialM && a.peakBurialM == b.peakBurialM
                && a.peakPressurePa == b.peakPressurePa && a.peakTempK == b.peakTempK
                && a.erodedStrataTopM == b.erodedStrataTopM && a.truncatedUnitId == b.truncatedUnitId
                && a.truncatedAgeYears == b.truncatedAgeYears,
                "CellFabric geological memory must round-trip bit-exact through checkpoint");
    }

    // Reviewer regression (#9): corrupt geological-memory fields must be rejected on load.
    {
        auto badPeak = p1;
        badPeak.tectonics.fabric.cells[0].currentBurialM = 8'000.0f;
        badPeak.tectonics.fabric.cells[0].peakBurialM = 2'000.0f;
        require(!planet::deserializePlanet(planet::serializePlanet(badPeak)).has_value(),
                "checkpoint with peakBurialM < currentBurialM must be rejected");

        auto badFault = p1;
        badFault.tectonics.fabric.faults[0].id = badFault.tectonics.fabric.nextFaultId;
        require(!planet::deserializePlanet(planet::serializePlanet(badFault)).has_value(),
                "checkpoint with fault id >= nextFaultId must be rejected");
    }
    std::cout << "  Probe6: L4 faults=" << p1.tectonics.fabric.faults.size()
              << " checkpointBytes=" << bytes.size() << " bitExact=true corruptRejected=true\n";
}

void probe7StratigraphicVolumeConservationAndSeventhLayerMerge() {
    // Part A: Area-weighted stratigraphic volume conservation (repro of transport_stock.cpp).
    {
        auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec{2, 2, 2});
        const auto& g = *p.grid;
        const std::size_t n = std::size_t(g.cells);
        p.crust.felsic.assign(n, 0.0);
        p.crust.basalt.assign(n, 0.0);
        p.crust.basaltSediment.assign(n, 0.0);
        p.crust.sediment.assign(n, 0.0);
        p.lid.solidLid.assign(n, 1000.0f);
        p.tectonics.fabric.cells.assign(n, {});
        const std::size_t a = std::size_t(g.edges[0].left);
        const std::size_t b = std::size_t(g.edges[0].right);
        p.crust.sediment[a] = g.area[a] * 100.0;
        tectonics::StratigraphicUnit u{};
        u.unitId = 12;
        u.thicknessM = 100.0;
        u.lithology = tectonics::StratigraphicLithology::Sandstone;
        tectonics::depositStratigraphicUnit(p.tectonics.fabric.cells[a], u);

        const double before = p.crust.sediment[a];
        std::vector<double> flux(g.edges.size(), 0.0);
        flux[0] = g.area[a] * 0.25;
        auto ctx = planet::planetCrustTransportContext(p);
        tectonics::moveCrust(ctx, flux, 1.0, nullptr);

        const auto& src = p.tectonics.fabric.cells[a];
        const auto& dst = p.tectonics.fabric.cells[b];
        require(src.strataCount == 1 && dst.strataCount == 1,
                "advected sandstone unit must be present on both donor and receiver");
        const double bedAfter = g.area[a] * src.strata[0].thicknessM + g.area[b] * dst.strata[0].thicknessM;
        const double relErr = std::abs(bedAfter - before) / before;
        require(relErr < 1.0e-12, "stratigraphic bed volume sum(A_i * h_u) must conserve to < 1e-12");
        require(std::abs(src.strata[0].thicknessM - p.crust.sediment[a] / g.area[a]) < 1.0e-12
                && std::abs(dst.strata[0].thicknessM - p.crust.sediment[b] / g.area[b]) < 1.0e-12,
                "donor and receiver stratigraphic thicknesses must match physical sediment stock thickness");

        // Multi-substep non-uniform lid thickness must still conserve sum(A_i * h_u) to < 1e-12.
        p.lid.solidLid[b] = 5000.0f;
        flux[0] = g.area[a] * 1.4; // exceeds MaxTransportOutflow -> forces >= 2 substeps
        tectonics::moveCrust(ctx, flux, 1.0, nullptr);
        double multiAfter = 0.0;
        for (std::size_t i = 0; i < n; ++i)
            for (uint8_t k = 0; k < p.tectonics.fabric.cells[i].strataCount; ++k)
                multiAfter += g.area[i] * p.tectonics.fabric.cells[i].strata[k].thicknessM;
        require(std::abs(multiAfter - before) / before < 1.0e-12,
                "multi-substep advection with non-uniform lid thickness must conserve stratigraphic volume to < 1e-12");
    }

    // Part B: 7th-layer merge preserves rock-type totals without merging distinct lithologies.
    {
        tectonics::CellFabric col{};
        for (int e = 0; e < 7; ++e) {
            tectonics::StratigraphicUnit u{};
            u.unitId = uint32_t(8000 + e);
            u.lithology = (e % 2 == 0) ? tectonics::StratigraphicLithology::Sandstone
                                       : tectonics::StratigraphicLithology::Mudstone;
            u.grainClass = (e % 2 == 0) ? tectonics::StratigraphicGrainClass::FelsicCoarse
                                        : tectonics::StratigraphicGrainClass::FelsicFine;
            u.depositionAgeYears = float((e + 1) * 1.0e6);
            u.thicknessM = 25.0;
            tectonics::depositStratigraphicUnit(col, u);
        }
        require(col.strataCount == tectonics::MaxStratigraphicUnits,
                "7 alternating episodes fill the 6-slot stratigraphic stack");
        double totalM = 0.0, sandM = 0.0, mudM = 0.0;
        for (uint8_t k = 0; k < col.strataCount; ++k) {
            totalM += col.strata[k].thicknessM;
            if (col.strata[k].lithology == tectonics::StratigraphicLithology::Sandstone)
                sandM += col.strata[k].thicknessM;
            else if (col.strata[k].lithology == tectonics::StratigraphicLithology::Mudstone)
                mudM += col.strata[k].thicknessM;
            if (k + 1 < col.strataCount) {
                require(col.strata[k].depositionAgeYears <= col.strata[k + 1].depositionAgeYears,
                        "7th-layer merge preserves ascending depositional chronology");
            }
        }
        require(std::abs(totalM - 175.0) < 1.0e-12 && std::abs(sandM - 100.0) < 1.0e-12
                && std::abs(mudM - 75.0) < 1.0e-12,
                "7 alternating episodes conserve exact per-lithology thickness without cross-lithology merging");
        require(col.strata[col.strataCount - 1].lithology == tectonics::StratigraphicLithology::Sandstone
                && col.strata[col.strataCount - 1].depositionAgeYears == 7.0e6f
                && col.strata[col.strataCount - 2].lithology == tectonics::StratigraphicLithology::Mudstone
                && col.strata[col.strataCount - 2].depositionAgeYears == 6.0e6f,
                "youngest alternating surface units remain unmerged on top");

        // Adjacent same-lithology beds must merge before any non-adjacent or dissimilar beds.
        tectonics::CellFabric adj{};
        const tectonics::StratigraphicLithology seq[7] = {
            tectonics::StratigraphicLithology::Sandstone,
            tectonics::StratigraphicLithology::Sandstone,
            tectonics::StratigraphicLithology::Mudstone,
            tectonics::StratigraphicLithology::Limestone,
            tectonics::StratigraphicLithology::Conglomerate,
            tectonics::StratigraphicLithology::VolcanicBasalt,
            tectonics::StratigraphicLithology::Evaporite,
        };
        for (int e = 0; e < 7; ++e) {
            tectonics::StratigraphicUnit u{};
            u.unitId = uint32_t(9000 + e);
            u.lithology = seq[e];
            u.depositionAgeYears = float((e + 1) * 40.0e6);
            u.thicknessM = 30.0;
            tectonics::depositStratigraphicUnit(adj, u);
        }
        require(adj.strataCount == 6
                && adj.strata[0].lithology == tectonics::StratigraphicLithology::Sandstone
                && std::abs(adj.strata[0].thicknessM - 60.0) < 1.0e-12
                && adj.strata[1].lithology == tectonics::StratigraphicLithology::Mudstone
                && adj.strata[5].lithology == tectonics::StratigraphicLithology::Evaporite,
                "adjacent same-lithology beds merge first, keeping all 5 other distinct lithologies intact");

        // Regression (seventh_layer.cpp): 6 distinct 25 m lithologies + 7th 25 m Sandstone must merge
        // the two Sandstones (50 m Sandstone, 25 m Limestone), NOT dissimilar Sandstone + Limestone!
        tectonics::CellFabric sev{};
        const std::array<tectonics::StratigraphicLithology, 7> sevSeq{
            tectonics::StratigraphicLithology::Sandstone,
            tectonics::StratigraphicLithology::Limestone,
            tectonics::StratigraphicLithology::Mudstone,
            tectonics::StratigraphicLithology::Conglomerate,
            tectonics::StratigraphicLithology::VolcanicBasalt,
            tectonics::StratigraphicLithology::Evaporite,
            tectonics::StratigraphicLithology::Sandstone,
        };
        for (std::size_t e = 0; e < sevSeq.size(); ++e) {
            tectonics::StratigraphicUnit u{};
            u.unitId = uint32_t(e + 1);
            u.depositionAgeYears = float(40.0e6 * double(e + 1));
            u.lithology = sevSeq[e];
            u.thicknessM = 25.0;
            tectonics::depositStratigraphicUnit(sev, u);
        }
        require(sev.strataCount == tectonics::MaxStratigraphicUnits,
                "seventh_layer regression produces 6 stored stratigraphic units");
        std::array<double, 9> lithTot{};
        for (uint8_t k = 0; k < sev.strataCount; ++k) {
            lithTot[std::size_t(sev.strata[k].lithology)] += sev.strata[k].thicknessM;
            if (k + 1 < sev.strataCount)
                require(sev.strata[k].depositionAgeYears <= sev.strata[k + 1].depositionAgeYears,
                        "seventh_layer regression keeps ascending depositional ages");
        }
        require(std::abs(lithTot[std::size_t(tectonics::StratigraphicLithology::Sandstone)] - 50.0) < 1.0e-12
                && std::abs(lithTot[std::size_t(tectonics::StratigraphicLithology::Limestone)] - 25.0) < 1.0e-12
                && std::abs(lithTot[std::size_t(tectonics::StratigraphicLithology::Mudstone)] - 25.0) < 1.0e-12
                && std::abs(lithTot[std::size_t(tectonics::StratigraphicLithology::Conglomerate)] - 25.0) < 1.0e-12
                && std::abs(lithTot[std::size_t(tectonics::StratigraphicLithology::VolcanicBasalt)] - 25.0) < 1.0e-12
                && std::abs(lithTot[std::size_t(tectonics::StratigraphicLithology::Evaporite)] - 25.0) < 1.0e-12,
                "seventh_layer regression merges incoming Sandstone with older Sandstone (50 m Sandstone, 25 m each other)");
        require(sev.strata[5].lithology == tectonics::StratigraphicLithology::Sandstone
                && sev.strata[5].depositionAgeYears == 280.0e6f
                && sev.strata[4].lithology == tectonics::StratigraphicLithology::Evaporite
                && sev.strata[4].depositionAgeYears == 240.0e6f,
                "seventh_layer same-lithology merge keeps fresh youngest Sandstone at the surface above Evaporite");
    }

    // Part C: Gradient-consistent stratigraphic advection (repro of transport_gradient.cpp) +
    //         conservative advection of 4-class surfaceGrainShares across moveCrust.
    {
        auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec{2, 2, 2});
        const auto& g = *p.grid;
        const std::size_t n = std::size_t(g.cells);
        p.crust.felsic.assign(n, 0.0);
        p.crust.basalt.assign(n, 0.0);
        p.crust.basaltSediment.assign(n, 0.0);
        p.crust.sediment.assign(n, 0.0);
        p.crust.surfaceGrainShares.assign(n, {1.0f, 0.0f, 0.0f, 0.0f});
        p.lid.solidLid.assign(n, 1000.0f);
        p.tectonics.fabric.cells.assign(n, {});
        const auto maxGrad = std::max_element(g.edges.begin(), g.edges.end(), [&](const auto& ea, const auto& eb) {
            return std::abs(g.centre[std::size_t(ea.left)].y - g.centre[std::size_t(ea.right)].y)
                 < std::abs(g.centre[std::size_t(eb.left)].y - g.centre[std::size_t(eb.right)].y);
        });
        const std::size_t a = std::size_t(maxGrad->left);
        const std::size_t b = std::size_t(maxGrad->right);
        for (std::size_t i = 0; i < n; ++i) {
            tectonics::StratigraphicUnit u{};
            u.unitId = 12;
            u.thicknessM = 100.0 + 80.0 * g.centre[i].y;
            u.lithology = tectonics::StratigraphicLithology::Sandstone;
            p.crust.sediment[i] = g.area[i] * u.thicknessM;
            tectonics::depositStratigraphicUnit(p.tectonics.fabric.cells[i], u);
        }
        p.crust.surfaceGrainShares[a] = {0.0f, 0.0f, 0.0f, 1.0f}; // pure gravel on donor a, pure clay on receiver b
        const double before = p.crust.sediment[a] + p.crust.sediment[b];
        const double gravelBefore = p.crust.sediment[a];
        const double clayBefore = p.crust.sediment[b];
        std::vector<double> flux(g.edges.size(), 0.0);
        flux[std::size_t(maxGrad - g.edges.begin())] = g.area[a] * 0.25;
        auto ctx = planet::planetCrustTransportContext(p);
        tectonics::moveCrust(ctx, flux, 1.0, nullptr);

        const auto& src = p.tectonics.fabric.cells[a];
        const auto& dst = p.tectonics.fabric.cells[b];
        const double bedAfter = g.area[a] * src.strata[0].thicknessM + g.area[b] * dst.strata[0].thicknessM;
        const double donorErr = std::abs(src.strata[0].thicknessM - p.crust.sediment[a] / g.area[a]);
        const double recvErr = std::abs(dst.strata[0].thicknessM - p.crust.sediment[b] / g.area[b]);
        require(std::abs(bedAfter - before) / before < 1.0e-12
                && donorErr < 1.0e-11 && recvErr < 1.0e-11,
                "gradient-consistent stratigraphic advection matches physical sediment thickness locally & globally");
        // Verify conservative advection of 4-class surfaceGrainShares.
        const double gravelAfter = p.crust.sediment[a] * double(p.crust.surfaceGrainShares[a][3])
            + p.crust.sediment[b] * double(p.crust.surfaceGrainShares[b][3]);
        const double clayAfter = p.crust.sediment[a] * double(p.crust.surfaceGrainShares[a][0])
            + p.crust.sediment[b] * double(p.crust.surfaceGrainShares[b][0]);
        require(p.crust.surfaceGrainShares[a][3] > 0.999f && p.crust.surfaceGrainShares[a][0] < 1.0e-6f
                && p.crust.surfaceGrainShares[b][3] > 0.10f && p.crust.surfaceGrainShares[b][0] > 0.50f
                && std::abs(gravelAfter - gravelBefore) / gravelBefore < 1.0e-6
                && std::abs(clayAfter - clayBefore) / clayBefore < 1.0e-6,
                "moveCrust conservatively advects 4-class surfaceGrainShares without blurring donor or losing class mass");

        // Regression (grain_advect.cpp): advecting known gravel into unclassified receiver sediment
        // weights existing receiver sediment with default shares instead of overwriting the full column.
        {
            auto pG = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec{2, 2, 2});
            const auto& gG = *pG.grid;
            const std::size_t nG = std::size_t(gG.cells);
            pG.crust.felsic.assign(nG, 0.0);
            pG.crust.basalt.assign(nG, 0.0);
            pG.crust.sediment.assign(nG, 0.0);
            pG.crust.basaltSediment.assign(nG, 0.0);
            pG.lid.solidLid.assign(nG, 1000.0f);
            pG.crust.surfaceGrainShares.assign(nG, {});
            pG.crust.basaltSurfaceGrainShares.assign(nG, {});
            const std::size_t ga = std::size_t(gG.edges[0].left), gb = std::size_t(gG.edges[0].right);
            pG.crust.sediment[ga] = gG.area[ga] * 100.0;
            pG.crust.sediment[gb] = gG.area[gb] * 100.0;
            pG.crust.surfaceGrainShares[ga] = {0.0f, 0.0f, 0.0f, 1.0f}; // gb left unclassified {0,0,0,0}
            pG.crust.basaltSediment[ga] = gG.area[ga] * 100.0;
            pG.crust.basaltSediment[gb] = gG.area[gb] * 100.0;
            pG.crust.basaltSurfaceGrainShares[ga] = {1.0f, 0.0f, 0.0f, 0.0f}; // pure basalt clay on donor
            const double expectedGravel = pG.crust.sediment[ga] * 1.0 + pG.crust.sediment[gb] * 0.05;
            const double expectedBasaltClay = pG.crust.basaltSediment[ga] * 1.0 + pG.crust.basaltSediment[gb] * 0.35;
            std::vector<double> gFlux(gG.edges.size(), 0.0);
            gFlux[0] = gG.area[ga] * 0.25;
            auto gCtx = planet::planetCrustTransportContext(pG);
            tectonics::moveCrust(gCtx, gFlux, 1.0, nullptr);
            const double gotGravel = pG.crust.sediment[ga] * double(pG.crust.surfaceGrainShares[ga][3])
                + pG.crust.sediment[gb] * double(pG.crust.surfaceGrainShares[gb][3]);
            const double gotBasaltClay = pG.crust.basaltSediment[ga] * double(pG.crust.basaltSurfaceGrainShares[ga][0])
                + pG.crust.basaltSediment[gb] * double(pG.crust.basaltSurfaceGrainShares[gb][0]);
            require(pG.crust.surfaceGrainShares[gb][3] < 0.30f
                    && std::abs(gotGravel - expectedGravel) / expectedGravel < 1.0e-6
                    && pG.crust.basaltSurfaceGrainShares[gb][0] < 0.55f
                    && std::abs(gotBasaltClay - expectedBasaltClay) / expectedBasaltClay < 1.0e-6,
                    "unclassified receiver sediment is weighted by default cover shares during advection");
        }

        // Regression (transport_composition_gradient.cpp): opposite felsic Sandstone vs basalt Mudstone
        // gradients advect each unit with its own host composition fraction (<1e-11 m local error).
        {
            auto pC = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec{2, 2, 2});
            const auto& gC = *pC.grid;
            const std::size_t nC = std::size_t(gC.cells);
            pC.crust.felsic.assign(nC, 0.0);
            pC.crust.basalt.assign(nC, 0.0);
            pC.crust.sediment.assign(nC, 0.0);
            pC.crust.basaltSediment.assign(nC, 0.0);
            pC.lid.solidLid.assign(nC, 1000.0f);
            pC.tectonics.fabric.cells.assign(nC, {});
            const auto mg = std::max_element(gC.edges.begin(), gC.edges.end(), [&](const auto& ea, const auto& eb) {
                return std::abs(gC.centre[std::size_t(ea.left)].y - gC.centre[std::size_t(ea.right)].y)
                     < std::abs(gC.centre[std::size_t(eb.left)].y - gC.centre[std::size_t(eb.right)].y);
            });
            const std::size_t ca = std::size_t(mg->left), cb = std::size_t(mg->right);
            for (std::size_t i = 0; i < nC; ++i) {
                tectonics::StratigraphicUnit u{};
                u.unitId = 12; u.thicknessM = 100.0 + 80.0 * gC.centre[i].y;
                u.lithology = tectonics::StratigraphicLithology::Sandstone;
                u.provenanceFelsicShare = 1.0f;
                pC.crust.sediment[i] = gC.area[i] * u.thicknessM;
                tectonics::depositStratigraphicUnit(pC.tectonics.fabric.cells[i], u);
                u.unitId = 13; u.thicknessM = 100.0 - 80.0 * gC.centre[i].y;
                u.lithology = tectonics::StratigraphicLithology::Mudstone;
                u.provenanceFelsicShare = 0.0f; u.depositionAgeYears = 1.0e6f;
                pC.crust.basaltSediment[i] = gC.area[i] * u.thicknessM;
                tectonics::depositStratigraphicUnit(pC.tectonics.fabric.cells[i], u);
            }
            std::vector<double> cFlux(gC.edges.size(), 0.0);
            cFlux[std::size_t(mg - gC.edges.begin())] = gC.area[ca] * 0.25;
            auto cCtx = planet::planetCrustTransportContext(pC);
            tectonics::moveCrust(cCtx, cFlux, 1.0, nullptr);
            for (std::size_t i : {ca, cb}) {
                double sand = 0.0, mud = 0.0;
                const auto& cf = pC.tectonics.fabric.cells[i];
                for (uint8_t k = 0; k < cf.strataCount; ++k) {
                    if (cf.strata[k].unitId == 12) sand += cf.strata[k].thicknessM;
                    if (cf.strata[k].unitId == 13) mud += cf.strata[k].thicknessM;
                }
                require(std::abs(sand - pC.crust.sediment[i] / gC.area[i]) < 1.0e-11
                        && std::abs(mud - pC.crust.basaltSediment[i] / gC.area[i]) < 1.0e-11,
                        "per-composition stratigraphic advection matches physical felsic & basalt sediment to <1e-11 m");
            }
        }
    }

    // Part D: SubductionStep passes local subducted basalt fraction in [0, 1] across BOTH direct
    //         sink AND newly formed staged slab segments (zero on remote non-subducting cells).
    {
        auto p = planet::evolvePlanet(6709, 0.0, grid::PlanetaryGridSpec{2, 2, 2});
        const auto& g = *p.grid;
        const std::size_t n = std::size_t(g.cells);
        p.state.magmaOceanClosed = true;
        p.state.lithosphereM = 90'000.0;
        p.state.mantlePotentialKelvin = 1600.0;
        p.state.surfacePressurePa = 101'325.0;
        p.climate.surfaceKelvin = 288.0;
        p.tectonics.nucleated = true;
        p.tectonics.underthrust.clear();
        p.tectonics.slabBasalt.assign(n, {});
        p.tectonics.slabPullMass.assign(n, {});
        p.tectonics.damage.assign(n, 0.8f);
        p.lid.solidLid.assign(n, 90'000.0f);
        p.lid.velocity.assign(n, geometry::Vec3{});
        p.crust.magmaShare.assign(n, 0.0f);
        p.crust.felsic.assign(n, 0.0);
        p.crust.basalt.assign(n, 0.0);
        p.crust.sediment.assign(n, 0.0);
        p.crust.basaltSediment.assign(n, 0.0);
        p.crust.crustAge.assign(n, 150.0e6f);
        p.crust.basement.assign(n, petrology::Basement::Oceanic);
        p.topography.elevation.assign(n, -4000.0f);
        p.mantleTemp.assign(n, 0.0f);
        p.ocean.seaLevel = 0.0;
        p.ocean.surfaceWater = 1.0e18;
        p.ocean.oceanWet.assign(n, 1);
        p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        for (std::size_t i = 0; i < n; ++i) p.crust.basalt[i] = 7'000.0 * g.area[i];
        const std::size_t donor = std::size_t(g.edges[0].left);
        const std::size_t over = std::size_t(g.edges[0].right);
        p.crust.felsic[over] = 35'000.0 * g.area[over];
        p.crust.basement[over] = petrology::Basement::Craton;
        p.topography.elevation[over] = 1000.0f;
        p.ocean.oceanWet[over] = 0;
        const geometry::Vec3 dir = g.edges[0].normal;
        p.lid.velocity[donor] = dir * 0.06;
        p.lid.velocity[over] = dir * -0.06;
        std::vector<double> compression(g.edges.size(), 0.0);
        compression[0] = 5.0e13;
        std::vector<double> edgeFlux(g.edges.size(), 0.0);
        edgeFlux[0] = 0.12 * g.edges[0].length;
        const double initialDonorBasalt = p.crust.basalt[donor];
        p.carbon.carbonateMol = 1.0e18;

        static std::vector<double> capturedFracs;
        capturedFracs.clear();
        auto scx = planet::planetSubductionContext(p);
        scx.applySlabCarbon = [](const tectonics::SlabCarbonLedger&, const tectonics::SubductionCarbonStep&,
                                 std::span<const double> localFracs) {
            capturedFracs.assign(localFracs.begin(), localFracs.end());
        };
        tectonics::subductCrust(scx, 1.0e5, nullptr, compression, {}, edgeFlux);
        const double expectedFrac = (initialDonorBasalt - p.crust.basalt[donor]) / initialDonorBasalt;
        require(!p.tectonics.underthrust.empty() && capturedFracs.size() == n
                && expectedFrac > 0.0 && std::abs(capturedFracs[donor] - expectedFrac) < 1.0e-12
                && capturedFracs[over] == 0.0,
                "SubductionStep passes exact local subducted basalt fraction in [0,1] for newly formed slab segments");
    }
    std::cout << "  Probe7: strataVolConservation(<1e-12)=ok seventhLayerSameLithMerge=ok gradientSync=ok subductLocalFrac=ok\n";
}

void probe8AuditStratifiedCutAdvectionAndSubduction() {
    // Part A: Top-down vertical erosion slice consistency between cutCover and stratigraphy.
    // 100 m felsic sandstone over 100 m basalt mudstone: eroding 50% bulk cover (or exact top 100 m)
    // removes the top felsic layer first in BOTH physical crust AND strata, leaving 100% basalt in BOTH.
    {
        const double area = 1.0e10;
        const auto makeStacked = [&]() {
            tectonics::CrustState crust{};
            crust.sediment = {100.0 * area};
            crust.basaltSediment = {100.0 * area};
            crust.surfaceGrainShares = {{0.0f, 0.0f, 0.8f, 0.2f}};
            crust.basaltSurfaceGrainShares = {{0.4375f, 0.5625f, 0.0f, 0.0f}};
            tectonics::CellFabric cf{};
            tectonics::StratigraphicUnit bot{};
            bot.unitId = 801; bot.lithology = tectonics::StratigraphicLithology::Mudstone;
            bot.grainClass = tectonics::StratigraphicGrainClass::BasaltFine;
            bot.depositionAgeYears = 100.0e6f; bot.thicknessM = 100.0; bot.provenanceFelsicShare = 0.0f;
            tectonics::depositStratigraphicUnit(cf, bot);
            tectonics::StratigraphicUnit top{};
            top.unitId = 802; top.lithology = tectonics::StratigraphicLithology::Sandstone;
            top.grainClass = tectonics::StratigraphicGrainClass::FelsicCoarse;
            top.depositionAgeYears = 200.0e6f; top.thicknessM = 100.0; top.provenanceFelsicShare = 1.0f;
            tectonics::depositStratigraphicUnit(cf, top);
            return std::pair{crust, cf};
        };

        // 1) Exact 50% bulk volume cut (Review.md #66 P1): leaves 0 m felsic and identical basalt in BOTH.
        {
            auto [crust, cf] = makeStacked();
            const double halfBulk = 0.5 * tectonics::sedimentVolume(crust, 0);
            std::array<double, 4> fG{}, bG{};
            const auto cut = tectonics::cutCover(crust, 0, halfBulk, area, cf, &fG, &bG);
            double strataF = 0.0, strataB = 0.0;
            for (uint8_t k = 0; k < cf.strataCount; ++k) {
                const double p = std::clamp(double(cf.strata[k].provenanceFelsicShare), 0.0, 1.0);
                strataF += cf.strata[k].thicknessM * p;
                strataB += cf.strata[k].thicknessM * (1.0 - p);
            }
            const double physF = crust.sediment[0] / area;
            const double physB = crust.basaltSediment[0] / area;
            require(physF == 0.0 && strataF == 0.0 && cf.strataCount == 1 && cf.strata[0].unitId == 801
                    && std::abs(physB - strataB) < 1.0e-12 && std::abs(cut.volume - halfBulk) < 1.0e-9 * halfBulk
                    && std::abs((fG[2] + fG[3]) - cut.felsic) < 1.0e-12 * cut.felsic
                    && std::abs((bG[0] + bG[1]) - cut.basalt) < 1.0e-12 * cut.basalt,
                    "50% cover cut removes top felsic layer first and leaves 100% basalt identically in crust and strata");
        }

        // 2) Exact top 100 m felsic bulk volume cut: leaves exact 0 m felsic and 100 m basalt in BOTH.
        {
            auto [crust, cf] = makeStacked();
            const double topBulk = tectonics::sedimentVolume(100.0 * area, 0.0);
            const auto cut = tectonics::cutCover(crust, 0, topBulk, area, cf);
            require(std::abs(cut.felsic - 100.0 * area) < 1.0e-12 * (100.0 * area) && cut.basalt == 0.0
                    && crust.sediment[0] == 0.0 && std::abs(crust.basaltSediment[0] - 100.0 * area) < 1.0e-12 * (100.0 * area)
                    && cf.strataCount == 1 && cf.strata[0].unitId == 801 && std::abs(cf.strata[0].thicknessM - 100.0) < 1.0e-12,
                    "top-100m cut removes 100 m felsic and 0 m basalt identically in crust and strata");
        }

        // 3) Same-lithology grain-size horizon: 100 m felsic coarse Sandstone over 100 m felsic fine Mudstone.
        {
            tectonics::CrustState crust{};
            crust.sediment = {200.0 * area};
            crust.basaltSediment = {0.0};
            crust.surfaceGrainShares = {{0.1667f, 0.3333f, 0.40f, 0.10f}};
            tectonics::CellFabric cf{};
            tectonics::StratigraphicUnit fine{};
            fine.unitId = 803; fine.lithology = tectonics::StratigraphicLithology::Mudstone;
            fine.grainClass = tectonics::StratigraphicGrainClass::FelsicFine;
            fine.depositionAgeYears = 100.0e6f; fine.thicknessM = 100.0; fine.provenanceFelsicShare = 1.0f;
            tectonics::depositStratigraphicUnit(cf, fine);
            tectonics::StratigraphicUnit coarse{};
            coarse.unitId = 804; coarse.lithology = tectonics::StratigraphicLithology::Sandstone;
            coarse.grainClass = tectonics::StratigraphicGrainClass::FelsicCoarse;
            coarse.depositionAgeYears = 200.0e6f; coarse.thicknessM = 100.0; coarse.provenanceFelsicShare = 1.0f;
            tectonics::depositStratigraphicUnit(cf, coarse);
            std::array<double, 4> fG{}, bG{};
            const auto cut = tectonics::cutCover(crust, 0, tectonics::sedimentVolume(100.0 * area, 0.0), area, cf, &fG, &bG);
            require(fG[0] == 0.0 && fG[1] == 0.0 && std::abs((fG[2] + fG[3]) - cut.felsic) < 1.0e-12 * cut.felsic
                    && crust.surfaceGrainShares[0][2] == 0.0f && crust.surfaceGrainShares[0][3] == 0.0f
                    && crust.surfaceGrainShares[0][0] > 0.3f && crust.surfaceGrainShares[0][1] > 0.6f,
                    "top-down cut extracts coarse sandstone grains first and exposes fine mudstone shares");
        }
    }

    // Part B: Mixed-layer advection composition preservation (50:50 layer with 20% felsic / 30% basalt outflow).
    {
        tectonics::ColumnFabricMemory initMem{}, remMem{}, outMem{};
        initMem.strata[0].unitId = 810;
        initMem.strata[0].lithology = tectonics::StratigraphicLithology::Mudstone;
        initMem.strata[0].thicknessM = 100.0;
        initMem.strata[0].provenanceFelsicShare = 0.5f;
        initMem.strataWeight[0] = 100.0;
        remMem = initMem;
        std::array<double, tectonics::MaxStratigraphicUnits> remF{50.0}, remB{50.0};
        tectonics::StrataShipFracs fracs{};
        fracs.felsicSed = 0.20;
        fracs.basaltSed = 0.30;
        tectonics::splitFabricMemoryShare(initMem, remMem, outMem, 0, 1, 0.25, fracs, &remF, &remB);
        const double shipF = outMem.strataWeight[0] * double(outMem.strata[0].provenanceFelsicShare);
        const double shipB = outMem.strataWeight[0] * (1.0 - double(outMem.strata[0].provenanceFelsicShare));
        const double stayF = remMem.strataWeight[0] * double(remMem.strata[0].provenanceFelsicShare);
        const double stayB = remMem.strataWeight[0] * (1.0 - double(remMem.strata[0].provenanceFelsicShare));
        require(std::abs(outMem.strataWeight[0] - 25.0) < 1.0e-12 && std::abs(remMem.strataWeight[0] - 75.0) < 1.0e-12
                && std::abs(shipF - 10.0) < 1.0e-6 && std::abs(shipB - 15.0) < 1.0e-6
                && std::abs(stayF - 40.0) < 1.0e-5 && std::abs(stayB - 35.0) < 1.0e-5,
                "mixed 50:50 layer with 20%/30% outflow ships 10:15 (40%/60%) and leaves 40:35 on donor");

        // End-to-end moveCrust with a single 50:50 mixed layer under opposing felsic/basalt spatial gradients.
        auto pM = planet::evolvePlanet(43, 0.0, grid::PlanetaryGridSpec{2, 2, 2});
        const auto& gM = *pM.grid;
        const std::size_t nM = std::size_t(gM.cells);
        pM.crust.felsic.assign(nM, 0.0); pM.crust.basalt.assign(nM, 0.0);
        pM.crust.sediment.assign(nM, 0.0); pM.crust.basaltSediment.assign(nM, 0.0);
        pM.lid.solidLid.assign(nM, 1000.0f);
        pM.tectonics.fabric.cells.assign(nM, {});
        const auto mg = std::max_element(gM.edges.begin(), gM.edges.end(), [&](const auto& ea, const auto& eb) {
            return std::abs(gM.centre[std::size_t(ea.left)].y - gM.centre[std::size_t(ea.right)].y)
                 < std::abs(gM.centre[std::size_t(eb.left)].y - gM.centre[std::size_t(eb.right)].y);
        });
        const std::size_t ca = std::size_t(mg->left), cb = std::size_t(mg->right);
        for (std::size_t i = 0; i < nM; ++i) {
            const double fM = 50.0 + 40.0 * gM.centre[i].y;
            const double bM = 50.0 - 40.0 * gM.centre[i].y;
            pM.crust.sediment[i] = gM.area[i] * fM;
            pM.crust.basaltSediment[i] = gM.area[i] * bM;
            tectonics::StratigraphicUnit u{};
            u.unitId = 811; u.lithology = tectonics::StratigraphicLithology::Mudstone;
            u.thicknessM = fM + bM; u.provenanceFelsicShare = float(fM / (fM + bM));
            tectonics::depositStratigraphicUnit(pM.tectonics.fabric.cells[i], u);
        }
        std::vector<double> mFlux(gM.edges.size(), 0.0);
        mFlux[std::size_t(mg - gM.edges.begin())] = gM.area[ca] * 0.25;
        auto mCtx = planet::planetCrustTransportContext(pM);
        require(tectonics::moveCrust(mCtx, mFlux, 1.0, nullptr), "moveCrust returns true on active outflow");
        for (std::size_t i : {ca, cb}) {
            const auto& u = pM.tectonics.fabric.cells[i].strata[0];
            const double sf = u.thicknessM * double(u.provenanceFelsicShare);
            const double sb = u.thicknessM * (1.0 - double(u.provenanceFelsicShare));
            require(std::abs(sf - pM.crust.sediment[i] / gM.area[i]) < 1.0e-4
                    && std::abs(sb - pM.crust.basaltSediment[i] / gM.area[i]) < 1.0e-4,
                    "end-to-end mixed-layer moveCrust matches physical felsic & basalt sediment on donor and receiver");
        }
    }

    // Part C: SubductionRetract canQuickDefer must NOT defer shallow buoyant slab within heating reach of 1073.15 K.
    {
        const auto makeStalledCase = []() {
            auto p = makeMemoryPlanet(2);
            const auto& g = *p.grid;
            const std::size_t n = std::size_t(g.cells);
            p.state.mantlePotentialKelvin = 1600.0;
            p.mantleTemp.assign(n, 0.0f);
            p.tectonics.slabBasalt.assign(n, {});
            p.tectonics.slabPullMass.assign(n, {});
            p.crust.crustAge.assign(n, 50.0e6f);
            const int edgeIdx = 0;
            const int donor = g.edges[edgeIdx].left;
            tectonics::SlabPathIntake intake{};
            intake.material.basalt = 5'000.0 * g.area[std::size_t(donor)];
            intake.material.felsicSediment = 4'000.0 * g.area[std::size_t(donor)];
            intake.thermalThicknessM = 30'000.0;
            intake.thermalExcessKg = 0.0;
            intake.basaltTopPressurePa = 1.0e8;
            intake.basaltBasePressurePa = 2.5e8;
            intake.basaltKelvin = 1070.0; // just below 1073.15 K thermal softening threshold!
            intake.basaltTemperatureSpanK = 10.0;
            tectonics::SlabPath path{};
            path.dipRad = petrology::SlabDefaultDipRad;
            path.pending.push_back({0.0, 20'000.0, intake});
            path.signedAttachedKg = -5.0e14; // strongly buoyant shallow slab
            p.tectonics.underthrust.push_back({edgeIdx, donor, path});
            return p;
        };

        auto pDefer = makeStalledCase();
        auto pExact = makeStalledCase();
        const auto& g = *pDefer.grid;
        std::vector<double> comp(g.edges.size(), 0.0);
        comp[0] = 5.0e13; // > maxBuoy so compression holds slab ONLY while T < 1073.15 K
        std::vector<double> zeroFlux(g.edges.size(), 0.0);
        auto scDefer = tectonics::makeSubductionScratch();
        auto scExact = tectonics::makeSubductionScratch();
        const double subDt = 1.0e5; // heats 1070 K past 1073.15 K on substep 1!
        for (int s = 0; s < 4; ++s) {
            std::vector<tectonics::ArcSupply> arcA, arcB;
            auto scxA = planet::planetSubductionContext(pDefer);
            tectonics::subductCrustInto(scxA, subDt, arcA, nullptr, comp, {}, zeroFlux, {}, nullptr,
                                        scDefer.get(), {}, s == 3, {}, s == 0, s > 0);
            auto scxB = planet::planetSubductionContext(pExact);
            tectonics::subductCrustInto(scxB, subDt, arcB, nullptr, comp, {}, zeroFlux, {}, nullptr,
                                        scExact.get(), {}, true, {}, true, false);
        }
        const int donor = g.edges[0].left;
        const double farDefer = pDefer.tectonics.underthrust.empty() ? 0.0 : pDefer.tectonics.underthrust[0].path.pending.front().farM;
        const double farExact = pExact.tectonics.underthrust.empty() ? 0.0 : pExact.tectonics.underthrust[0].path.pending.front().farM;
        require(farExact < 20'000.0 && std::abs(farDefer - farExact) < 1.0e-6
                && std::abs(pDefer.crust.basalt[std::size_t(donor)] - pExact.crust.basalt[std::size_t(donor)]) < 1.0e-6,
                "canQuickDefer matches non-deferred exhumation when shallow buoyant slab crosses 1073.15 K");
    }

    // Part D: moveCrust with zero actual outflow returns false and skips advectFaults even with non-zero velocity.
    {
        auto pF = makeMemoryPlanet(2);
        const auto& gF = *pF.grid;
        const auto& e0 = gF.edges[0];
        const geometry::Vec3 pA = gF.triangles[std::size_t(e0.triA)].circumcentre;
        const geometry::Vec3 pB = gF.triangles[std::size_t(e0.triB)].circumcentre;
        pF.tectonics.fabric.faults.push_back({
            .id = 1, .pA = pA, .pB = pB, .hangNormal = e0.normal,
            .cumulativeThrowM = 1000.0f, .dipRad = 0.52f, .sourceEdge = 0,
            .boundary = tectonics::BoundaryClass::Suture, .active = true,
        });
        solidRotationFlux(gF, {0.0, 0.0, 0.05 / 1.0e6}, pF.lid.velocity);
        const std::vector<double> zeroFlux(gF.edges.size(), 0.0);
        auto trCtx = planet::planetCrustTransportContext(pF);
        const bool moved = tectonics::moveCrust(trCtx, zeroFlux, 1.0e6, nullptr, false, true);
        require(!moved && pF.tectonics.fabric.faults[0].pA.x == pA.x && pF.tectonics.fabric.faults[0].pB.x == pB.x,
                "moveCrust returns false and skips advectFaults when net crust outflow is zero");
    }
    std::cout << "  Probe8: stratifiedCut=ok mixedAdvect=ok retractDefer=ok zeroFluxFaultSkip=ok\n";
}

void probe9CoastAeolianStratifiedAndArcOrdering() {
    const auto stackTopFelsicOverBasalt = [](planet::Planet& p, double felsicM, double basaltM) {
        const auto& g = *p.grid;
        const std::size_t n = std::size_t(g.cells);
        p.crust.sediment.assign(n, 0.0);
        p.crust.basaltSediment.assign(n, 0.0);
        p.crust.surfaceGrainShares.assign(n, {0.0f, 0.0f, 0.8f, 0.2f});
        p.crust.basaltSurfaceGrainShares.assign(n, {0.4375f, 0.5625f, 0.0f, 0.0f});
        p.tectonics.fabric.cells.assign(n, tectonics::CellFabric{});
        for (std::size_t i = 0; i < n; ++i) {
            p.crust.sediment[i] = felsicM * g.area[i];
            p.crust.basaltSediment[i] = basaltM * g.area[i];
            tectonics::StratigraphicUnit bot{};
            bot.unitId = 951; bot.lithology = tectonics::StratigraphicLithology::Mudstone;
            bot.grainClass = tectonics::StratigraphicGrainClass::BasaltFine;
            bot.depositionAgeYears = 100.0e6f; bot.thicknessM = basaltM; bot.provenanceFelsicShare = 0.0f;
            tectonics::depositStratigraphicUnit(p.tectonics.fabric.cells[i], bot);
            tectonics::StratigraphicUnit top{};
            top.unitId = 952; top.lithology = tectonics::StratigraphicLithology::Sandstone;
            top.grainClass = tectonics::StratigraphicGrainClass::FelsicCoarse;
            top.depositionAgeYears = 200.0e6f; top.thicknessM = felsicM; top.provenanceFelsicShare = 1.0f;
            tectonics::depositStratigraphicUnit(p.tectonics.fabric.cells[i], top);
        }
    };

    // Part A: CoastErosion top-down stratified cut removes strictly the top felsic sandstone layer
    // (buried basalt mudstone untouched) and matches fabric strata thickness to < 1e-12 with zero double-erosion.
    {
        auto p = makeMemoryPlanet(2);
        const auto& g = *p.grid;
        const std::size_t n = std::size_t(g.cells);
        stackTopFelsicOverBasalt(p, 100.0, 100.0);
        p.ocean.seaLevel = 0.0;
        p.ocean.surfaceWater = 1.0e18;
        p.ocean.salinity = 35.0;
        p.ocean.oceanWet.assign(n, 0);
        p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.freshwaterCellM3.assign(n, 0.0);
        p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        p.climate.temperature.assign(n, 292.0f);
        p.climate.surfaceKelvin = 292.0;
        p.mantle.omega = 7.2921e-5;
        p.tectonics.damage.assign(n, 0.0f);
        for (std::size_t i = 0; i < n; ++i) {
            const bool isSea = g.centre[i].x < 0.0;
            p.ocean.oceanWet[i] = isSea ? 1 : 0;
            p.topography.elevation[i] = isSea ? -2000.0f : 60.0f;
            if (isSea) {
                p.crust.sediment[i] = 0.0;
                p.crust.basaltSediment[i] = 0.0;
                p.tectonics.fabric.cells[i] = {};
            }
        }
        const double beforeF = std::accumulate(p.crust.sediment.begin(), p.crust.sediment.end(), 0.0);
        const double beforeB = std::accumulate(p.crust.basaltSediment.begin(), p.crust.basaltSediment.end(), 0.0);
        std::vector<tectonics::SurfaceExchange> ex(n);
        coast::erodeCoasts({g, p.topography.elevation, p.ocean,
                            {p.hydrology.freshwaterCellM3, p.hydrology.freshwaterLevel, p.hydrology.freshwaterVolume},
                            p.crust, p.tectonics.damage, p.climate.temperature,
                            p.climate.surfaceKelvin, p.mantle.omega,
                            p.ledger.boundWater, p.ledger.eroded, p.ledger.deposited},
                           500.0, nullptr, ex, p.tectonics.fabric.cells);
        int checkedCoasts = 0;
        for (std::size_t i = 0; i < n; ++i) {
            if (p.ocean.oceanWet[i] != 0 || !(ex[i].removedM3[2] > 0.0)) continue;
            const double removedFM = ex[i].removedM3[2] / g.area[i];
            require(removedFM > 0.0 && removedFM < 99.0, "CoastErosion fixture erodes strictly within top 100 m felsic layer");
            require(ex[i].removedM3[3] == 0.0 && std::abs(p.crust.basaltSediment[i] / g.area[i] - 100.0) < 1.0e-12,
                    "CoastErosion top-down cut leaves buried lower basalt layer completely untouched");
            const auto& cf = p.tectonics.fabric.cells[i];
            double strataF = 0.0, strataB = 0.0;
            for (uint8_t k = 0; k < cf.strataCount; ++k) {
                const double pf = std::clamp(double(cf.strata[k].provenanceFelsicShare), 0.0, 1.0);
                strataF += cf.strata[k].thicknessM * pf;
                strataB += cf.strata[k].thicknessM * (1.0 - pf);
            }
            require(std::abs(strataF - p.crust.sediment[i] / g.area[i]) < 1.0e-12
                    && std::abs(strataB - p.crust.basaltSediment[i] / g.area[i]) < 1.0e-12,
                    "CoastErosion fabric strata thickness matches physical crust stocks to < 1e-12 (no double-erosion)");
            ++checkedCoasts;
        }
        const double afterF = std::accumulate(p.crust.sediment.begin(), p.crust.sediment.end(), 0.0);
        const double afterB = std::accumulate(p.crust.basaltSediment.begin(), p.crust.basaltSediment.end(), 0.0);
        require(checkedCoasts > 0 && std::abs(afterF - beforeF) <= 1.0e-12 * beforeF
                && std::abs(afterB - beforeB) <= 1.0e-12 * beforeB,
                "CoastErosion stratified cut exercises coastal cells and conserves global felsic/basalt sediment");
    }

    // Part B: AeolianWind top-down cut + StratigraphicStep removes strictly top felsic layer without double-erosion.
    {
        auto p = makeMemoryPlanet(2);
        const auto& g = *p.grid;
        const std::size_t n = std::size_t(g.cells);
        stackTopFelsicOverBasalt(p, 100.0, 100.0);
        // Clear all cells except one isolated equatorial donor so no upwind arrival masks exact < 1e-12 erosion parity.
        std::size_t donor = 0;
        for (std::size_t i = 0; i < n; ++i)
            if (std::abs(g.centre[i].z) < std::abs(g.centre[donor].z)) donor = i;
        for (std::size_t i = 0; i < n; ++i) {
            if (i == donor) continue;
            p.crust.sediment[i] = 0.0;
            p.crust.basaltSediment[i] = 0.0;
            p.tectonics.fabric.cells[i] = {};
        }
        p.ocean.seaLevel = ocean::DryWaterLevel;
        p.ocean.surfaceWater = 0.0;
        p.ocean.oceanWet.assign(n, 0);
        p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.freshwaterCellM3.assign(n, 0.0);
        p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.landformExchange.assign(n, tectonics::SurfaceExchange{});
        p.climate.temperature.assign(n, 295.0f);
        p.climate.precipitation.assign(n, 0.0f);
        p.climate.surfaceKelvin = 295.0;
        p.climate.weatherDatumM = 0.0;
        p.state.surfacePressurePa = 101'325.0;
        p.state.co2Bar = 0.0004;
        p.state.oxygenBar = 0.21;
        p.state.landFlora = 0.0;
        p.mantle.omega = 7.2921e-5;

        const double beforeF = std::accumulate(p.crust.sediment.begin(), p.crust.sediment.end(), 0.0);
        const double beforeB = std::accumulate(p.crust.basaltSediment.begin(), p.crust.basaltSediment.end(), 0.0);
        std::vector<tectonics::SurfaceExchange> windEx(n);
        auto actx = planet::planetAeolianContext(p);
        const auto step = aeolian::transportSand(actx, 5.0e4, false, nullptr, windEx, p.tectonics.fabric.cells);
        require(step.moved, "AeolianWind stratified fixture transports sand");
        planet::applySurfaceStratigraphyStep(p, windEx, 5.0e4, planet::StratigraphicProducer::Aeolian);

        const double removedFM = windEx[donor].removedM3[2] / g.area[donor];
        require(removedFM > 0.0 && removedFM < 99.0, "AeolianWind fixture erodes strictly within top 100 m felsic layer");
        require(windEx[donor].removedM3[3] == 0.0 && windEx[donor].depositedM3[0] == 0.0 && windEx[donor].depositedM3[1] == 0.0
                && std::abs(p.crust.basaltSediment[donor] / g.area[donor] - 100.0) < 1.0e-12,
                "AeolianWind top-down cut removes strictly top felsic layer and leaves buried basalt untouched");
        const auto& cf = p.tectonics.fabric.cells[donor];
        double strataF = 0.0, strataB = 0.0;
        for (uint8_t k = 0; k < cf.strataCount; ++k) {
            const double pf = std::clamp(double(cf.strata[k].provenanceFelsicShare), 0.0, 1.0);
            strataF += cf.strata[k].thicknessM * pf;
            strataB += cf.strata[k].thicknessM * (1.0 - pf);
        }
        require(std::abs(strataF - p.crust.sediment[donor] / g.area[donor]) < 1.0e-12
                && std::abs(strataB - p.crust.basaltSediment[donor] / g.area[donor]) < 1.0e-12,
                "AeolianWind + StratigraphicStep matches physical felsic & basalt cover thickness to < 1e-12");
        const double afterF = std::accumulate(p.crust.sediment.begin(), p.crust.sediment.end(), 0.0);
        const double afterB = std::accumulate(p.crust.basaltSediment.begin(), p.crust.basaltSediment.end(), 0.0);
        require(std::abs(afterF - beforeF) <= 1.0e-12 * beforeF
                && std::abs(afterB - beforeB) <= 1.0e-12 * beforeB,
                "AeolianWind stratified cut conserves global felsic & basalt sediment to < 1e-12");
    }

    // Part C: Hydrous arc melt ordering (Review.md P2):
    //   absorbArcSlabWater runs BEFORE hydrous arc melt so zero surface water yields 0 hydrous melt,
    //   partial surface water scales melt to debited water, well-funded wet arc preserves A47 wedge
    //   physics & exact water conservation, and L4 is 1-vs-4 worker bit-exact.
    {
        const auto makeArcPlanet = [](int level, double surfaceWaterM3, bool withLocalMarine) {
            auto p = makeMemoryPlanet(level);
            const auto& g = *p.grid;
            const std::size_t n = std::size_t(g.cells);
            p.state.mantlePotentialKelvin = 1620.0;
            p.state.lithosphereM = 55'000.0;
            p.state.surfaceThermalResponse = 0.0;
            p.climate.surfaceKelvin = 290.0;
            p.ledger.dissolvedWater = 0.0;
            p.ledger.trappedWater = 0.0;
            p.ledger.magmaticWater = 0.0;
            p.ledger.boundWater = 0.0;
            p.ledger.interiorBasalt = 1.0e20;
            p.lid.solidLid.assign(n, 55'000.0f);
            p.lid.divergence.assign(n, 0.0f);
            p.tectonics.damage.assign(n, 0.0f);
            p.crust.felsic.assign(n, 0.0);
            p.crust.basalt.assign(n, 0.0);
            for (std::size_t i = 0; i < n; ++i) p.crust.basalt[i] = 8'000.0 * g.area[i];
            p.crust.alteredCrust.assign(n, {});
            std::fill(p.mantle.temp.begin(), p.mantle.temp.end(), 0.0);
            std::fill(p.mantle.divergence.begin(), p.mantle.divergence.end(), 0.0);
            p.ocean.surfaceWater = surfaceWaterM3;
            p.ocean.oceanWet.assign(n, 0);
            if (withLocalMarine) {
                p.ocean.marineCellM3.assign(n, 0.0);
                p.hydrology.freshwaterCellM3.assign(n, 0.0);
                p.hydrology.freshwaterVolume = 0.0;
                // Cell 0 is an emergent dry Andean arc; all standing water sits in marine cell 1.
                p.ocean.marineCellM3[1] = surfaceWaterM3;
                p.ocean.oceanWet[1] = 1;
            } else {
                p.ocean.marineCellM3.clear();
                p.hydrology.freshwaterCellM3.clear();
                p.hydrology.freshwaterVolume = 0.0;
            }
            p.tectonics.arcSupply.assign(n, {});
            const double swept = 0.30 * 1.0e6 * 100'000.0; // fast 30 cm/yr subduction along 100 km arc -> supercritical A47 wedge
            const double activeLen = 100'000.0 * 1.0e6;
            const double slabWater = 1.0e13;
            p.tectonics.arcSupply[0] = {
                .basalt = swept * 7'100.0,
                .water = slabWater,
                .sweptAreaM2 = swept,
                .activeLengthMYears = activeLen,
                .dipLengthMYears = activeLen * 0.45,
            };
            return p;
        };

        // 1) Zero surface water -> 0 hydrous arc melt (no phantom melt without water).
        auto pDry = makeArcPlanet(2, 0.0, false);
        const double dryBasaltBefore = pDry.ledger.interiorBasalt;
        const auto dryRes = magmatism::stepHeatPipes(planet::planetHeatPipesContext(pDry), 1.0e6);
        require(dryRes.arcMagmaKm3Yr == 0.0 && pDry.ledger.interiorBasalt == dryBasaltBefore
                && pDry.crust.magmaticCrust.empty() && pDry.ocean.surfaceWater == 0.0,
                "zero surface water produces strictly 0 hydrous arc melt");

        // 2) Partially funded vs well-funded wet arc (with local marineCellM3 on remote ocean cell 1).
        auto pPart = makeArcPlanet(2, 2.0e12, true);
        auto pFull = makeArcPlanet(2, 1.0e15, true);
        const auto partRes = magmatism::stepHeatPipes(planet::planetHeatPipesContext(pPart), 1.0e6);
        const auto fullRes = magmatism::stepHeatPipes(planet::planetHeatPipesContext(pFull), 1.0e6);
        const auto totalWaterOf = [](const planet::Planet& pl) {
            return pl.ocean.surfaceWater + pl.ledger.magmaticWater + pl.ledger.boundWater
                 + pl.ledger.dissolvedWater + pl.ledger.trappedWater;
        };
        const double partSumLocal = std::accumulate(pPart.ocean.marineCellM3.begin(), pPart.ocean.marineCellM3.end(), 0.0)
                                  + pPart.hydrology.freshwaterVolume;
        const double fullSumLocal = std::accumulate(pFull.ocean.marineCellM3.begin(), pFull.ocean.marineCellM3.end(), 0.0)
                                  + pFull.hydrology.freshwaterVolume;
        require(partRes.arcMagmaKm3Yr > 0.0 && fullRes.arcMagmaKm3Yr > partRes.arcMagmaKm3Yr,
                "partially funded arc produces positive but strictly lower hydrous melt than well-funded arc");
        require(std::abs(totalWaterOf(pPart) - 2.0e12) <= 1.0e-12 * 2.0e12
                && std::abs(totalWaterOf(pFull) - 1.0e15) <= 1.0e-12 * 1.0e15
                && std::abs(partSumLocal - pPart.ocean.surfaceWater) <= 1.0e-12 * 2.0e12
                && std::abs(fullSumLocal - pFull.ocean.surfaceWater) <= 1.0e-12 * 1.0e15,
                "pre-melt arc uptake & origin-preserving reconciliation conserve global and local water to < 1e-12");

        // Closed wedge aperture (crust > 100 km -> 0 arc melt): 100% of pre-debited remote marine water
        // must refund cleanly to marineCellM3[1] with zero saltwater leaked into freshwaterCellM3[0].
        auto pClosed = makeArcPlanet(2, 1.0e15, true);
        pClosed.crust.basalt[0] = 110'000.0 * pClosed.grid->area[0];
        const auto closedRes = magmatism::stepHeatPipes(planet::planetHeatPipesContext(pClosed), 1.0e6);
        require(closedRes.arcMagmaKm3Yr == 0.0
                && std::abs(pClosed.ocean.marineCellM3[1] - 1.0e15) <= 1.0e-12 * 1.0e15
                && std::abs(pClosed.ocean.surfaceWater - 1.0e15) <= 1.0e-12 * 1.0e15
                && pClosed.hydrology.freshwaterCellM3[0] == 0.0 && pClosed.hydrology.freshwaterVolume == 0.0,
                "closed-aperture arc refunds 100% of pre-debited remote marine water to origin without leaking to land");

        // 3) 1-vs-4 worker bit-exactness on L4.
        auto pW1 = makeArcPlanet(4, 1.0e15, true);
        auto pW4 = makeArcPlanet(4, 1.0e15, true);
        core::Workers w1(1), w4(4);
        const auto r1 = magmatism::stepHeatPipes(planet::planetHeatPipesContext(pW1), 1.0e6, &w1);
        const auto r4 = magmatism::stepHeatPipes(planet::planetHeatPipesContext(pW4), 1.0e6, &w4);
        require(r1.arcMagmaKm3Yr == r4.arcMagmaKm3Yr && pW1.ocean.surfaceWater == pW4.ocean.surfaceWater
                && pW1.ocean.marineCellM3 == pW4.ocean.marineCellM3 && pW1.ledger.magmaticWater == pW4.ledger.magmaticWater,
                "L4 pre-melt arc water uptake & reconciliation are bit-exact across 1 vs 4 workers");
    }
    std::cout << "  Probe9: coastStratified=ok aeolianStratified=ok arcMeltOrdering=ok\n";
}

} // namespace

void testGeologicalMemoryContracts() {
    probe1OrthogonalFractureFamilies();
    probe2DriftingContinentAdvectedFault();
    probe3StratigraphicChronologyPinchOutAndTruncation();
    probe4TruePeakBurialVsCumulativeThrust();
    probe5HydrothermalAndIntrusivePulses();
    probe6CheckpointAndWorkerDeterminism();
    probe7StratigraphicVolumeConservationAndSeventhLayerMerge();
    probe8AuditStratifiedCutAdvectionAndSubduction();
    probe9CoastAeolianStratifiedAndArcOrdering();
}
