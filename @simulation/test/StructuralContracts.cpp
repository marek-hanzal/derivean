// Issue #43 L5 structural & kinematic contracts, directional suture reactivation,
// Basement::Craton decoupling, conservative nematic advection, and query determinism probes.
#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "hydrology/fn/Rivers.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "rheology/fn/Rheology.hpp"
#include "tectonics/fn/CrustTransport.hpp"
#include "tectonics/fn/GeologicalMemory.hpp"
#include "tectonics/fn/StructuralFabric.hpp"
#include "terrain/fn/StructuralQuery.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <numbers>
#include <vector>

using namespace derivean;

namespace {

void require(bool condition, const char* message) {
    if (condition) return;
    std::cerr << "StructuralContracts check failed: " << message << '\n';
    std::exit(1);
}

planet::Planet makeTestPlanet(int level) {
    planet::Planet p = planet::evolvePlanet(4301, 0.0, grid::PlanetaryGridSpec::fromLevels(level, level, level <= 5 ? level + 2 : (level == 6 ? 7 : level)));
    const std::size_t n = std::size_t(p.grid->cells);
    p.state.magmaOceanClosed = true;
    p.state.lithosphereM = 80'000.0;
    p.state.mantlePotentialKelvin = 1600.0;
    p.climate.surfaceKelvin = 288.0;
    p.tectonics.nucleated = true;
    p.lid.solidLid.assign(n, 80'000.0f);
    p.crust.magmaShare.assign(n, 0.0f);
    p.crust.basement.assign(n, petrology::Basement::Oceanic);
    p.crust.cratonKeel.assign(n, 0.0f);
    p.crust.felsic.assign(n, 0.0);
    p.crust.basalt.assign(n, 0.0);
    p.crust.sediment.assign(n, 0.0);
    p.crust.basaltSediment.assign(n, 0.0);
    p.topography.elevation.assign(n, 0.0f);
    p.tectonics.fabric.cells.assign(n, tectonics::CellFabric{});
    p.tectonics.fabric.edges.assign(p.grid->edges.size(), tectonics::EdgeKinematics{});
    for (std::size_t i = 0; i < n; ++i)
        p.crust.basalt[i] = 7'000.0 * p.grid->area[i];
    return p;
}

void probe1CollisionRiftingStrikeSlipPersistence() {
    auto p = makeTestPlanet(3);
    const auto& grid = *p.grid;
    const std::size_t n = std::size_t(grid.cells);
    // Continental lithosphere across the test sphere; Zone A (x > 0.45): N-S collision across z = 0;
    // Zone B (x < -0.45): N-S rifting across z = 0; Zone C (y > 0.45, |x| < 0.45): N-S strike-slip across x = 0.
    for (std::size_t i = 0; i < n; ++i) {
        const geometry::Vec3 u = grid.centre[i];
        const double area = grid.area[i];
        const geometry::Vec3 north = normalized(geometry::Vec3{0.0, 0.0, 1.0} - u * u.z);
        double felsicM = 25'000.0;
        if (u.x > 0.45) {
            felsicM = u.z >= 0.0 ? 38'000.0 : 18'000.0;
            p.topography.elevation[i] = u.z >= 0.0 ? 2500.0f : 500.0f;
            p.lid.velocity[i] = north * (u.z >= 0.0 ? -0.05 : 0.05);
        } else if (u.x < -0.45) {
            p.lid.velocity[i] = north * (u.z >= 0.0 ? 0.05 : -0.05);
        } else if (u.y > 0.45) {
            p.lid.velocity[i] = north * (u.x >= 0.0 ? 0.06 : -0.06);
        }
        p.crust.felsic[i] = felsicM * area;
    }

    auto ctx = planet::planetTectonicsContext(p);
    const std::vector<double> noSubSlip(grid.edges.size(), 0.0);
    tectonics::updateStructuralFabric(ctx, 2.0e6, noSubSlip, nullptr);

    int sutureEdges = 0, polarityChecked = 0, riftEdges = 0, transformEdges = 0;
    double sutureStrikeAlign = 0.0, transformStrikeAlign = 0.0;
    int sutureCells = 0, transformCells = 0;
    for (std::size_t e = 0; e < grid.edges.size(); ++e) {
        const auto& edge = grid.edges[e];
        const auto& ek = p.tectonics.fabric.edges[e];
        const geometry::Vec3 uL = grid.centre[std::size_t(edge.left)];
        const geometry::Vec3 uR = grid.centre[std::size_t(edge.right)];
        if (uL.x > 0.55 && uR.x > 0.55 && (uL.z * uR.z < 0.0)) {
            if (ek.boundary == tectonics::BoundaryClass::Suture) ++sutureEdges;
            const bool leftThicker = uL.z >= 0.0;
            require((leftThicker && ek.hangingWallSign == 1) || (!leftThicker && ek.hangingWallSign == -1),
                    "suture hangingWallSign must select the thicker hanging-wall block");
            require(ek.cumulativeThrowM > 0.0f && ek.cumulativeThrustM > 0.0f && ek.cumulativeNormalM == 0.0f,
                    "suture reverse shortening must accumulate positive hanging-wall throw and thrust history");
            ++polarityChecked;
        }
        if (uL.x < -0.55 && uR.x < -0.55 && (uL.z * uR.z < 0.0)) {
            if (ek.boundary == tectonics::BoundaryClass::Rift) ++riftEdges;
        }
        if (uL.y > 0.55 && uR.y > 0.55 && (uL.x * uR.x < 0.0)) {
            if (ek.boundary == tectonics::BoundaryClass::Transform && std::abs(ek.cumulativeStrikeSlipM) > 10'000.0f)
                ++transformEdges;
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        const auto& c = p.tectonics.fabric.cells[i];
        const geometry::Vec3 u = grid.centre[i];
        if (c.anisotropy > 0.0f) {
            require(std::abs(dot(c.principalAxis, u)) < 1.0e-5, "principalAxis must lie in local tangent plane");
            require(std::abs(length(c.principalAxis) - 1.0) < 1.0e-5, "principalAxis must be unit length");
        }
        if (u.x > 0.55 && c.boundary == tectonics::BoundaryClass::Suture && c.anisotropy > 0.4f) {
            // Suture runs E-W around z=0, so strike axis should be predominantly horizontal (small |z|).
            sutureStrikeAlign += (1.0 - std::abs(c.principalAxis.z));
            ++sutureCells;
            require(c.cumulativeThrustM > 0.0f && c.peakBurialM > 0.0f, "suture accumulates thrust and burial");
        }
        if (u.y > 0.55 && c.boundary == tectonics::BoundaryClass::Transform && c.anisotropy > 0.4f) {
            // Transform runs N-S along x=0, so strike axis should have strong |z|.
            transformStrikeAlign += std::abs(c.principalAxis.z);
            ++transformCells;
            require(c.cumulativeStrikeSlipM > 0.0f, "transform accumulates strike-slip");
        }
    }
    require(sutureEdges > 0 && polarityChecked > 0, "collision must produce Suture edges with hanging-wall polarity");
    require(riftEdges > 0, "extension must produce Rift edges");
    require(transformEdges > 0, "strike-slip shear must produce Transform edges");
    require(sutureCells > 0 && (sutureStrikeAlign / sutureCells) > 0.70, "suture principalAxis aligns with E-W strike");
    require(transformCells > 0 && (transformStrikeAlign / transformCells) > 0.70, "transform principalAxis aligns with N-S strike");

    // Snapshot before quiescence, zero all velocities, step 10 Myr, verify persistence.
    const auto savedEdges = p.tectonics.fabric.edges;
    const auto savedCells = p.tectonics.fabric.cells;
    p.lid.velocity.assign(n, geometry::Vec3{});
    p.lid.divergence.assign(n, 0.0f);
    p.lid.shearRate.assign(n, 0.0f);
    tectonics::updateStructuralFabric(ctx, 10.0e6, noSubSlip, nullptr);

    for (std::size_t e = 0; e < grid.edges.size(); ++e) {
        if (savedEdges[e].boundary == tectonics::BoundaryClass::Suture
            || savedEdges[e].boundary == tectonics::BoundaryClass::Rift
            || savedEdges[e].boundary == tectonics::BoundaryClass::Transform) {
            require(p.tectonics.fabric.edges[e].boundary == savedEdges[e].boundary,
                    "fossil Suture/Rift/Transform boundary must survive quiescence");
            require(p.tectonics.fabric.edges[e].cumulativeThrowM == savedEdges[e].cumulativeThrowM,
                    "edgeThrowM must persist during quiescence");
            require(p.tectonics.fabric.edges[e].cumulativeStrikeSlipM == savedEdges[e].cumulativeStrikeSlipM,
                    "edgeStrikeSlipM must persist during quiescence");
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (savedCells[i].anisotropy > 0.4f) {
            require(p.tectonics.fabric.cells[i].anisotropy == savedCells[i].anisotropy,
                    "fabric anisotropy must survive quiescence");
            require(std::abs(dot(p.tectonics.fabric.cells[i].principalAxis, savedCells[i].principalAxis)) > 0.9999,
                    "principalAxis orientation must survive quiescence");
        }
    }
    std::cout << "  Probe1: sutureEdges=" << sutureEdges << " riftEdges=" << riftEdges
              << " transformEdges=" << transformEdges
              << " sutureStrikeAlign=" << (sutureStrikeAlign / sutureCells)
              << " transformStrikeAlign=" << (transformStrikeAlign / transformCells) << '\n';
}

void probe2DirectionalSutureReactivation() {
    // Tommasi & Vauchez (2001): apply opposing E-W rifting across y = 0 (opening a N-S rift axis).
    // Compare a fossil suture striking parallel to the rift (N-S, alignParallelToRift = true)
    // vs striking orthogonal to the rift (E-W, alignParallelToRift = false) at zero isotropic damage.
    const auto runCase = [](bool alignParallelToRift) {
        auto p = makeTestPlanet(3);
        const auto& grid = *p.grid;
        const std::size_t n = std::size_t(grid.cells);
        std::vector<rheology::ColumnMechanics> cols(n);
        std::vector<geometry::Vec3> fabricAxis(n);
        std::vector<float> fabricAniso(n, 0.0f);
        for (std::size_t i = 0; i < n; ++i) {
            const geometry::Vec3 u = grid.centre[i];
            const geometry::Vec3 east = normalized(cross(geometry::Vec3{0.0, 0.0, 1.0}, u));
            const geometry::Vec3 north = cross(u, east);
            // Opposing E-W rifting across y = 0 opens a N-S trending rift belt.
            const double latMask = std::max(0.0, 1.0 - std::abs(u.z) / 0.55);
            const double sgn = u.y >= 0.0 ? 1.0 : -1.0;
            const geometry::Vec3 basal = east * (0.35 * sgn * latMask);
            cols[i] = {
                .surfaceKelvin = 288.0,
                .localMantleK = 1600.0,
                .lidM = 80'000.0,
                .priorLidM = 80'000.0,
                .felsicM = 20'000.0,
                .cratonShare = 0.0,
                .effectiveFriction = petrology::ByerleeHighFriction,
                .magmaShare = 0.0,
                .basalTarget = basal,
            };
            if (std::abs(u.z) < 0.25) {
                fabricAxis[i] = alignParallelToRift ? north : east;
                fabricAniso[i] = 0.95f;
            }
        }
        double lithM = 80'000.0, forceErr = 0.0;
        bool converged = true;
        rheology::RheologyContext rctx{
            .grid = grid,
            .lid = p.lid,
            .lidGeometry = p.tectonics.lidGeometry,
            .columns = cols,
            .damage = p.tectonics.damage,
            .mantlePotentialKelvin = 1600.0,
            .surfaceKelvin = 288.0,
            .lithosphereM = lithM,
            .lastForceError = forceErr,
            .lastSolveConverged = converged,
            .fabricAxis = fabricAxis,
            .fabricAnisotropy = fabricAniso,
        };
        rheology::solveRheology(rctx, 1.0e6, nullptr);

        double maxStrain = 0.0, minVisc = 1.0e30, maxDamage = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            const geometry::Vec3 u = grid.centre[i];
            if (std::abs(u.z) < 0.20 && u.x > 0.70) {
                maxStrain = std::max(maxStrain, double(p.lid.strainRate[i]));
                if (p.lid.viscosity[i] > 0.0f) minVisc = std::min(minVisc, double(p.lid.viscosity[i]));
                maxDamage = std::max(maxDamage, double(p.tectonics.damage[i]));
            }
        }
        return std::tuple{maxStrain, minVisc, maxDamage};
    };

    const auto [strainAlong, viscAlong, dmgAlong] = runCase(true);
    const auto [strainOrtho, viscOrtho, dmgOrtho] = runCase(false);
    const double stressAlong = viscAlong * strainAlong;
    const double stressOrtho = viscOrtho * strainOrtho;
    std::cout << "  Probe2: viscAlong=" << viscAlong << " viscOrtho=" << viscOrtho
              << " strainAlong=" << strainAlong << " strainOrtho=" << strainOrtho
              << " stressRatio=" << (stressAlong / stressOrtho)
              << " dmgAlong=" << dmgAlong << " dmgOrtho=" << dmgOrtho << '\n';
    require(viscAlong < 0.50 * viscOrtho, "fossil suture loaded along strike must yield to much lower effective viscosity than orthogonal loading");
    require(stressAlong < 0.65 * stressOrtho, "fossil suture loaded along strike must yield at lower stress than orthogonal loading");
    require(strainAlong > 1.20 * strainOrtho, "fossil suture loaded along strike must deform faster than orthogonal loading");
}

void probe3CratonBasementDecoupling() {
    const auto runFluvialOn = [](double keelVal) {
        auto p = makeTestPlanet(3);
        const auto& grid = *p.grid;
        const std::size_t n = std::size_t(grid.cells);
        p.ocean.surfaceWater = 1.0e18;
        p.ocean.seaLevel = 0.0;
        p.ocean.oceanWet.assign(n, 1);
        p.ocean.marinePoolLevel.assign(n, 0.0);
        p.ocean.marineCellM3.assign(n, 1.0e15);
        p.climate.temperature.assign(n, 290.0f);
        p.climate.precipitation.assign(n, 2.0f);
        p.hydrology.freshwaterCellM3.assign(n, 0.0);
        p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.riverDischarge.assign(n, 0.0f);
        p.hydrology.riverLevel.assign(n, ocean::DryWaterLevel);
        p.topography.elevation.assign(n, -1000.0f);

        const std::size_t highland = 0;
        p.topography.elevation[highland] = 1200.0f;
        p.ocean.oceanWet[highland] = 0;
        p.ocean.marinePoolLevel[highland] = ocean::DryWaterLevel;
        p.ocean.marineCellM3[highland] = 0.0;
        p.crust.felsic[highland] = 15'000.0 * grid.area[highland]; // 15 km thick felsic crust
        p.crust.cratonKeel[highland] = float(keelVal);

        auto tctx = planet::planetTectonicsContext(p);
        const std::vector<double> noSlip(grid.edges.size(), 0.0);
        tectonics::updateStructuralFabric(tctx, 1.0e6, noSlip, nullptr);
        const petrology::Basement assignedBasement = p.crust.basement[highland];

        const double felsicBefore = p.crust.felsic[highland];
        auto hctx = planet::planetHydrologyContext(p);
        hydrology::erodeSurface(hctx, 1.0e6);
        const double cutM = (felsicBefore - p.crust.felsic[highland]) / grid.area[highland];
        return std::pair{assignedBasement, cutM};
    };

    const auto [youngBasement, youngCutM] = runFluvialOn(0.0);
    const auto [cratonBasement, cratonCutM] = runFluvialOn(0.8);
    require(youngBasement != petrology::Basement::Craton,
            "15 km young felsic crust with cratonKeel=0 must NOT be labeled Basement::Craton");
    require(cratonBasement == petrology::Basement::Craton,
            "15 km mature cratonic lithosphere with cratonKeel=0.8 must be labeled Basement::Craton");
    require(youngCutM > 0.0 && cratonCutM > 0.0 && youngCutM > 1.25 * cratonCutM,
            "young thick felsic crust must erode strictly faster than mature cratonic shield");
    std::cout << "  Probe3: youngBasement=" << int(youngBasement) << " youngCutM=" << youngCutM
              << " cratonBasement=" << int(cratonBasement) << " cratonCutM=" << cratonCutM << '\n';
}

void probe4AdvectionQueryAndDeterminism() {
    const auto runPipeline = [](core::Workers* workers) {
        auto p = makeTestPlanet(4);
        const auto& grid = *p.grid;
        const std::size_t n = std::size_t(grid.cells);
        const geometry::Vec3 omega{0.0, 0.0, 1.0e-8}; // rad/yr solid-body rotation about Z
        for (std::size_t i = 0; i < n; ++i) {
            const geometry::Vec3 u = grid.centre[i];
            p.lid.velocity[i] = cross(omega, u) * geometry::PlanetRadius;
            p.crust.felsic[i] = 20'000.0 * grid.area[i];
            if (u.x > 0.5 && std::abs(u.z) < 0.35) {
                const geometry::Vec3 east = normalized(cross(geometry::Vec3{0.0, 0.0, 1.0}, u));
                auto& cf = p.tectonics.fabric.cells[i];
                // Alternate +/- sign on every other cell to verify 180-deg nematic sign-flip immunity!
                cf.principalAxis = (i % 2 == 0) ? east : -east;
                cf.anisotropy = 0.85f;
                cf.cumulativeThrustM = 25'000.0f;
                cf.peakBurialM = 12'000.0f;
                cf.volcanicEdificeM = 1'500.0f;
                cf.coastalRetreatM = 600.0f;
                cf.boundary = tectonics::BoundaryClass::Suture;
                cf.regime = tectonics::TectonicRegime::CollisionalOrogen;
                cf.facies = {0.1f, 0.2f, 0.5f, 0.1f, 0.1f};
            }
        }
        std::vector<double> flux(grid.edges.size(), 0.0);
        for (std::size_t e = 0; e < grid.edges.size(); ++e) {
            const auto& edge = grid.edges[e];
            const geometry::Vec3 mid = normalized(grid.centre[std::size_t(edge.left)] + grid.centre[std::size_t(edge.right)]);
            const geometry::Vec3 vMid = cross(omega, mid) * geometry::PlanetRadius;
            flux[e] = dot(vMid, edge.normal) * edge.length;
        }
        const auto totalMoments = [&]() {
            double thrust = 0.0, edifice = 0.0, retreat = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                const double sup = grid.area[i] * double(p.lid.solidLid[i]);
                thrust += sup * double(p.tectonics.fabric.cells[i].cumulativeThrustM);
                edifice += sup * double(p.tectonics.fabric.cells[i].volcanicEdificeM);
                retreat += sup * double(p.tectonics.fabric.cells[i].coastalRetreatM);
            }
            return std::tuple{thrust, edifice, retreat};
        };
        const auto [t0, e0, r0] = totalMoments();
        auto trCtx = planet::planetCrustTransportContext(p);
        tectonics::moveCrust(trCtx, flux, 3.0e6, workers, false);
        const auto [t1, e1, r1] = totalMoments();
        require(std::abs(t1 - t0) <= 1.0e-5 * std::max(1.0, t0), "cumulativeThrustM moment conserved under advection");
        require(std::abs(e1 - e0) <= 1.0e-5 * std::max(1.0, e0), "volcanicEdificeM moment conserved under advection");
        require(std::abs(r1 - r0) <= 1.0e-5 * std::max(1.0, r0), "coastalRetreatM moment conserved under advection");

        float maxAdvectedAniso = 0.0f;
        for (std::size_t i = 0; i < n; ++i)
            maxAdvectedAniso = std::max(maxAdvectedAniso, p.tectonics.fabric.cells[i].anisotropy);
        require(maxAdvectedAniso > 0.75f, "nematic tensor advection must preserve anisotropy despite +/-180 deg sign flips");

        // Verify exact non-smeared dual-edge query polarity and geodesic distance.
        int32_t testEdge = -1;
        for (std::size_t e = 0; e < grid.edges.size(); ++e) {
            const auto& edge = grid.edges[e];
            const geometry::Vec3 mid = normalized(grid.centre[std::size_t(edge.left)] + grid.centre[std::size_t(edge.right)]);
            if (mid.x > 0.7 && std::abs(mid.z) < 0.2) { testEdge = int32_t(e); break; }
        }
        require(testEdge >= 0, "found equatorial test dual edge");
        p.tectonics.fabric.edges[std::size_t(testEdge)] = {
            .cumulativeThrowM = 4500.0f,
            .cumulativeStrikeSlipM = -12000.0f,
            .cumulativeThrustM = 7800.0f,
            .cumulativeNormalM = 0.0f,
            .cumulativeStrikeSlipAbsM = 12000.0f,
            .hangingWallSign = 1,
            .boundary = tectonics::BoundaryClass::Suture,
        };
        const auto& te = grid.edges[std::size_t(testEdge)];
        const geometry::Vec3 pMid = normalized(grid.triangles[std::size_t(te.triA)].circumcentre
                                               + grid.triangles[std::size_t(te.triB)].circumcentre);
        const double stepRad = 1'000.0 / geometry::PlanetRadius;
        const geometry::Vec3 leftPt = normalized(pMid - te.normal * stepRad);
        const geometry::Vec3 rightPt = normalized(pMid + te.normal * stepRad);
        const auto tCtx = planet::planetTerrainContext(p);
        const auto qLeft = terrain::sampleStructuralContract(tCtx, leftPt);
        const auto qRight = terrain::sampleStructuralContract(tCtx, rightPt);
        require(qLeft.nearestEdge == testEdge && qRight.nearestEdge == testEdge, "query selects exact nearest structural edge");
        require(qLeft.edgeThrowM == 4500.0f && qRight.edgeThrowM == 4500.0f, "edgeThrowM is exact and unsmeared");
        require(qLeft.edgeStrikeSlipM == -12000.0f && qRight.edgeStrikeSlipM == -12000.0f, "edgeStrikeSlipM is exact");
        require(qLeft.edgeThrustM == 7800.0f && qLeft.edgeNormalM == 0.0f && qLeft.edgeStrikeSlipAbsM == 12000.0f,
                "fallback edge query exposes exact per-mode cumulative histories");
        require(qLeft.boundary == tectonics::BoundaryClass::Suture, "query preserves Suture tag");
        require(qLeft.signedEdgeDistanceM > 900.0 && qLeft.signedEdgeDistanceM < 1100.0, "left signed distance ~ +1000 m");
        require(qRight.signedEdgeDistanceM < -900.0 && qRight.signedEdgeDistanceM > -1100.0, "right signed distance ~ -1000 m");

        auto tecCtx = planet::planetTectonicsContext(p);
        const std::vector<double> noSlip(grid.edges.size(), 0.0);
        tectonics::updateStructuralFabric(tecCtx, 1.0e6, noSlip, workers);
        return std::tuple{p.tectonics.fabric, qLeft, qRight, maxAdvectedAniso};
    };

    core::Workers w1(1), w4(4);
    const auto [fab1, qL1, qR1, aniso1] = runPipeline(&w1);
    const auto [fab4, qL4, qR4, aniso4] = runPipeline(&w4);
    require(fab1.cells.size() == fab4.cells.size() && fab1.edges.size() == fab4.edges.size(), "fabric sizes match 1 vs 4 workers");
    for (std::size_t i = 0; i < fab1.cells.size(); ++i) {
        const auto& a = fab1.cells[i];
        const auto& b = fab4.cells[i];
        require(a.principalAxis.x == b.principalAxis.x && a.principalAxis.y == b.principalAxis.y
                && a.principalAxis.z == b.principalAxis.z && a.anisotropy == b.anisotropy
                && a.cumulativeThrustM == b.cumulativeThrustM && a.cumulativeNormalM == b.cumulativeNormalM
                && a.cumulativeStrikeSlipM == b.cumulativeStrikeSlipM && a.peakBurialM == b.peakBurialM
                && a.cumulativeExhumationM == b.cumulativeExhumationM && a.volcanicEdificeM == b.volcanicEdificeM
                && a.coastalRetreatM == b.coastalRetreatM && a.boundary == b.boundary
                && a.regime == b.regime && a.facies == b.facies,
                "CellFabric bit-exact 1 vs 4 workers");
    }
    for (std::size_t e = 0; e < fab1.edges.size(); ++e) {
        require(fab1.edges[e] == fab4.edges[e], "EdgeKinematics bit-exact 1 vs 4 workers");
    }
    require(qL1.signedEdgeDistanceM == qL4.signedEdgeDistanceM && qR1.signedEdgeDistanceM == qR4.signedEdgeDistanceM,
            "StructuralContract query bit-exact 1 vs 4 workers");

    // Empty structural fabric (no active/fossil structural edges) must return nearestEdge == -1.
    auto emptyPlanet = makeTestPlanet(2);
    const auto emptyTctx = planet::planetTerrainContext(emptyPlanet);
    const auto scEmpty = terrain::sampleStructuralContract(emptyTctx, emptyPlanet.grid->centre[0]);
    require(scEmpty.nearestEdge == -1 && scEmpty.signedEdgeDistanceM == 0.0,
            "empty structural fabric must report nearestEdge == -1 and zero signedEdgeDistanceM");

    std::cout << "  Probe4: maxAdvectedAniso=" << aniso1
              << " qLeftDistM=" << qL1.signedEdgeDistanceM
              << " qRightDistM=" << qR1.signedEdgeDistanceM
              << " 1v4BitExact=true\n";
}

void probe5CheckpointRoundTrip() {
    auto p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(3, 3, 5));
    const std::size_t n = std::size_t(p.grid->cells);
    for (std::size_t i = 0; i < n; i += 7) {
        auto& cf = p.tectonics.fabric.cells[i];
        cf.principalAxis = normalized(cross(geometry::Vec3{0.0, 0.0, 1.0}, p.grid->centre[i]));
        cf.anisotropy = 0.72f;
        cf.cumulativeThrustM = 18'400.0f;
        cf.cumulativeNormalM = 3'200.0f;
        cf.cumulativeStrikeSlipM = -9'100.0f;
        cf.peakBurialM = 11'500.0f;
        cf.cumulativeExhumationM = 6'300.0f;
        cf.volcanicEdificeM = 1'250.0f;
        cf.coastalRetreatM = 480.0f;
        cf.boundary = tectonics::BoundaryClass::PullApart;
        cf.regime = tectonics::TectonicRegime::TransformBelt;
        cf.facies = {0.15f, 0.25f, 0.30f, 0.20f, 0.10f};
    }
    for (std::size_t e = 0; e < p.tectonics.fabric.edges.size(); e += 11) {
        p.tectonics.fabric.edges[e] = {
            .cumulativeThrowM = (e % 22 == 0) ? 2450.0f : -1350.0f,
            .cumulativeStrikeSlipM = -8300.0f,
            .cumulativeThrustM = 4200.0f,
            .cumulativeNormalM = 1100.0f,
            .cumulativeStrikeSlipAbsM = 9500.0f,
            .hangingWallSign = int8_t((e % 22 == 0) ? 1 : -1),
            .boundary = tectonics::BoundaryClass::Transform,
        };
    }
    const auto bytes = planet::serializePlanet(p);
    const auto loaded = planet::deserializePlanet(bytes);
    require(loaded.has_value(), "checkpoint with StructuralFabric must deserialize");
    require(loaded->tectonics.fabric.cells.size() == p.tectonics.fabric.cells.size(), "fabric.cells size round-trip");
    require(loaded->tectonics.fabric.edges.size() == p.tectonics.fabric.edges.size(), "fabric.edges size round-trip");
    for (std::size_t i = 0; i < p.tectonics.fabric.cells.size(); ++i) {
        const auto& a = p.tectonics.fabric.cells[i];
        const auto& b = loaded->tectonics.fabric.cells[i];
        require(a.principalAxis.x == b.principalAxis.x && a.principalAxis.y == b.principalAxis.y
                && a.principalAxis.z == b.principalAxis.z && a.anisotropy == b.anisotropy
                && a.cumulativeThrustM == b.cumulativeThrustM && a.cumulativeNormalM == b.cumulativeNormalM
                && a.cumulativeStrikeSlipM == b.cumulativeStrikeSlipM && a.peakBurialM == b.peakBurialM
                && a.cumulativeExhumationM == b.cumulativeExhumationM && a.volcanicEdificeM == b.volcanicEdificeM
                && a.coastalRetreatM == b.coastalRetreatM && a.boundary == b.boundary
                && a.regime == b.regime && a.facies == b.facies,
                "CellFabric must round-trip bit-exact through checkpoint");
    }
    for (std::size_t e = 0; e < p.tectonics.fabric.edges.size(); ++e) {
        require(loaded->tectonics.fabric.edges[e] == p.tectonics.fabric.edges[e],
                "EdgeKinematics must round-trip bit-exact through checkpoint");
    }
    // Reject corrupt edge polarity or negative mode magnitudes on checkpoint load.
    {
        auto badPol = p;
        badPol.tectonics.fabric.edges[0].hangingWallSign = 2;
        require(!planet::deserializePlanet(planet::serializePlanet(badPol)).has_value(),
                "checkpoint with invalid hangingWallSign must be rejected");
        auto badThrust = p;
        badThrust.tectonics.fabric.edges[0].cumulativeThrustM = -10.0f;
        require(!planet::deserializePlanet(planet::serializePlanet(badThrust)).has_value(),
                "checkpoint with negative edge cumulativeThrustM must be rejected");
    }
    std::cout << "  Probe5: fabricCheckpointBytes=" << bytes.size() << " bitExact=true\n";
}

geometry::Vec3 rotateZ(geometry::Vec3 v, double rad) {
    const double c = core::exact::cos(rad), s = core::exact::sin(rad);
    return {v.x * c - v.y * s, v.x * s + v.y * c, v.z};
}

void probe6UnderthrustLeftAndRightDonorPolarity() {
    auto p = makeTestPlanet(3);
    const auto& grid = *p.grid;
    const std::size_t n = std::size_t(grid.cells);
    for (std::size_t i = 0; i < n; ++i) {
        p.crust.felsic[i] = 0.0;
        p.crust.basalt[i] = 7'000.0 * grid.area[i];
        p.topography.elevation[i] = -3000.0f;
    }

    // Select two well-separated equatorial dual edges:
    //   edgeLeftDonor:  edge.left  is subducting donor -> edge.right is the physical hanging wall (hangingWallSign = -1)
    //   edgeRightDonor: edge.right is subducting donor -> edge.left  is the physical hanging wall (hangingWallSign = +1)
    int32_t edgeLeftDonor = -1, edgeRightDonor = -1;
    for (std::size_t e = 0; e < grid.edges.size(); ++e) {
        const auto& edge = grid.edges[e];
        const geometry::Vec3 mid = normalized(grid.centre[std::size_t(edge.left)] + grid.centre[std::size_t(edge.right)]);
        if (edgeLeftDonor < 0 && mid.x > 0.85 && std::abs(mid.z) < 0.15) {
            edgeLeftDonor = int32_t(e);
        } else if (edgeRightDonor < 0 && mid.x < -0.85 && std::abs(mid.z) < 0.15) {
            edgeRightDonor = int32_t(e);
        }
    }
    require(edgeLeftDonor >= 0 && edgeRightDonor >= 0, "found well-separated left-donor and right-donor test edges");

    const auto& eLD = grid.edges[std::size_t(edgeLeftDonor)];
    const auto& eRD = grid.edges[std::size_t(edgeRightDonor)];
    p.tectonics.underthrust.clear();
    p.tectonics.underthrust.push_back({.donor = eLD.left, .edge = edgeLeftDonor, .path = {}});
    p.tectonics.underthrust.push_back({.donor = eRD.right, .edge = edgeRightDonor, .path = {}});

    std::vector<double> stepSlip(grid.edges.size(), 0.0);
    stepSlip[std::size_t(edgeLeftDonor)] = 2'000.0;
    stepSlip[std::size_t(edgeRightDonor)] = 2'000.0;
    auto tctx = planet::planetTectonicsContext(p);
    tectonics::updateStructuralFabric(tctx, 1.0e6, stepSlip, nullptr);

    const auto checkCase = [&](int32_t edgeIdx, bool expectRightHanging, const char* label) {
        const auto& edge = grid.edges[std::size_t(edgeIdx)];
        const auto& ek = p.tectonics.fabric.edges[std::size_t(edgeIdx)];
        const int8_t expectedSign = expectRightHanging ? int8_t(-1) : int8_t(1);
        require(ek.hangingWallSign == expectedSign, label);
        const double expectedThrow = 2'000.0 * std::numbers::inv_sqrt3;
        require(std::abs(double(ek.cumulativeThrowM) - expectedThrow) < 1.0,
                "underthrust convergence must accumulate positive hanging-wall throw = slip * tan(30 deg)");
        require(std::abs(double(ek.cumulativeThrustM) - 2'000.0) < 1.0 && ek.cumulativeNormalM == 0.0f,
                "underthrust convergence must record thrust mode history");

        const tectonics::AdvectedFault* fault = nullptr;
        for (const auto& f : p.tectonics.fabric.faults)
            if (f.sourceEdge == edgeIdx) { fault = &f; break; }
        require(fault != nullptr, "active underthrust edge must spawn an AdvectedFault");

        const geometry::Vec3 hangCell = grid.centre[std::size_t(expectRightHanging ? edge.right : edge.left)];
        const geometry::Vec3 footCell = grid.centre[std::size_t(expectRightHanging ? edge.left : edge.right)];
        require(dot(fault->hangNormal, hangCell - footCell) > 0.0,
                "AdvectedFault::hangNormal must point physically toward the overriding hanging wall");

        const geometry::Vec3 pMid = normalized(grid.triangles[std::size_t(edge.triA)].circumcentre
                                               + grid.triangles[std::size_t(edge.triB)].circumcentre);
        const geometry::Vec3 toHang = normalized((hangCell - footCell) - pMid * dot(hangCell - footCell, pMid));
        const double stepRad = 1'500.0 / geometry::PlanetRadius;
        const geometry::Vec3 hangPt = normalized(pMid + toHang * stepRad);
        const geometry::Vec3 footPt = normalized(pMid - toHang * stepRad);

        // (a) AdvectedFault query before advection
        const auto tqCtx = planet::planetTerrainContext(p);
        const auto qHang = terrain::sampleStructuralContract(tqCtx, hangPt);
        const auto qFoot = terrain::sampleStructuralContract(tqCtx, footPt);
        require(qHang.faultId == fault->id && qFoot.faultId == fault->id, "query hits AdvectedFault before advection");
        require(qHang.signedEdgeDistanceM > 1000.0 && qFoot.signedEdgeDistanceM < -1000.0,
                "AdvectedFault query must return +distance on hanging wall and -distance on footwall");
        require(std::abs(double(qHang.edgeThrowM) - expectedThrow) < 1.0
                && std::abs(double(qHang.edgeThrustM) - 2'000.0) < 1.0,
                "AdvectedFault query must expose positive hanging-wall throw and thrust history");

        // (b) Fallback EdgeKinematics query (with faults cleared on a copy)
        auto pFallback = p;
        pFallback.tectonics.fabric.faults.clear();
        pFallback.tectonics.fabric.faultCellOffsets.clear();
        pFallback.tectonics.fabric.faultCellIndices.clear();
        const auto fbCtx = planet::planetTerrainContext(pFallback);
        const auto fbHang = terrain::sampleStructuralContract(fbCtx, hangPt);
        const auto fbFoot = terrain::sampleStructuralContract(fbCtx, footPt);
        require(fbHang.faultId == 0 && fbHang.nearestEdge == edgeIdx && fbFoot.nearestEdge == edgeIdx,
                "fallback query selects static edge when faults are absent");
        require(fbHang.signedEdgeDistanceM > 1000.0 && fbFoot.signedEdgeDistanceM < -1000.0,
                "fallback edge query must preserve physical hanging-wall (+) vs footwall (-) polarity");
        return std::tuple{fault->id, pMid, toHang};
    };

    const auto [idLD, midLD, hangLD] = checkCase(edgeLeftDonor, true, "left-donor underthrust sets hangingWallSign = -1 (right hanging wall)");
    const auto [idRD, midRD, hangRD] = checkCase(edgeRightDonor, false, "right-donor underthrust sets hangingWallSign = +1 (left hanging wall)");

    // (c) Rigidly advect both faults by ~550 km around Z and detach from static edges.
    p.tectonics.underthrust.clear();
    const double driftAngle = 550'000.0 / geometry::PlanetRadius;
    const double driftDt = 10.0e6;
    const geometry::Vec3 omega{0.0, 0.0, driftAngle / driftDt};
    for (std::size_t i = 0; i < n; ++i)
        p.lid.velocity[i] = cross(omega, grid.centre[i]) * geometry::PlanetRadius;
    tectonics::advectFaults(planet::planetCrustTransportContext(p), driftDt);
    p.lid.velocity.assign(n, geometry::Vec3{});
    const std::vector<double> noSlip(grid.edges.size(), 0.0);
    tectonics::updateStructuralFabric(tctx, 2.0e6, noSlip, nullptr);

    const auto checkDrifted = [&](const planet::Planet& planetRef, uint64_t fid,
                                  geometry::Vec3 origMid, geometry::Vec3 origToHang, const char* stage) {
        const geometry::Vec3 rotMid = normalized(rotateZ(origMid, driftAngle));
        const geometry::Vec3 rotHang = normalized(rotateZ(origToHang, driftAngle));
        const double stepRad = 4'000.0 / geometry::PlanetRadius;
        const auto tqCtx = planet::planetTerrainContext(planetRef);
        const auto qH = terrain::sampleStructuralContract(tqCtx, normalized(rotMid + rotHang * stepRad));
        const auto qF = terrain::sampleStructuralContract(tqCtx, normalized(rotMid - rotHang * stepRad));
        require(qH.faultId == fid && qF.faultId == fid, stage);
        require(qH.signedEdgeDistanceM > 1000.0 && qF.signedEdgeDistanceM < -1000.0, stage);
        require(qH.edgeThrowM > 1000.0f && qH.edgeThrustM > 1900.0f, stage);
    };
    checkDrifted(p, idLD, midLD, hangLD, "left-donor fault preserves physical hanging-wall polarity after advection");
    checkDrifted(p, idRD, midRD, hangRD, "right-donor fault preserves physical hanging-wall polarity after advection");

    // (d) Checkpoint serialization round-trip preserves polarity and mode histories bit-exact.
    const auto bytes = planet::serializePlanet(p);
    const auto loaded = planet::deserializePlanet(bytes);
    require(loaded.has_value(), "underthrust polarity checkpoint must deserialize");
    require(loaded->tectonics.fabric.faults == p.tectonics.fabric.faults, "advected faults bit-exact after checkpoint");
    require(loaded->tectonics.fabric.edges == p.tectonics.fabric.edges, "edge kinematics bit-exact after checkpoint");
    checkDrifted(*loaded, idLD, midLD, hangLD, "left-donor fault preserves physical hanging-wall polarity after checkpoint");
    checkDrifted(*loaded, idRD, midRD, hangRD, "right-donor fault preserves physical hanging-wall polarity after checkpoint");
    std::cout << "  Probe6: leftDonorId=" << idLD << " rightDonorId=" << idRD
              << " polarityPrePostAdvectAndCheckpoint=ok\n";
}

void probe7NormalReverseReversalAndModeHistories() {
    auto p = makeTestPlanet(3);
    const auto& grid = *p.grid;
    const std::size_t n = std::size_t(grid.cells);
    for (std::size_t i = 0; i < n; ++i) {
        p.crust.felsic[i] = 26'000.0 * grid.area[i];
        p.topography.elevation[i] = 500.0f;
    }

    // Pick two isolated equatorial edges to test:
    //   edgeRev:    1 km horizontal shortening followed by 1 km normal extension (+ strike-slip reversal), right hanging wall.
    //   edgeCancel: 1 km horizontal shortening followed by 1/3 km normal extension -> net throw ~ 0, modes preserved!
    int32_t edgeRev = -1, edgeCancel = -1;
    for (std::size_t e = 0; e < grid.edges.size(); ++e) {
        const auto& edge = grid.edges[e];
        const geometry::Vec3 mid = normalized(grid.centre[std::size_t(edge.left)] + grid.centre[std::size_t(edge.right)]);
        if (edgeRev < 0 && mid.x > 0.85 && std::abs(mid.z) < 0.15) edgeRev = int32_t(e);
        else if (edgeCancel < 0 && mid.x < -0.85 && std::abs(mid.z) < 0.15) edgeCancel = int32_t(e);
    }
    require(edgeRev >= 0 && edgeCancel >= 0, "found isolated reversal and exact-cancellation test edges");

    const auto setEdgeMotion = [&](int32_t edgeIdx, double vNorm, double vTan) {
        const auto& edge = grid.edges[std::size_t(edgeIdx)];
        const std::size_t l = std::size_t(edge.left), r = std::size_t(edge.right);
        const geometry::Vec3 mid = normalized(grid.centre[l] + grid.centre[r]);
        const geometry::Vec3 tanDir = normalized(cross(mid, edge.normal));
        const geometry::Vec3 dvMid = edge.normal * vNorm + tanDir * vTan;
        p.lid.velocity[l] = tectonics::parallelTransportTangentS2(dvMid * 0.5, mid, grid.centre[l]);
        p.lid.velocity[r] = tectonics::parallelTransportTangentS2(dvMid * -0.5, mid, grid.centre[r]);
    };

    // Make edgeRev have thicker right block (so right is hanging wall: hangingWallSign = -1),
    // and edgeCancel have thicker left block (so left is hanging wall: hangingWallSign = +1).
    p.crust.felsic[std::size_t(grid.edges[std::size_t(edgeRev)].right)] = 36'000.0 * grid.area[std::size_t(grid.edges[std::size_t(edgeRev)].right)];
    p.crust.felsic[std::size_t(grid.edges[std::size_t(edgeCancel)].left)] = 36'000.0 * grid.area[std::size_t(grid.edges[std::size_t(edgeCancel)].left)];

    const double dt = 1.0e4; // 10 kyr -> 0.10 m/yr gives 1,000 m displacement (strictly above TectonicRefStrainPerYear * distance)
    const std::vector<double> noSlip(grid.edges.size(), 0.0);
    auto tctx = planet::planetTectonicsContext(p);

    // Phase 1: 1 km horizontal shortening (+ 500 m dextral strike-slip on edgeRev); 900 m shortening on edgeCancel.
    p.lid.velocity.assign(n, geometry::Vec3{});
    setEdgeMotion(edgeRev, 0.10, 0.05);
    setEdgeMotion(edgeCancel, 0.09, 0.0);
    tectonics::updateStructuralFabric(tctx, dt, noSlip, nullptr);

    const double expectedShortThrow = 1'000.0 * std::numbers::inv_sqrt3; // +577.35 m (hanging wall UP)
    const double expectedNormalDrop = 1'000.0 * std::numbers::sqrt3;     // -1732.05 m (hanging wall DOWN)
    {
        const auto& ekRev = p.tectonics.fabric.edges[std::size_t(edgeRev)];
        require(ekRev.hangingWallSign == -1, "edgeRev establishes right hanging wall (hangingWallSign = -1)");
        require(std::abs(double(ekRev.cumulativeThrowM) - expectedShortThrow) < 1.0,
                "1 km shortening raises hanging wall by +1000 * tan(30 deg) m");
        require(std::abs(double(ekRev.cumulativeThrustM) - 1'000.0) < 1.0 && ekRev.cumulativeNormalM == 0.0f,
                "phase 1 records 1 km thrust and 0 normal history");
        require(std::abs(double(ekRev.cumulativeStrikeSlipM) - 500.0) < 1.0
                && std::abs(double(ekRev.cumulativeStrikeSlipAbsM) - 500.0) < 1.0,
                "phase 1 records 500 m signed & abs strike-slip");
    }

    // Phase 2: Reversal on the same contacts!
    //   edgeRev:    1 km normal extension + 500 m opposite strike-slip (sinistral) -> net strike-slip ~ 0, abs ~ 1000 m.
    //   edgeCancel: 300 m normal extension -> +900*tan(30 deg) - 300*tan(60 deg) = 0 -> exact net throw cancellation!
    p.lid.velocity.assign(n, geometry::Vec3{});
    setEdgeMotion(edgeRev, -0.10, -0.05);
    setEdgeMotion(edgeCancel, -0.03, 0.0);
    tectonics::updateStructuralFabric(tctx, dt, noSlip, nullptr);

    const double expectedNetRevThrow = expectedShortThrow - expectedNormalDrop; // -1154.70 m
    const auto& eRev = grid.edges[std::size_t(edgeRev)];
    const auto& ekRev = p.tectonics.fabric.edges[std::size_t(edgeRev)];
    const auto& ekCancel = p.tectonics.fabric.edges[std::size_t(edgeCancel)];
    require(ekRev.hangingWallSign == -1, "reversal preserves established hanging-wall plane polarity");
    require(std::abs(double(ekRev.cumulativeThrowM) - expectedNetRevThrow) < 2.0,
            "1 km shortening + 1 km normal extension must yield opposite-sense net throw = 1000*(tan30 - tan60)");
    require(std::abs(double(ekRev.cumulativeThrustM) - 1'000.0) < 1.0
            && std::abs(double(ekRev.cumulativeNormalM) - 1'000.0) < 1.0,
            "per-mode shortening & extension histories remain preserved separately on reversal");
    require(std::abs(double(ekRev.cumulativeStrikeSlipM)) < 1.0
            && std::abs(double(ekRev.cumulativeStrikeSlipAbsM) - 1'000.0) < 2.0,
            "reversed strike-slip cancels signed net slip while preserving cumulative strike-slip magnitude");
    require(std::abs(double(ekCancel.cumulativeThrowM)) < 2.0
            && std::abs(double(ekCancel.cumulativeThrustM) - 900.0) < 1.0
            && std::abs(double(ekCancel.cumulativeNormalM) - 300.0) < 1.0,
            "exact throw cancellation yields ~0 net throw while preserving non-zero thrust and normal mode histories");

    // Verify public StructuralContract query exposes signed net throw AND per-mode edge + cell histories.
    const geometry::Vec3 pMidRev = normalized(grid.triangles[std::size_t(eRev.triA)].circumcentre
                                              + grid.triangles[std::size_t(eRev.triB)].circumcentre);
    const geometry::Vec3 toHangRev = normalized((grid.centre[std::size_t(eRev.right)] - grid.centre[std::size_t(eRev.left)])
                                                - pMidRev * dot(grid.centre[std::size_t(eRev.right)] - grid.centre[std::size_t(eRev.left)], pMidRev));
    const double stepRad = 1'500.0 / geometry::PlanetRadius;
    const auto tqCtx = planet::planetTerrainContext(p);
    const auto qHang = terrain::sampleStructuralContract(tqCtx, normalized(pMidRev + toHangRev * stepRad));
    const auto qFoot = terrain::sampleStructuralContract(tqCtx, normalized(pMidRev - toHangRev * stepRad));
    require(qHang.faultId != 0 && qHang.faultId == qFoot.faultId, "query returns reversed AdvectedFault");
    require(qHang.signedEdgeDistanceM > 1000.0 && qFoot.signedEdgeDistanceM < -1000.0,
            "reversed fault still reports +distance on right hanging wall and -distance on left footwall");
    require(std::abs(double(qHang.edgeThrowM) - expectedNetRevThrow) < 2.0,
            "StructuralContract::edgeThrowM exposes negative net vertical throw after normal reversal");
    require(std::abs(double(qHang.edgeThrustM) - 1'000.0) < 1.0
            && std::abs(double(qHang.edgeNormalM) - 1'000.0) < 1.0
            && std::abs(double(qHang.edgeStrikeSlipM)) < 1.0
            && std::abs(double(qHang.edgeStrikeSlipAbsM) - 1'000.0) < 2.0,
            "StructuralContract exposes fault per-mode thrust, normal, and strike-slip histories");
    require(qHang.cumulativeThrustM > 100.0f && qHang.cumulativeNormalM > 100.0f && qHang.cumulativeStrikeSlipM > 100.0f,
            "StructuralContract exposes barycentrically sampled cell-level per-mode cumulative histories");

    // Verify exact-cancellation fault is still queryable (not silently dropped when net throw ~ 0).
    const auto& eCan = grid.edges[std::size_t(edgeCancel)];
    const geometry::Vec3 pMidCan = normalized(grid.triangles[std::size_t(eCan.triA)].circumcentre
                                              + grid.triangles[std::size_t(eCan.triB)].circumcentre);
    const auto qCan = terrain::sampleStructuralContract(tqCtx, pMidCan);
    require(qCan.faultId != 0 && std::abs(double(qCan.edgeThrowM)) < 2.0
            && std::abs(double(qCan.edgeThrustM) - 900.0) < 1.0
            && std::abs(double(qCan.edgeNormalM) - 300.0) < 1.0,
            "exact-cancellation fault remains queryable with ~0 net throw and preserved mode histories");

    // Advect + checkpoint round-trip -> verify reversed fault & cell mode histories persist cleanly.
    const uint64_t revFaultId = qHang.faultId;
    const double driftAngle = 500'000.0 / geometry::PlanetRadius;
    const double driftDt = 10.0e6;
    const geometry::Vec3 omega{0.0, 0.0, driftAngle / driftDt};
    std::vector<double> flux(grid.edges.size(), 0.0);
    for (std::size_t i = 0; i < n; ++i)
        p.lid.velocity[i] = cross(omega, grid.centre[i]) * geometry::PlanetRadius;
    for (std::size_t e = 0; e < grid.edges.size(); ++e) {
        const auto& edge = grid.edges[e];
        const geometry::Vec3 mid = normalized(grid.centre[std::size_t(edge.left)] + grid.centre[std::size_t(edge.right)]);
        flux[e] = dot(cross(omega, mid) * geometry::PlanetRadius, edge.normal) * edge.length;
    }
    auto trCtx = planet::planetCrustTransportContext(p);
    tectonics::moveCrust(trCtx, flux, driftDt, nullptr, false);

    const auto bytes = planet::serializePlanet(p);
    const auto loaded = planet::deserializePlanet(bytes);
    require(loaded.has_value(), "reversed fault checkpoint must deserialize");
    const geometry::Vec3 rotMid = normalized(rotateZ(pMidRev, driftAngle));
    const geometry::Vec3 rotHang = normalized(rotateZ(toHangRev, driftAngle));
    const double rotStep = 4'000.0 / geometry::PlanetRadius;
    const auto loadedCtx = planet::planetTerrainContext(*loaded);
    const auto qDriftH = terrain::sampleStructuralContract(loadedCtx, normalized(rotMid + rotHang * rotStep));
    const auto qDriftF = terrain::sampleStructuralContract(loadedCtx, normalized(rotMid - rotHang * rotStep));
    require(qDriftH.faultId == revFaultId && qDriftF.faultId == revFaultId,
            "drifted + checkpointed reversed fault preserves persistent faultId");
    require(qDriftH.signedEdgeDistanceM > 1000.0 && qDriftF.signedEdgeDistanceM < -1000.0,
            "drifted + checkpointed reversed fault preserves hanging-wall polarity");
    require(std::abs(double(qDriftH.edgeThrowM) - expectedNetRevThrow) < 2.0
            && std::abs(double(qDriftH.edgeThrustM) - 1'000.0) < 1.0
            && std::abs(double(qDriftH.edgeNormalM) - 1'000.0) < 1.0
            && std::abs(double(qDriftH.edgeStrikeSlipM)) < 1.0
            && std::abs(double(qDriftH.edgeStrikeSlipAbsM) - 1'000.0) < 2.0,
            "drifted + checkpointed reversed fault preserves net throw and all per-mode histories");
    require(qDriftH.cumulativeThrustM > 0.0f && qDriftH.cumulativeNormalM > 0.0f && qDriftH.cumulativeStrikeSlipM > 0.0f,
            "drifted + checkpointed cell fabric preserves per-mode histories via StructuralContract");
    std::cout << "  Probe7: netRevThrowM=" << qDriftH.edgeThrowM
              << " edgeThrustM=" << qDriftH.edgeThrustM
              << " edgeNormalM=" << qDriftH.edgeNormalM
              << " edgeStrikeAbsM=" << qDriftH.edgeStrikeSlipAbsM
              << " cancelThrowM=" << qCan.edgeThrowM << '\n';
}

} // namespace

void testStructuralContracts() {
    probe1CollisionRiftingStrikeSlipPersistence();
    probe2DirectionalSutureReactivation();
    probe3CratonBasementDecoupling();
    probe4AdvectionQueryAndDeterminism();
    probe5CheckpointRoundTrip();
    probe6UnderthrustLeftAndRightDonorPolarity();
    probe7NormalReverseReversalAndModeHistories();
}
