#include "isostasy/fn/SurfaceElevation.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "glaciology/constant/Ice.hpp"
#include "grid/type/IcoGrid.hpp"
#include "isostasy/fn/FlexuralSolver.hpp"
#include "isostasy/type/TopographyState.hpp"
#include "mantle/fn/Mantle.hpp"
#include "mantle/type/MantleState.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/type/OceanState.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/SedimentCompaction.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/ElasticThickness.hpp"
#include "tectonics/fn/SlabGeometry.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/fn/Tectonics.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <span>

namespace derivean::isostasy {
namespace {

bool gatherSlabLoads(const SurfaceElevationContext& ctx, const tectonics::ElasticThicknessInput& teIn, FlexWorkspace& ws) {
    const grid::IcoGrid& grid = ctx.grid;
    const int32_t n = grid.cells;
    ws.slabEdgeMassKg.assign(std::size_t(n), {});
    ws.slabEdgeSinDip.assign(std::size_t(n), {});
    ws.slabForceN.assign(std::size_t(n), 0.0);
    ws.brokenEdge.assign(grid.edges.size(), 0);
    bool anyBroken = false;
    const auto activeBreakKgFor = [&](int donor) {
        const double lid = ctx.lid.solidLid.empty() ? ctx.lithosphereM : double(ctx.lid.solidLid[std::size_t(donor)]);
        return tectonics::activeSlabPullThresholdKgPerM(tectonics::effectiveElasticThicknessM(teIn, std::size_t(donor), false), lid);
    };
    for (const auto& contact : ctx.tectonics.underthrust) {
        if (contact.donor < 0 || contact.donor >= n || contact.edge < 0 || std::size_t(contact.edge) >= grid.edges.size()) continue;
        const uint8_t deg = grid.degree[std::size_t(contact.donor)];
        for (uint8_t k = 0; k < deg; ++k) {
            if (grid.cellEdges[std::size_t(contact.donor)][k] != contact.edge) continue;
            ws.slabEdgeMassKg[std::size_t(contact.donor)][k] += contact.path.signedAttachedKg;
            ws.slabEdgeSinDip[std::size_t(contact.donor)][k] = tectonics::slabDescent(contact.path.dipRad);
            break;
        }
    }
    const bool hasPullMass = ctx.tectonics.slabPullMass.size() == std::size_t(n);
    const bool useBasaltFallback = ctx.tectonics.underthrust.empty() && ctx.tectonics.slabPullMass.empty()
        && ctx.tectonics.slabBasalt.size() == std::size_t(n);
    // Project trench vertical load by sin(dip) (Zhong & Gurnis 1994; Watts 2001) and bound
    // multi-edge cell junctions by effective trench diameter 2*sqrt(A/pi) for LOD invariance.
    constexpr double ForcePerMass = tectonics::SlabStressGuideEfficiency * physics::Gravity;
    for (int i = 0; i < n; ++i) {
        const uint8_t deg = grid.degree[std::size_t(i)];
        double cellBreakKgPerM = -1.0, cellForceN = 0.0, maxSinDip = 0.0;
        for (uint8_t k = 0; k < deg; ++k) {
            double m = ws.slabEdgeMassKg[std::size_t(i)][k];
            if (hasPullMass) m += ctx.tectonics.slabPullMass[std::size_t(i)][k];
            else if (useBasaltFallback && ctx.tectonics.slabBasalt[std::size_t(i)][k] > 0.0)
                m += ctx.tectonics.slabBasalt[std::size_t(i)][k]
                    * (petrology::BasaltDensity / petrology::ResidualDensity) * (petrology::ResidualDensity - petrology::MantleDensity);
            if (m == 0.0) continue;
            const int e = grid.cellEdges[std::size_t(i)][k];
            const double edgeLen = grid.edges[std::size_t(e)].length;
            const double sinDip = ws.slabEdgeSinDip[std::size_t(i)][k] > 0.0 ? ws.slabEdgeSinDip[std::size_t(i)][k] : petrology::SlabDescent;
            maxSinDip = std::max(maxSinDip, sinDip);
            const double maxForceN = tectonics::MaxNetSlabPullNPerM * edgeLen * sinDip;
            cellForceN += std::clamp(m * ForcePerMass * sinDip, -maxForceN, maxForceN);
            if (m > 0.0) {
                if (cellBreakKgPerM < 0.0) cellBreakKgPerM = activeBreakKgFor(i);
                if (m > cellBreakKgPerM * edgeLen) { ws.brokenEdge[std::size_t(e)] = 1; anyBroken = true; }
            }
        }
        const double cellCapN = tectonics::MaxNetSlabPullNPerM * maxSinDip * (2.0 * std::sqrt(grid.area[std::size_t(i)] / std::numbers::pi));
        ws.slabForceN[std::size_t(i)] = std::clamp(cellForceN, -cellCapN, cellCapN);
    }
    return anyBroken;
}

} // namespace

FlexureSolveStatus updateElevation(const SurfaceElevationContext& ctx, core::Workers* workers) {
    const grid::IcoGrid& grid = ctx.grid;
    const int32_t n = grid.cells;
    const std::size_t nSize = std::size_t(n);
    FlexWorkspace& ws = flexWorkspace();
    const tectonics::ElasticThicknessInput teIn{grid, ctx.crust, ctx.lid, ctx.tectonics, ctx.mantleTemp,
                                                ctx.surfaceKelvin, ctx.surfaceThermalResponse,
                                                ctx.mantlePotentialKelvin, ctx.lithosphereM, ctx.ageYears};
    const tectonics::ColumnLoadView loadView{grid, ctx.crust, ctx.lid, ctx.ocean, ctx.topography.elevation,
                                             ctx.freshwaterCellM3, ctx.freshwaterLevel, ctx.mantleTemp,
                                             ctx.surfaceKelvin, ctx.surfaceThermalResponse, ctx.mantlePotentialKelvin,
                                             ctx.surfacePressurePa, ctx.lithosphereM, ctx.ageYears};

    // Gather signed attached slab mass excess per donor cell and mark active megathrust
    // edges for broken-plate free-edge flexure (Zhong & Gurnis 1994; Watts 2001).
    const bool anyBroken = gatherSlabLoads(ctx, teIn, ws);
    const bool hasOcean = ctx.ocean.surfaceWater > 0.0 && ctx.ocean.seaLevel != ocean::DryWaterLevel && ctx.ocean.oceanWet.size() == nSize;
    const bool hasMagma = ctx.crust.magmaticCrust.size() == nSize;
    const bool canWarmStart = ctx.topography.elevation.size() == nSize;
    const double radScale = mantle::radiogenicHeatAt(ctx.ageYears);
    const bool hasBasement = ctx.crust.basement.size() == nSize;
    const bool hasDivergence = ctx.lid.divergence.size() == nSize;
    const bool hasGiaIce = ctx.giaIceLoadM.size() == nSize;
    ws.externalM.resize(nSize); ws.kNorm.resize(nSize); ws.rigidityNorm.resize(nSize);
    ws.rhs.resize(nSize); ws.flexed.resize(nSize);

    // Exact wavelength-dependent spherical-shell Stokes surface dynamic topography (-tau_rr(1)/(rho_asth*g);
    // Hager & Richards 1989; Forte & Peltier 1987; Kramer et al. 2021). Skip when synthetic fixtures zero mantleTemp.
    const bool hasMantleThermal = ctx.mantleTemp.size() == nSize
        && std::any_of(ctx.mantleTemp.begin(), ctx.mantleTemp.end(), [](float t) { return t != 0.0f; });
    std::span<const double> dynTopoField;
    double northDynTopo = 0.0, southDynTopo = 0.0;
    if (hasMantleThermal && ctx.mantle.basis
        && ctx.mantleCellSamples.size() == nSize && !ctx.mantle.temp.empty()) {
        if (ctx.mantle.dynamicTopographyM.size() == ctx.mantle.temp.size()) {
            dynTopoField = ctx.mantle.dynamicTopographyM;
        } else {
            mantle::computeMantleDynamicTopography(ctx.mantle, ws.dynTopo);
            if (ws.dynTopo.size() == ctx.mantle.temp.size()) dynTopoField = ws.dynTopo;
        }
        if (!dynTopoField.empty()) {
            const spectral::SpectralBasis& mb = ctx.mantle.spectralBasis();
            const double invLon = mb.nLon > 0 ? 1.0 / double(mb.nLon) : 0.0;
            const int southBase = (mb.nLat - 1) * mb.nLon;
            for (int i = 0; i < mb.nLon; ++i) {
                northDynTopo += dynTopoField[std::size_t(i)];
                southDynTopo += dynTopoField[std::size_t(southBase + i)];
            }
            northDynTopo *= invLon;
            southDynTopo *= invLon;
        }
    }

    const auto evalElev = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const std::size_t idx = std::size_t(i);
            const double area = grid.area[idx];
            const auto load = tectonics::columnLoadAt(loadView, idx);
            ctx.crust.crust[idx] = float(load.crustM);

            const double te = tectonics::effectiveElasticThicknessAt(teIn, idx, true, radScale);
            const double dFlex = tectonics::FlexRigidityPerTe3 * te * te * te;
            ws.rigidityNorm[idx] = dFlex / (petrology::AsthenosphereDensity * physics::Gravity);

            // Exact 1-shot submarine restoring buoyancy (Watts 2001, Eq. 3.16).
            const bool submarine = hasOcean && ctx.ocean.oceanWet[idx] != 0;
            const double restoringDensity = petrology::AsthenosphereDensity - (submarine ? physics::SeawaterDensity : 0.0);
            ws.kNorm[idx] = restoringDensity / petrology::AsthenosphereDensity;

            // Physical trench drawdown from per-edge capped attached slab pull (Zhong & Gurnis 1994;
            // Billen & Gurnis 2001). Applying nodal force/area without area-dependent nodal clipping
            // lets solveFlexuralPlate spread the load across pi*alpha while conserving exact sum(A_i q_i).
            const double slabStressOverRhoM = ws.slabForceN[idx] > 0.0
                ? (ws.slabForceN[idx] / area) / (petrology::AsthenosphereDensity * physics::Gravity)
                : 0.0;

            double thermal = 0.0;
            if (!dynTopoField.empty()) {
                const spectral::SpectralBasis& mb = ctx.mantle.spectralBasis();
                thermal = mantle::interpolateMantle(ctx.mantleCellSamples[idx], dynTopoField);
                const geometry::Vec3 u = grid.centre[idx];
                if (!mb.mu.empty() && (u.z > mb.mu.front() || u.z < mb.mu.back())) {
                    const bool north = u.z > 0.0;
                    const double cosRing = mb.cosLat[std::size_t(north ? 0 : mb.nLat - 1)];
                    const double cosU = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
                    const double poleWeight = cosRing > 0.0 ? std::clamp(1.0 - cosU / cosRing, 0.0, 1.0) : 1.0;
                    if (poleWeight > 0.0) thermal = std::lerp(thermal, north ? northDynTopo : southDynTopo, poleWeight);
                }
            }

            // Match ColumnLoad compacted sediment thickness in hExt for consistent flexural basement deflection.
            const double sedM = petrology::compactSedimentColumn(ctx.crust.sediment.size() == nSize ? ctx.crust.sediment[idx] / area : 0.0,
                ctx.crust.basaltSediment.size() == nSize ? ctx.crust.basaltSediment[idx] / area : 0.0, 0.0).compactedThicknessM;
            const double lavaM = hasMagma ? (ctx.crust.magmaticCrust[idx].lava.volume / area) / petrology::MoltenDensityFactor : 0.0;
            constexpr double PlatformFelsicM = 41'500.0; // Christensen & Mooney (1995) Table 3 shield/platform
            constexpr double TectonicRefStrainPerYear = 1.0e-15 * astronomy::JulianYear; // Kohlstedt et al. (1995)
            const double felsicM = ctx.crust.felsic.size() == nSize ? ctx.crust.felsic[idx] / area : 0.0;
            double orogenWeight = 0.0;
            if (hasDivergence) {
                if (ctx.lid.divergence[idx] < 0.0f)
                    orogenWeight = std::clamp(-double(ctx.lid.divergence[idx]) / TectonicRefStrainPerYear, 0.0, 1.0);
            } else if (hasBasement && ctx.crust.basement[idx] == petrology::Basement::Orogen) {
                orogenWeight = 1.0;
            }
            // Beaumont (1981); Jordan (1981): excess crust above 41.5 km loads plate up to 600 K décollement.
            const double thrustLoadM = (orogenWeight > 0.0 && felsicM > PlatformFelsicM && te > 0.0)
                ? orogenWeight * std::min(felsicM - PlatformFelsicM, tectonics::brittleCrustShareAt(teIn, idx, felsicM, radScale) * felsicM) : 0.0;
            const double hExt = sedM + lavaM + thrustLoadM;
            ws.externalM[idx] = hExt;
    // Viscoelastic-lagged continental ice-sheet overburden for flexural GIA depression/rebound (Peltier 1974; Lambeck 1993).
            const double iceLoad = hasGiaIce ? (glaciology::IceDensityKgM3 / petrology::AsthenosphereDensity) * std::max(0.0, double(ctx.giaIceLoadM[idx])) : 0.0;
            if (submarine) {
                double seaHead = ocean::marineLevelAt(ctx.ocean, ctx.topography.elevation, idx);
                if (seaHead == ocean::DryWaterLevel) seaHead = ctx.ocean.seaLevel;
                ws.rhs[idx] = (load.airyM + thermal) - ws.kNorm[idx] * hExt - slabStressOverRhoM - iceLoad
                    - (physics::SeawaterDensity / petrology::AsthenosphereDensity) * (seaHead - tectonics::ReferenceDatum);
            } else {
                const double waterLoad = (physics::LiquidEquivalentDensity / petrology::AsthenosphereDensity)
                    * ocean::surfaceWaterDepth(ctx.ocean, grid.area, ctx.topography.elevation, ctx.freshwaterCellM3, ctx.freshwaterLevel, idx);
                ws.rhs[idx] = (load.airyM - hExt) - slabStressOverRhoM + thermal - waterLoad - iceLoad;
            }
            ws.flexed[idx] = (canWarmStart && std::isfinite(ctx.topography.elevation[idx]))
                ? (double(ctx.topography.elevation[idx]) - tectonics::ReferenceDatum - hExt) : (ws.rhs[idx] / ws.kNorm[idx]);
        }
    };
    if (workers && n >= 2048) workers->parallelFor(n, evalElev, 512); else evalElev(0, n);

    FlexureSolveStatus flexStatus = solveFlexuralPlate(grid, ws, ws.flexed, ws.rhs, ws.kNorm, ws.rigidityNorm, ws.brokenEdge, anyBroken, workers);
    ws.height.resize(nSize);
    const auto writeHeight = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            ws.height[std::size_t(i)] = ws.externalM[std::size_t(i)] + ws.flexed[std::size_t(i)];
            ctx.topography.elevation[std::size_t(i)] = float(tectonics::ReferenceDatum + ws.height[std::size_t(i)]);
        }
    };
    if (workers && n >= 4096) workers->parallelFor(n, writeHeight, 1024); else writeHeight(0, n);
    for (int i = 0; i < n; ++i) if (!std::isfinite(ctx.topography.elevation[std::size_t(i)])) { flexStatus.converged = false; break; }
    ctx.topography.curvature.resize(nSize);
    ctx.topography.macroGrad.resize(nSize);
    const auto evalRelief = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double elevation = ctx.topography.elevation[i];
            double curvature = 0.0;
            geometry::Vec3 slope{};
            for (int k = 0; k < grid.degree[i]; ++k) {
                const int neighbor = grid.neighbors[i][k];
                curvature += grid.edges[grid.cellEdges[i][k]].weight * (ws.height[neighbor] - ws.height[i]);
                slope = slope + grid.slopeWeights[i][k] * (double(ctx.topography.elevation[neighbor]) - elevation);
            }
            ctx.topography.curvature[i] = float(curvature / grid.area[i]);
            ctx.topography.macroGrad[i] = slope;
        }
    };
    if (workers && n >= 2048) workers->parallelFor(n, evalRelief, 512); else evalRelief(0, n);
    return flexStatus;
}

} // namespace derivean::isostasy
