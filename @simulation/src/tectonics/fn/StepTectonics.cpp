#include "tectonics/fn/Tectonics.hpp"
#include "tectonics/fn/TectonicsInternal.hpp"

#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Earth.hpp"
#include "profile/fn/StageTrace.hpp"
#include "profile/fn/StepProfile.hpp"
#include "rheology/fn/Rheology.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/Crust.hpp"
#include "tectonics/fn/CrustTransport.hpp"
#include "tectonics/fn/GeologicalMemory.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/SlabGeometry.hpp"
#include "tectonics/fn/StructuralFabric.hpp"
#include "tectonics/fn/Subduction.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace derivean::tectonics {
namespace {

SubductionContext subductionViewFor(const TectonicsContext& ctx) {
    return {
        ctx.grid, ctx.crust, ctx.lid, ctx.tectonics, ctx.mantle, ctx.mantleCellSamples,
        ctx.ocean, ctx.elevation, ctx.freshwaterCellM3, ctx.freshwaterLevel, ctx.freshwaterVolume,
        ctx.mantleTemp, ctx.ageYears, ctx.surfaceKelvin, ctx.surfaceThermalResponse,
        ctx.mantlePotentialKelvin, ctx.surfacePressurePa, ctx.lithosphereM, ctx.magmaOceanClosed,
        ctx.interiorFelsic, ctx.interiorBasalt, ctx.water,
        ctx.slabCarbon, ctx.applySlabCarbon,
    };
}

} // namespace

TectonicsStepStatus stepTectonics(const TectonicsContext& ctx, double dtYears, LidHeat lidHeat, core::Workers* workers,
                                  TectonicsScratch* externalScratch, std::vector<MegathrustRupture>* outRuptures) {
    TectonicsStepStatus status{};
    profile::StepProfile* prof = profile::activeProfile();
    TectonicsScratch localScratch;
    TectonicsScratch& sc = externalScratch ? *externalScratch : localScratch;
    if (!sc.rheology) sc.rheology = rheology::makeRheologyWorkspace();
    if (!sc.subduction) sc.subduction = makeSubductionScratch();

    {
        profile::ScopedTimer timer(prof ? &prof->rheologyUs : nullptr);
        profile::ScopedStageTrace trace("tectonics.rheology", "tectonics.step");
        solvePlateRheology(ctx, dtYears, lidHeat, workers, sc);
    }
    status.rheologyForceError = ctx.tectonics.lastForceError;
    status.rheologyConverged = ctx.tectonics.lastSolveConverged && std::isfinite(ctx.tectonics.lastForceError);
    if (!status.rheologyConverged) { status.ok = false; status.nonFinite = !std::isfinite(ctx.tectonics.lastForceError); return status; }
    ctx.tectonics.nucleated = ctx.lithosphereM > 0.0;
    if (dtYears <= 0.0) return status;
    { profile::ScopedStageTrace trace("tectonics.remelt", "tectonics.step"); remeltOpenCrust({*ctx.grid, ctx.crust, ctx.lid, ctx.tectonics, ctx.lithosphereM, ctx.interiorBasalt, ctx.interiorFelsic, ctx.water}); }
    const SubductionContext subCtx = subductionViewFor(ctx);
    if (!ctx.tectonics.nucleated) {
        ctx.tectonics.slabPullMass.clear(); ctx.tectonics.slabThermalDeficitJ.clear();
        if (!ctx.tectonics.underthrust.empty()) {
            profile::ScopedTimer timer(prof ? &prof->subductionUs : nullptr);
            profile::ScopedStageTrace trace("tectonics.subduction", "tectonics.step");
            subductCrustInto(subCtx, dtYears, ctx.tectonics.arcSupply, workers, {}, sc.plate.openedCells,
                             {}, {}, nullptr, sc.subduction.get(), {}, true, {}, true, false, outRuptures);
        }
        return status;
    }

    // Couple subduction withdrawal and finite-volume crust transport in substeps keeping per-substep
    // outflow CFL <= 0.5 strictly (zero silent CFL cap; abort for transactional step-halving if exceeded).
    const grid::IcoGrid& grid = *ctx.grid;
    const auto& flow = sc.plate.flow;
    double maxOutflowFrac = 0.0;
    for (int i = 0; i < grid.cells; ++i) {
        double out = 0.0;
        const uint8_t deg = grid.degree[std::size_t(i)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int e = grid.cellEdges[std::size_t(i)][k];
            const double outward = grid.edges[std::size_t(e)].left == i ? flow.flux[std::size_t(e)] : -flow.flux[std::size_t(e)];
            if (!std::isfinite(outward)) { status.ok = false; status.cflExhausted = true; status.nonFinite = true; return status; }
            if (outward > 0.0) out += outward;
        }
        const double cellFrac = out * dtYears / grid.area[std::size_t(i)];
        if (!std::isfinite(cellFrac)) { status.ok = false; status.cflExhausted = true; status.nonFinite = true; return status; }
        maxOutflowFrac = std::max(maxOutflowFrac, cellFrac);
    }
    constexpr int MaxCrustSubsteps = 128;
    const double requiredSubsteps = std::ceil(maxOutflowFrac / 0.5);
    if (!std::isfinite(requiredSubsteps) || requiredSubsteps > double(MaxCrustSubsteps)) {
        status.ok = false; status.cflExhausted = true; status.maxOutflowCfl = maxOutflowFrac;
        return status;
    }
    const int substeps = std::max(1, int(requiredSubsteps));
    status.crustSubsteps = substeps;
    status.maxOutflowCfl = maxOutflowFrac / double(substeps);
    const double subDt = dtYears / double(substeps);
    sc.flux.resize(flow.flux.size());
    sc.stepEdgeSlip.assign(grid.edges.size(), 0.0);

    const int edgeCount = int(grid.edges.size());
    sc.edgeClosing.resize(std::size_t(edgeCount));
    const auto computeClosing = [&](int begin, int end) {
        for (int e = begin; e < end; ++e) {
            const auto& edge = grid.edges[std::size_t(e)];
            sc.edgeClosing[std::size_t(e)] = dot(ctx.lid.velocity[std::size_t(edge.left)] - ctx.lid.velocity[std::size_t(edge.right)], edge.normal);
        }
    };
    if (workers && edgeCount >= 8192) workers->parallelFor(edgeCount, computeClosing, 4096);
    else computeClosing(0, edgeCount);
    const double tp = ctx.mantlePotentialKelvin, ts = ctx.surfaceKelvin;
    const double deltaTLid = std::max(0.0, tp - 0.5 * (ts + std::min(petrology::PrimordialSolidusK, tp)));
    constexpr double StandardOceanBasaltM = 7000.0;
    const double thermalScale = petrology::MantleDensity * petrology::SilicateHeatCapacity * deltaTLid;
    const double subDrained = -core::exact::expm1(-subDt / DeepSlabResidenceYears);
    const std::size_t nCells = std::size_t(grid.cells);
    if (ctx.tectonics.slabBasalt.size() == nCells && ctx.tectonics.slabThermalDeficitJ.size() != nCells) {
        ctx.tectonics.slabThermalDeficitJ.assign(nCells, {});
        for (int i = 0; i < grid.cells; ++i) {
            const uint8_t deg = grid.degree[std::size_t(i)];
            const auto& slabs = ctx.tectonics.slabBasalt[std::size_t(i)];
            bool any = false;
            for (uint8_t k = 0; k < deg; ++k) any |= slabs[k] > 0.0;
            if (!any) continue;
            const double lidM = lithosphereDepthAt(ctx.lid, ctx.lithosphereM, std::size_t(i));
            if (!(lidM > 0.0) || !(thermalScale > 0.0)) continue;
            const double area = grid.area[std::size_t(i)];
            const double rawBasaltM = (!ctx.crust.basalt.empty() && area > 0.0) ? ctx.crust.basalt[std::size_t(i)] / area : 0.0;
            const double hb = std::max(StandardOceanBasaltM, rawBasaltM);
            const double perM3 = thermalScale * (lidM / hb);
            for (uint8_t k = 0; k < deg; ++k) {
                if (slabs[k] > 0.0) ctx.tectonics.slabThermalDeficitJ[std::size_t(i)][k] = perM3 * slabs[k];
            }
        }
    }
    struct SlabThermalScratch {
        std::vector<std::array<double, 6>> prevBasalt, pathPerM3;
        std::vector<double> cellPerM3;
    };
    static thread_local SlabThermalScratch tlsSlab;
    const bool trackSlabThermal = ctx.tectonics.slabBasalt.size() == nCells
        && ctx.tectonics.slabThermalDeficitJ.size() == nCells;
    if (trackSlabThermal) {
        tlsSlab.prevBasalt.resize(nCells); tlsSlab.pathPerM3.resize(nCells); tlsSlab.cellPerM3.resize(nCells);
    }

    const CrustTransportContext transportCtx{ctx.grid, ctx.crustTransport, ctx.crust, ctx.lid,
                                             ctx.tectonics, ctx.landformExchange, ctx.slabCarbon.reactiveSeafloorCaCellMol};
    for (int s = 0; s < substeps; ++s) {
        std::copy(flow.flux.begin(), flow.flux.end(), sc.flux.begin());
        if (trackSlabThermal) {
            std::copy(ctx.tectonics.slabBasalt.begin(), ctx.tectonics.slabBasalt.end(), tlsSlab.prevBasalt.begin());
            for (std::size_t i = 0; i < nCells; ++i) {
                tlsSlab.pathPerM3[i] = {};
                const double lidM = lithosphereDepthAt(ctx.lid, ctx.lithosphereM, i);
                const double area = grid.area[i];
                const double rawBasaltM = (!ctx.crust.basalt.empty() && area > 0.0) ? ctx.crust.basalt[i] / area : 0.0;
                const double hb = std::max(StandardOceanBasaltM, rawBasaltM);
                tlsSlab.cellPerM3[i] = (lidM > 0.0 && thermalScale > 0.0) ? thermalScale * (lidM / hb) : 0.0;
            }
            for (const auto& contact : ctx.tectonics.underthrust) {
                if (contact.path.pending.empty() || contact.donor < 0 || contact.donor >= grid.cells) continue;
                const auto& front = contact.path.pending.front().intake;
                if (!(front.thermalThicknessM > 0.0) || !(thermalScale > 0.0)) continue;
                const double pathBasaltM = (front.basaltBasePressurePa > front.basaltTopPressurePa)
                    ? (front.basaltBasePressurePa - front.basaltTopPressurePa) / (petrology::BasaltDensity * physics::Gravity) : 0.0;
                const double hb = std::max(StandardOceanBasaltM, pathBasaltM);
                const double perM3 = thermalScale * (front.thermalThicknessM / hb);
                const uint8_t deg = grid.degree[std::size_t(contact.donor)];
                for (uint8_t k = 0; k < deg; ++k) {
                    if (grid.cellEdges[std::size_t(contact.donor)][k] == contact.edge) {
                        tlsSlab.pathPerM3[std::size_t(contact.donor)][k] = perM3;
                        break;
                    }
                }
            }
        }
        {
            profile::ScopedTimer timer(prof ? &prof->subductionUs : nullptr);
            profile::ScopedStageTrace trace("tectonics.subduction", "tectonics.step", s);
            subductCrustInto(subCtx, subDt, sc.totalArc, workers, flow.compression, sc.plate.openedCells,
                             sc.flux, flow.localizedClosing, &sc.stepEdgeSlip, sc.subduction.get(),
                             s == 0 ? std::span<const ColumnLoad>(sc.plate.columnLoads) : std::span<const ColumnLoad>{},
                             s + 1 == substeps, sc.edgeClosing, s == 0, s > 0, outRuptures);
        }
        if (trackSlabThermal) {
            const double keep = 1.0 - subDrained;
            for (std::size_t i = 0; i < nCells; ++i) {
                const uint8_t deg = grid.degree[i];
                const auto& oldSlabs = tlsSlab.prevBasalt[i];
                const auto& newSlabs = ctx.tectonics.slabBasalt[i];
                auto& deficits = ctx.tectonics.slabThermalDeficitJ[i];
                const auto& pathRate = tlsSlab.pathPerM3[i];
                const double cellRate = tlsSlab.cellPerM3[i];
                for (uint8_t k = 0; k < deg; ++k) {
                    const double newVol = newSlabs[k];
                    if (!(newVol > 0.0)) { deficits[k] = 0.0; continue; }
                    const double deliveredVol = std::max(0.0, newVol - oldSlabs[k] * keep);
                    deficits[k] = deficits[k] * keep + deliveredVol * (pathRate[k] > 0.0 ? pathRate[k] : cellRate);
                }
            }
        }
        {
            profile::ScopedTimer timer(prof ? &prof->crustTransportUs : nullptr);
            bool moved = false;
            { profile::ScopedStageTrace trace("tectonics.moveCrust", "tectonics.step", s); moved = moveCrust(transportCtx, sc.flux, subDt, workers, false, false); }
            if (moved && !ctx.tectonics.fabric.faults.empty()) { profile::ScopedStageTrace trace("tectonics.advectFaults", "tectonics.step", s); advectFaults(transportCtx, subDt, workers, false); }
        }
    }

    // Restore true kinematic surface divergence from the undeducted plate flux.
    if (ctx.lid.divergence.size() == nCells && flow.flux.size() == grid.edges.size()) {
        const auto restoreDiv = [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                double net = 0.0;
                const uint8_t deg = grid.degree[std::size_t(i)];
                const auto& cEdges = grid.cellEdges[std::size_t(i)];
                for (uint8_t k = 0; k < deg; ++k) {
                    const int e = cEdges[k];
                    net += grid.edges[std::size_t(e)].left == i ? flow.flux[std::size_t(e)] : -flow.flux[std::size_t(e)];
                }
                ctx.lid.divergence[std::size_t(i)] = float(net / grid.area[std::size_t(i)]);
            }
        };
        if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, restoreDiv, 512);
        else restoreDiv(0, grid.cells);
    }
    recordStepMegathrustQuake(ctx.grid.get(), ctx.lid, ctx.lithosphereM, ctx.ageYears, ctx.magmaOceanClosed, sc.stepEdgeSlip, workers, outRuptures);
    { profile::ScopedStageTrace trace("tectonics.plasticSlip", "tectonics.step"); updateFaultPlasticSlip(ctx, dtYears, flow, sc.edgeClosing, workers); }
    ctx.tectonics.arcSupply.swap(sc.totalArc);
    {
        profile::ScopedTimer timer(prof ? &prof->crustExchangeUs : nullptr);
        profile::ScopedStageTrace trace("tectonics.exchangeCrust", "tectonics.step");
        exchangeCrust({grid, ctx.crust, ctx.lid, ctx.tectonics, ctx.ocean, ctx.elevation, ctx.freshwaterCellM3,
                       ctx.freshwaterLevel, ctx.freshwaterVolume, ctx.mantleTemp, ctx.ageYears, ctx.surfaceKelvin,
                       ctx.surfaceThermalResponse, ctx.mantlePotentialKelvin, ctx.surfacePressurePa,
                       ctx.boilingKelvin, ctx.lithosphereM, ctx.interiorBasalt, ctx.water}, dtYears, workers);
    }
    { profile::ScopedStageTrace trace("tectonics.structuralFabric", "tectonics.step"); updateStructuralFabric(ctx, dtYears, sc.stepEdgeSlip, workers); }
    return status;
}

} // namespace derivean::tectonics
