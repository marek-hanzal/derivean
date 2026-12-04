#include "tectonics/fn/Tectonics.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "mantle/fn/Mantle.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/type/OceanState.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/MagmaComposition.hpp"
#include "physics/constant/Water.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/Subduction.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>

namespace derivean::tectonics {
namespace {

// Exact Byerlee (1978) + Brace & Kohlstedt (1980) hydrostatic pore-pressure effective friction:
// mu_eff = ByerleeHighFriction * (1 - lambda_hyd * rho_w / rho_m), where lambda_hyd in [0, 1]
// is actual submarine or hydrothermally altered-crust saturation.
double effectiveColumnFriction(const TectonicsContext& ctx, std::size_t cell,
                               bool planetHasOcean, bool hasElevation, bool hasAltered) {
    constexpr double SaturatedHydratedWaterM = petrology::CrustHydrationDepthM * petrology::BasaltDensity
        * petrology::HydratedBasaltWaterFraction / physics::LiquidEquivalentDensity;
    constexpr double HydrostaticPoreRatio = physics::SeawaterDensity / petrology::MantleDensity;
    const double marineSat = (planetHasOcean && hasElevation
                              && ocean::marineLevelAt(ctx.ocean, ctx.elevation, cell) != ocean::DryWaterLevel)
        ? 1.0 : 0.0;
    const double hydratedM = hasAltered
        ? (ctx.crust.alteredCrust[cell].shallowWater + ctx.crust.alteredCrust[cell].buriedWater) / ctx.grid->area[cell]
        : 0.0;
    const double alteredSat = std::clamp(hydratedM / SaturatedHydratedWaterM, 0.0, 1.0);
    const double saturation = std::max(marineSat, alteredSat);
    return petrology::ByerleeHighFriction * (1.0 - saturation * HydrostaticPoreRatio);
}

} // namespace

void solvePlateRheology(const TectonicsContext& ctx, double dtYears, LidHeat lidHeat,
                        core::Workers* workers, TectonicsScratch& sc) {
    if (!sc.rheology) sc.rheology = rheology::makeRheologyWorkspace();
    const grid::IcoGrid& grid = *ctx.grid;
    const int n = grid.cells;
    const std::size_t nSize = std::size_t(n);

    const bool hasUnderthrust = !ctx.tectonics.underthrust.empty();
    const bool hasDeepPull = !ctx.tectonics.slabPullMass.empty();
    const bool hasPull = hasDeepPull || hasUnderthrust;
    if (hasPull) {
        sc.slabPull.assign(nSize, geometry::Vec3{});
        sc.passiveDragScale.assign(nSize, 0.0);
        sc.triCompliance.assign(grid.triangles.size(), 1.0);
        sc.donorStressGuide.assign(nSize, 0.0);
        sc.plate.openedCells.assign(nSize, 0);
    } else {
        sc.slabPull.clear();
        sc.passiveDragScale.clear();
        sc.triCompliance.clear();
        sc.donorStressGuide.clear();
        sc.plate.openedCells.clear();
    }
    sc.plate.columnLoads.resize(nSize);
    sc.mechanics.resize(nSize);
    sc.cachedLid.resize(nSize);
    sc.basalTarget.resize(nSize);
    sc.localMantleK.resize(nSize);

    const double seconds = dtYears * astronomy::JulianYear;
    double lidEnergy = 0.0;
    if (lidHeat.meanEnergy != 0.0 && lidHeat.boundaryM > 0.0) {
        double conductance = 0.0, area = 0.0;
        for (int i = 0; i < n; ++i) {
            conductance += grid.area[std::size_t(i)] / std::max(lidHeat.boundaryM, lithosphereDepthAt(ctx.lid, ctx.lithosphereM, std::size_t(i)));
            area += grid.area[std::size_t(i)];
        }
        lidEnergy = lidHeat.meanEnergy * area / conductance;
        if (ctx.magmaOceanClosed && lidEnergy > 0.0) {
            // Keep basal mantle heating consistent with the PrimordialSolidusK-capped conductive
            // plate base in LidCooling.cpp so Tp > 1500 K cannot falsely thin solid plates.
            const double lidSpan = std::max(0.0, petrology::PrimordialSolidusK - ctx.surfaceKelvin);
            const double mantleSpan = std::max(1.0, ctx.mantlePotentialKelvin - ctx.surfaceKelvin);
            lidEnergy *= std::min(1.0, lidSpan / mantleSpan);
        }
    }

    const LidStepView lidView{grid, ctx.lid, ctx.crust, ctx.tectonics, ctx.magmaOceanClosed};
    const ColumnLoadView loadView{grid, ctx.crust, ctx.lid, ctx.ocean, ctx.elevation, ctx.freshwaterCellM3,
                                  ctx.freshwaterLevel, ctx.mantleTemp, ctx.surfaceKelvin,
                                  ctx.surfaceThermalResponse, ctx.mantlePotentialKelvin,
                                  ctx.surfacePressurePa, ctx.lithosphereM, ctx.ageYears};
    const bool planetHasOcean = ctx.ocean.surfaceWater > 0.0;
    const bool hasAltered = !ctx.crust.alteredCrust.empty();
    const bool hasElevation = !ctx.elevation.empty();
    const mantle::MantleSampleCache mantleCache = mantle::prepareMantleSampleCache(ctx.mantle);

    const auto prepareCells = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const std::size_t idx = std::size_t(i);
            const mantle::MantleSample mantle = mantle::sampleMantleAt(ctx.mantle, grid.centre[idx],
                                                                       ctx.mantleCellSamples[idx], mantleCache);
            const double localSurface = ctx.surfaceKelvin + ctx.surfaceThermalResponse * mantle.temp;
            const double ambientK = ctx.mantlePotentialKelvin + mantle.temp;
            const double melt = petrology::primordialMeltFraction(localSurface);
            const double priorThickness = lithosphereDepthAt(ctx.lid, ctx.lithosphereM, idx);
            const double energy = lidEnergy != 0.0 ? lidEnergy / std::max(lidHeat.boundaryM, priorThickness) : 0.0;
            stepLid(lidView, idx, localSurface, energy, seconds, ambientK, mantle.temp);
            ctx.mantleTemp[idx] = float(mantle.temp);
            ctx.crust.magmaShare[idx] = float(melt);
            if (melt > 0.35) ctx.crust.meltTime[idx] = float(ctx.ageYears);

            const double thickness = lithosphereDepthAt(ctx.lid, ctx.lithosphereM, idx);
            sc.cachedLid[idx] = thickness;
            sc.basalTarget[idx] = mantle.velocity;
            sc.localMantleK[idx] = ambientK;
            if (!sc.slabPull.empty() && (priorThickness <= 0.0 || thickness <= 0.0)) {
                if (hasDeepPull) ctx.tectonics.slabPullMass[idx] = {};
                sc.plate.openedCells[idx] = 1;
            }
            ColumnLoad load{};
            if (thickness <= 0.0) {
                ctx.lid.velocity[idx] = {};
                ctx.lid.divergence[idx] = ctx.lid.shearRate[idx] = ctx.lid.strainRate[idx] = 0.0f;
                ctx.lid.viscosity[idx] = 0.0f;
                sc.plate.columnLoads[idx] = {};
            } else {
                load = columnLoadAt(loadView, idx);
                sc.plate.columnLoads[idx] = load;
            }
            sc.mechanics[idx] = {
                .surfaceKelvin = localSurface,
                .localMantleK = ambientK,
                .lidM = thickness,
                .priorLidM = priorThickness,
                .potential = load.potential,
                .restoringPotential = load.restoringPotential,
                .felsicM = ctx.crust.felsic[idx] / grid.area[idx],
                .cratonShare = cratonShareAt(ctx.crust, idx),
                .effectiveFriction = effectiveColumnFriction(ctx, idx, planetHasOcean, hasElevation, hasAltered),
                .magmaShare = double(ctx.crust.magmaShare[idx]),
                .basalTarget = mantle.velocity,
            };
        }
    };
    if (workers && n >= 2048) workers->parallelFor(n, prepareCells, 512);
    else prepareCells(0, n);

    if (hasPull) {
        const SlabForcingContext slabCtx{grid, ctx.crust, ctx.lid, ctx.tectonics, ctx.mantleTemp,
                                         ctx.ageYears, ctx.surfaceKelvin, ctx.surfaceThermalResponse,
                                         ctx.mantlePotentialKelvin, ctx.lithosphereM};
        const SlabForcingView view{sc.cachedLid, sc.basalTarget, sc.localMantleK,
                                   sc.plate.columnLoads, sc.plate.openedCells};
        SlabForcingResult out{sc.slabPull, sc.passiveDragScale, sc.triCompliance, sc.donorStressGuide};
        computeSlabForcing(slabCtx, view, out, workers);
    }

    const bool hasFabric = ctx.tectonics.fabric.cells.size() == nSize;
    if (hasFabric) {
        sc.fabricAxis.resize(nSize);
        sc.fabricAnisotropy.resize(nSize);
    } else {
        sc.fabricAxis.clear();
        sc.fabricAnisotropy.clear();
    }
    const rheology::RheologyContext rCtx{
        .grid = grid,
        .lid = ctx.lid,
        .lidGeometry = ctx.tectonics.lidGeometry,
        .columns = sc.mechanics,
        .damage = ctx.tectonics.damage,
        .faultPlasticSlipM = ctx.tectonics.faultPlasticSlipM,
        .slabPull = sc.slabPull,
        .passiveDragScale = sc.passiveDragScale,
        .triCompliance = sc.triCompliance,
        .donorStressGuide = sc.donorStressGuide,
        .mantlePotentialKelvin = ctx.mantlePotentialKelvin,
        .surfaceKelvin = ctx.surfaceKelvin,
        .lithosphereM = ctx.lithosphereM,
        .lastForceError = ctx.tectonics.lastForceError,
        .lastSolveConverged = ctx.tectonics.lastSolveConverged,
        .fabricAxis = sc.fabricAxis,
        .fabricAnisotropy = sc.fabricAnisotropy,
    };
    if (hasFabric) {
        for (std::size_t idx = 0; idx < nSize; ++idx) {
            sc.fabricAxis[idx] = ctx.tectonics.fabric.cells[idx].principalAxis;
            sc.fabricAnisotropy[idx] = ctx.tectonics.fabric.cells[idx].anisotropy;
        }
    }
    rheology::solveRheology(rCtx, dtYears, workers, sc.plate.flow, sc.rheology.get());
}

PlateFlow solvePlateRheology(const TectonicsContext& ctx, double dtYears, LidHeat lidHeat,
                             core::Workers* workers) {
    TectonicsScratch scratch;
    solvePlateRheology(ctx, dtYears, lidHeat, workers, scratch);
    return std::move(scratch.plate);
}

} // namespace derivean::tectonics
