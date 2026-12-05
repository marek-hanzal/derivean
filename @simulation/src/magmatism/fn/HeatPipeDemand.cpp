#include "magmatism/fn/HeatPipesInternal.hpp"

#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "mantle/fn/Mantle.hpp"
#include "mantle/fn/MantleMelting.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "physics/constant/Water.hpp"
#include "rheology/fn/LidConductance.hpp"
#include "rheology/type/LidState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::magmatism {

MeltSupply collectAndScaleMeltDemand(const HeatPipesContext& ctx,
                                     std::span<const tectonics::ArcSupply> arc,
                                     double dtYears, double seconds, double planetArea,
                                     int cellsPerBlock, int blocks, core::Workers* workers,
                                     bool canExtract, HeatPipesWorkspace& ws) {
    const int cells = ctx.grid.cells;
    const auto forBlocks = [&](const auto& work) {
        const auto range = [&](int begin, int end) {
            for (int block = begin; block < end; ++block) {
                const int first = block * cellsPerBlock;
                work(block, first, std::min(first + cellsPerBlock, cells));
            }
        };
        if (workers && blocks > 1) workers->parallelFor(blocks, range);
        else range(0, blocks);
    };

    auto& arrival = ws.arrival;
    auto& demand = ws.demand;
    demand.assign(std::size_t(blocks), MeltSupply{});
    if (canExtract) {
        arrival.resize(std::size_t(cells));
        const double solidMantleMass = mantle::mantleSolidMassKgM2(ctx.mantlePotentialKelvin) * planetArea;
        const double mantleWaterFraction = solidMantleMass > 0.0
            ? std::clamp(ctx.water.trappedWater * physics::LiquidEquivalentDensity / solidMantleMass, 0.0, 0.05)
            : 0.0;
        const auto waterLookup = mantle::prepareMantleWaterLookup(mantleWaterFraction);
        const double basaltFraction = mantleBasaltFraction(ctx.initialBasalt, ctx.interiorBasalt, ctx.mantlePotentialKelvin);
        const MeltSupplyContext supplyCtx{
            ctx.grid, ctx.crust, ctx.lid, ctx.tectonics, ctx.mantle, ctx.mantleCellSamples,
            ctx.ocean, ctx.elevation, ctx.freshwaterCellM3, ctx.freshwaterLevel,
            ctx.surfaceKelvin, ctx.surfaceThermalResponse, ctx.mantlePotentialKelvin,
            ctx.surfacePressurePa, ctx.initialBasalt, ctx.interiorBasalt, ctx.water.trappedWater,
        };
        forBlocks([&](int block, int begin, int end) {
            auto& total = demand[block];
            for (int i = begin; i < end; ++i) {
                const auto supply = mantleMeltSupply(supplyCtx, i, arc.empty() ? tectonics::ArcSupply{} : arc[i],
                                                     dtYears, &waterLookup, basaltFraction);
                arrival[i] = supply;
                if (supply.magma.volume <= 0.0) {
                    arrival[i].carbonSourceVolume = 0.0;
                    arrival[i].waterSourceVolume = 0.0;
                }
                total.magma.volume += arrival[i].magma.volume;
                total.magma.enthalpy += arrival[i].magma.enthalpy;
                total.waterSourceVolume += arrival[i].waterSourceVolume;
                total.carbonSourceVolume += arrival[i].carbonSourceVolume;
                total.buoyantVolume += arrival[i].buoyantVolume;
                total.buoyantEnthalpy += arrival[i].buoyantEnthalpy;
                total.arcDissolvedWaterM3 += arrival[i].arcDissolvedWaterM3;
            }
        });
    } else {
        arrival.assign(std::size_t(cells), MeltSupply{});
    }
    MeltSupply requested;
    for (const auto& part : demand) {
        requested.magma.volume += part.magma.volume;
        requested.magma.enthalpy += part.magma.enthalpy;
        requested.waterSourceVolume += part.waterSourceVolume;
        requested.carbonSourceVolume += part.carbonSourceVolume;
        requested.buoyantVolume += part.buoyantVolume;
        requested.buoyantEnthalpy += part.buoyantEnthalpy;
        requested.arcDissolvedWaterM3 += part.arcDissolvedWaterM3;
    }
    if (requested.buoyantVolume > 0.0 && requested.buoyantEnthalpy > 0.0) {
        const double mantleFluxW = std::max(0.0, ctx.mantleHeatFlux);
        const double cmbFluxW = ctx.cmbHeatFlux > 0.0
            ? std::min(mantleFluxW, ctx.cmbHeatFlux)
            : mantleFluxW;
        const double mobileShare = rheology::mobileLidShare(
            ctx.magmaOceanClosed && ctx.tectonics.nucleated,
            ctx.lid.rmsLidSpeedMPerYear, ctx.lid.peakLidSpeedMPerYear);
        const double availablePlumeFluxW = std::lerp(mantleFluxW, cmbFluxW, mobileShare);
        const double requestedPlumeFluxW = requested.buoyantEnthalpy / (planetArea * seconds);
        const double maxPlumeFluxW = availablePlumeFluxW > 0.0
            ? availablePlumeFluxW * (requestedPlumeFluxW / (availablePlumeFluxW + requestedPlumeFluxW))
            : 0.0;
        if (requestedPlumeFluxW > maxPlumeFluxW) {
            const double plumeScale = maxPlumeFluxW > 0.0 ? maxPlumeFluxW / requestedPlumeFluxW : 0.0;
            const double cutRatio = 1.0 - plumeScale;
            requested = {};
            forBlocks([&](int block, int begin, int end) {
                auto& total = demand[block];
                total = {};
                for (int i = begin; i < end; ++i) {
                    auto& s = arrival[i];
                    if (s.buoyantVolume > 0.0) {
                        s.magma.volume = std::max(0.0, s.magma.volume - cutRatio * s.buoyantVolume);
                        s.magma.enthalpy = std::max(0.0, s.magma.enthalpy - cutRatio * s.buoyantEnthalpy);
                        s.waterSourceVolume = std::max(0.0, s.waterSourceVolume - cutRatio * s.buoyantWaterSource);
                        s.carbonSourceVolume = std::max(0.0, s.carbonSourceVolume - cutRatio * s.buoyantCarbonSource);
                        s.buoyantVolume *= plumeScale;
                        s.buoyantEnthalpy *= plumeScale;
                        s.buoyantWaterSource *= plumeScale;
                        s.buoyantCarbonSource *= plumeScale;
                    }
                    if (s.magma.volume <= 0.0) {
                        s.waterSourceVolume = 0.0;
                        s.carbonSourceVolume = 0.0;
                    }
                    total.magma.volume += s.magma.volume;
                    total.magma.enthalpy += s.magma.enthalpy;
                    total.waterSourceVolume += s.waterSourceVolume;
                    total.carbonSourceVolume += s.carbonSourceVolume;
                    total.buoyantVolume += s.buoyantVolume;
                    total.buoyantEnthalpy += s.buoyantEnthalpy;
                    total.arcDissolvedWaterM3 += s.arcDissolvedWaterM3;
                }
            });
            for (const auto& part : demand) {
                requested.magma.volume += part.magma.volume;
                requested.magma.enthalpy += part.magma.enthalpy;
                requested.waterSourceVolume += part.waterSourceVolume;
                requested.carbonSourceVolume += part.carbonSourceVolume;
                requested.buoyantVolume += part.buoyantVolume;
                requested.buoyantEnthalpy += part.buoyantEnthalpy;
                requested.arcDissolvedWaterM3 += part.arcDissolvedWaterM3;
            }
        }
    }
    return requested;
}

} // namespace derivean::magmatism
