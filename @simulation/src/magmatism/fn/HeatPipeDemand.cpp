#include "magmatism/fn/HeatPipesInternal.hpp"

#include "core/service/Workers.hpp"
#include "mantle/fn/Mantle.hpp"
#include "mantle/fn/MantleMelting.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "physics/constant/Water.hpp"
#include "planet/type/Planet.hpp"
#include "rheology/fn/LidConductance.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::magmatism {

MeltSupply collectAndScaleMeltDemand(const planet::Planet& planet,
                                     std::span<const tectonics::ArcSupply> arc,
                                     double dtYears, double seconds, double planetArea,
                                     int cellsPerBlock, int blocks, core::Workers* workers,
                                     bool canExtract, HeatPipesWorkspace& ws) {
    const int cells = planet.grid->cells;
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
    arrival.assign(std::size_t(cells), MeltSupply{});
    demand.assign(std::size_t(blocks), MeltSupply{});
    if (canExtract) {
        const double solidMantleMass = mantle::mantleSolidMassKgM2(planet.state.mantlePotentialKelvin) * planetArea;
        const double mantleWaterFraction = solidMantleMass > 0.0
            ? std::clamp(planet.ledger.trappedWater * physics::LiquidEquivalentDensity / solidMantleMass, 0.0, 0.05)
            : 0.0;
        const auto waterLookup = mantle::prepareMantleWaterLookup(mantleWaterFraction);
        const double basaltFraction = mantleBasaltFraction(planet);
        forBlocks([&](int block, int begin, int end) {
            auto& total = demand[block];
            for (int i = begin; i < end; ++i) {
                const auto supply = mantleMeltSupply(planet, i, arc.empty() ? tectonics::ArcSupply{} : arc[i],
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
            }
        });
    }
    MeltSupply requested;
    for (const auto& part : demand) {
        requested.magma.volume += part.magma.volume;
        requested.magma.enthalpy += part.magma.enthalpy;
        requested.waterSourceVolume += part.waterSourceVolume;
        requested.carbonSourceVolume += part.carbonSourceVolume;
        requested.buoyantVolume += part.buoyantVolume;
        requested.buoyantEnthalpy += part.buoyantEnthalpy;
    }
    if (requested.buoyantVolume > 0.0 && requested.buoyantEnthalpy > 0.0) {
        const double mantleFluxW = std::max(0.0, planet.state.mantleHeatFlux);
        const double cmbFluxW = planet.state.cmbHeatFlux > 0.0
            ? std::min(mantleFluxW, planet.state.cmbHeatFlux)
            : mantleFluxW;
        const double mobileShare = rheology::mobileLidShare(
            planet.state.magmaOceanClosed && planet.grid && planet.tectonics.nucleated,
            planet.lid.rmsLidSpeedMPerYear, planet.lid.peakLidSpeedMPerYear);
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
                }
            });
            for (const auto& part : demand) {
                requested.magma.volume += part.magma.volume;
                requested.magma.enthalpy += part.magma.enthalpy;
                requested.waterSourceVolume += part.waterSourceVolume;
                requested.carbonSourceVolume += part.carbonSourceVolume;
                requested.buoyantVolume += part.buoyantVolume;
                requested.buoyantEnthalpy += part.buoyantEnthalpy;
            }
        }
    }
    return requested;
}

} // namespace derivean::magmatism
