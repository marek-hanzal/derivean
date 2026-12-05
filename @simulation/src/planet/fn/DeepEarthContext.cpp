#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/DeepEarthContext.hpp"

#include "carbon/fn/Carbon.hpp"
#include "chemistry/constant/MolarMass.hpp"
#include "geometry/constant/Sphere.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "planet/type/Planet.hpp"
#include "radiation/fn/WaterPhase.hpp"

#include <algorithm>
#include <numbers>

namespace derivean::planet {
namespace {

tectonics::SlabCarbonLedger planetSlabCarbonLedger(Planet& planet) {
    return {
        &planet.carbon.carbonateMol, &planet.carbon.slabMol, &planet.carbon.mantleMol,
        &planet.carbon.reactiveSeafloorCaMol, &planet.carbon.silicateCalciumMol,
        &planet.state.co2Bar, planet.state.oxygenBar, vaporWaterVolume(planet),
        &planet.state.surfacePressurePa, &planet.state.boilingKelvin,
        nullptr, &planet.carbon.reactiveSeafloorCaCellMol,
    };
}

std::span<const mantle::MantleInterpolation> mantleSamplesFor(const Planet& planet) {
    return planet.mantleCellSamples
        ? std::span<const mantle::MantleInterpolation>(*planet.mantleCellSamples)
        : std::span<const mantle::MantleInterpolation>{};
}

std::span<const grid::TriangleSample> mantleSurfaceSamplesFor(const Planet& planet) {
    return planet.mantleSurfaceSamples
        ? std::span<const grid::TriangleSample>(*planet.mantleSurfaceSamples)
        : std::span<const grid::TriangleSample>{};
}

} // namespace

tectonics::WaterLedgerView planetWaterLedger(Planet& planet) {
    return {
        planet.ocean.surfaceWater,
        planet.ledger.boundWater,
        planet.ledger.slabWater,
        planet.ledger.trappedWater,
        planet.ledger.dissolvedWater,
        planet.ledger.magmaticWater,
    };
}

tectonics::ColumnLoadView planetColumnLoadView(const Planet& planet) {
    return {
        *planet.grid, planet.crust, planet.lid, planet.ocean,
        planet.topography.elevation, planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel,
        planet.mantleTemp, planet.climate.surfaceKelvin, planet.state.surfaceThermalResponse,
        planet.state.mantlePotentialKelvin, planet.state.surfacePressurePa,
        planet.state.lithosphereM, planet.time,
    };
}

tectonics::ElasticThicknessInput planetElasticThicknessInput(const Planet& planet) {
    return {
        *planet.grid, planet.crust, planet.lid, planet.tectonics, planet.mantleTemp,
        planet.climate.surfaceKelvin, planet.state.surfaceThermalResponse,
        planet.state.mantlePotentialKelvin, planet.state.lithosphereM, planet.time,
    };
}

tectonics::RockBudgetInput planetRockBudgetInput(const Planet& planet) {
    return {
        planet.crust, planet.tectonics,
        planet.ledger.initialFelsic, planet.ledger.initialBasalt,
        planet.ledger.interiorFelsic, planet.ledger.interiorBasalt,
        planet.ledger.liveVolcanicFelsic, planet.ledger.liveVolcanicBasalt,
        planet.ledger.felsicFromBasalt,
    };
}

tectonics::LidStepView planetLidStepView(Planet& planet) {
    return {*planet.grid, planet.lid, planet.crust, planet.tectonics, planet.state.magmaOceanClosed};
}

tectonics::CrustTransportContext planetCrustTransportContext(Planet& planet) {
    return {planet.grid, planet.crustTransport, planet.crust, planet.lid,
            planet.tectonics, planet.hydrology.landformExchange,
            &planet.carbon.reactiveSeafloorCaCellMol};
}

tectonics::CrustWaterStepContext planetCrustWaterContext(Planet& planet) {
    return {
        *planet.grid, planet.crust, planet.lid, planet.tectonics, planet.ocean,
        planet.topography.elevation, planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel,
        planet.hydrology.freshwaterVolume, planet.mantleTemp, planet.climate.surfaceKelvin,
        planet.state.surfaceThermalResponse, planet.state.mantlePotentialKelvin,
        planet.state.surfacePressurePa, planet.state.boilingKelvin, planet.state.lithosphereM,
        planetWaterLedger(planet),
    };
}

tectonics::RemeltCrustContext planetRemeltCrustContext(Planet& planet) {
    return {
        *planet.grid, planet.crust, planet.lid, planet.tectonics, planet.state.lithosphereM,
        planet.ledger.interiorBasalt, planet.ledger.interiorFelsic, planetWaterLedger(planet),
    };
}

tectonics::CrustExchangeInput planetCrustExchangeInput(Planet& planet) {
    return {
        *planet.grid, planet.crust, planet.lid, planet.tectonics, planet.ocean,
        planet.topography.elevation, planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel,
        planet.hydrology.freshwaterVolume, planet.mantleTemp, planet.time,
        planet.climate.surfaceKelvin, planet.state.surfaceThermalResponse,
        planet.state.mantlePotentialKelvin, planet.state.surfacePressurePa, planet.state.boilingKelvin,
        planet.state.lithosphereM, planet.ledger.interiorBasalt, planetWaterLedger(planet),
    };
}

tectonics::CrustGeothermInput planetCrustGeothermInput(Planet& planet) {
    return {
        planet.grid.get(), planet.crust, planet.lid, planet.climate.temperature, planet.mantleTemp,
        planet.climate.surfaceKelvin, planet.state.mantlePotentialKelvin,
        planet.state.lithosphereM, planet.mantle.radiogenicHeat,
    };
}

tectonics::SubductionContext planetSubductionContext(Planet& planet) {
    return {
        planet.grid, planet.crust, planet.lid, planet.tectonics, planet.mantle, mantleSamplesFor(planet),
        planet.ocean, planet.topography.elevation, planet.hydrology.freshwaterCellM3,
        planet.hydrology.freshwaterLevel, planet.hydrology.freshwaterVolume, planet.mantleTemp,
        planet.time, planet.climate.surfaceKelvin, planet.state.surfaceThermalResponse,
        planet.state.mantlePotentialKelvin, planet.state.surfacePressurePa, planet.state.lithosphereM,
        planet.state.magmaOceanClosed, planet.ledger.interiorFelsic, planet.ledger.interiorBasalt,
        planetWaterLedger(planet), planetSlabCarbonLedger(planet), &carbon::applySubductionCarbon,
    };
}

tectonics::MantleFeedbackInput planetMantleFeedbackInput(const Planet& planet) {
    return {
        planet.grid.get(), planet.crust, planet.lid, planet.tectonics, planet.mantle,
        mantleSurfaceSamplesFor(planet), planet.time, planet.climate.surfaceKelvin,
        planet.state.mantlePotentialKelvin, planet.state.lithosphereM,
    };
}

tectonics::TectonicsContext planetTectonicsContext(Planet& planet) {
    return {
        planet.grid, planet.crustTransport, planet.crust, planet.lid, planet.tectonics,
        planet.mantle, mantleSamplesFor(planet), planet.ocean, planet.topography.elevation,
        planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel,
        planet.hydrology.freshwaterVolume, planet.hydrology.landformExchange, planet.mantleTemp,
        planet.time, planet.climate.surfaceKelvin, planet.state.surfaceThermalResponse,
        planet.state.mantlePotentialKelvin, planet.state.surfacePressurePa, planet.state.boilingKelvin,
        planet.state.lithosphereM, planet.state.magmaOceanClosed,
        planet.ledger.interiorFelsic, planet.ledger.interiorBasalt,
        planetWaterLedger(planet), planetSlabCarbonLedger(planet), &carbon::applySubductionCarbon,
    };
}

isostasy::SurfaceElevationContext planetElevationContext(Planet& planet) {
    return {
        *planet.grid, planet.topography, planet.crust, planet.lid, planet.tectonics,
        planet.mantle, mantleSamplesFor(planet), planet.ocean,
        planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel, planet.mantleTemp,
        planet.time, planet.climate.surfaceKelvin, planet.state.surfaceThermalResponse,
        planet.state.mantlePotentialKelvin, planet.state.surfacePressurePa, planet.state.lithosphereM,
        planet.ice.giaEffectiveLoadM,
    };
}

magmatism::MeltSupplyContext planetMeltSupplyContext(const Planet& planet) {
    return {
        *planet.grid, planet.crust, planet.lid, planet.tectonics, planet.mantle, mantleSamplesFor(planet),
        planet.ocean, planet.topography.elevation, planet.hydrology.freshwaterCellM3,
        planet.hydrology.freshwaterLevel, planet.climate.surfaceKelvin,
        planet.state.surfaceThermalResponse, planet.state.mantlePotentialKelvin,
        planet.state.surfacePressurePa, planet.ledger.initialBasalt, planet.ledger.interiorBasalt,
        planet.ledger.trappedWater,
    };
}

magmatism::HeatPipesContext planetHeatPipesContext(Planet& planet) {
    return {
        *planet.grid, planet.crust, planet.lid, planet.tectonics, planet.mantle, mantleSamplesFor(planet),
        planet.ocean, planet.topography.elevation, planet.hydrology.freshwaterCellM3,
        planet.hydrology.freshwaterLevel, planet.hydrology.freshwaterVolume, planet.mantleTemp,
        planet.volcanism.feed, planet.time, planet.climate.surfaceKelvin,
        planet.state.surfaceThermalResponse, planet.state.mantlePotentialKelvin,
        planet.state.surfacePressurePa, planet.state.boilingKelvin, planet.state.lithosphereM,
        planet.state.mantleHeatFlux, planet.state.cmbHeatFlux, planet.state.magmaOceanClosed,
        planet.ledger.initialBasalt, planet.ledger.interiorBasalt, planet.ledger.interiorFelsic,
        planet.ledger.felsicFromBasalt, planet.ledger.differentiated, planet.ledger.erupted,
        planetWaterLedger(planet), planet.carbon.mantleMol,
    };
}

void applyHeatPipeResult(Planet& planet, const magmatism::HeatPipeResult& result,
                         double* deferredOutgasMol) {
    if (!result.executed) return;
    constexpr double PlanetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    constexpr double CarbonMolPerBar = 1.0e5 * PlanetArea / (physics::Gravity * chemistry::CarbonDioxideMolarKg);
    if (result.carbon.mantleDrawnMol > 0.0 && planet.carbon.mantleMol > 0.0)
        planet.carbon.equilibratingMol *= std::max(0.0, 1.0 - result.carbon.mantleDrawnMol / planet.carbon.mantleMol);
    planet.carbon.mantleMol = std::max(0.0, planet.carbon.mantleMol - result.carbon.mantleDrawnMol + result.carbon.returnedToMantleMol);
    if (result.carbon.atmosphereAddedMol > 0.0) {
        if (deferredOutgasMol) {
            *deferredOutgasMol += result.carbon.atmosphereAddedMol;
        } else {
            planet.state.co2Bar += result.carbon.atmosphereAddedMol / CarbonMolPerBar;
            const auto boiling = radiation::surfaceBoilingPoint(
                {planet.state.co2Bar * 1.0e5, planet.state.oxygenBar * 1.0e5},
                vaporWaterVolume(planet) * (physics::LiquidEquivalentDensity / PlanetArea));
            planet.state.surfacePressurePa = boiling.surfacePressurePa;
            planet.state.boilingKelvin = boiling.boilingKelvin;
        }
    }
    planet.state.magmaExtractionFlux = result.magmaExtractionFlux;
    planet.state.heatPipeFlux = result.heatPipeFlux;
    planet.state.volcanicExtrusionKgM2s = result.volcanicExtrusionKgM2s;
    planet.state.ridgeMagmaKm3Yr = result.ridgeMagmaKm3Yr;
    planet.state.arcMagmaKm3Yr = result.arcMagmaKm3Yr;
    planet.state.plumeMagmaKm3Yr = result.plumeMagmaKm3Yr;
}

} // namespace derivean::planet
