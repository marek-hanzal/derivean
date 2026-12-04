#include "game/type/Game.hpp"
#include "planet/type/WorldSample.hpp"
#include "volcanism/fn/VolcanicAsh.hpp"

#include <cmath>
#include <numbers>

namespace derivean {
namespace {

const char* basementName(petrology::Basement b) {
    switch (b) {
        case petrology::Basement::Primordial: return "primordial";
        case petrology::Basement::Oceanic: return "oceanic";
        case petrology::Basement::Craton: return "craton";
        case petrology::Basement::Orogen: return "orogen";
        case petrology::Basement::Arc: return "arc";
    }
    return "oceanic";
}

} // namespace

Inspection inspect(Game& game, double x, double z) {
    const geometry::Vec3 u = geometry::normalized(game.anchor.up * game.anchor.radius + game.anchor.east * x + game.anchor.south * z);
    const planet::WorldSample s = planet::sampleSurface(game.nature.sphere, u);
    const geometry::Vec3 windLocal = geometry::ecefVectorToLocal(game.anchor, s.wind);
    const double radToDeg = 180.0 / std::numbers::pi;
    const double precipMmH = s.precipitation * 3.6e6;

    Inspection record;
    record.emplace_back("level", std::string("sphere"));
    record.emplace_back("latitude °", s.latitude * radToDeg);
    record.emplace_back("longitude °", s.longitude * radToDeg);
    record.emplace_back("ground", s.groundHeight);
    record.emplace_back("rock", s.rockHeight);
    record.emplace_back("water", s.waterDepth > 0 ? s.groundHeight + s.waterDepth : s.groundHeight - 1.0);
    record.emplace_back("seaLevel", s.seaLevel);
    record.emplace_back("bedrock", std::string(basementName(s.basement)));
    std::string surface(materialInfo(s.surface).name);
    if (material::voxelIsMolten(s.surface)) surface += " (molten)";
    record.emplace_back("surface", std::move(surface));
    record.emplace_back("geotherm °C/km", s.geotherm * 1000.0);
    record.emplace_back("digFloor m", s.digFloor);
    record.emplace_back("Tectonic speed cm/yr", geometry::length(s.plateVelocity) * 100.0);
    record.emplace_back("Tectonic regime", std::string(s.divergence > 5e-10 ? "ridge / rift" : s.divergence < -5e-10 ? "subduction / orogeny" : "plate interior"));
    record.emplace_back("Mantle anomaly K", s.mantleTemp);
    record.emplace_back("Magma fraction", s.magmaShare);
    if (s.primordialSilicaMassFraction > 0.0)
        record.emplace_back("Primordial melt silica wt%", s.primordialSilicaMassFraction * 100.0);
    record.emplace_back("Day length h", s.dayHours);
    record.emplace_back("Weather / Air temperature °C", s.temperature - 273.15);
    record.emplace_back("Weather / Pressure Pa", s.pressure);
    record.emplace_back("Weather / Relative humidity", s.humidity);
    record.emplace_back("Weather / Rain mm/h", precipMmH * (1.0 - s.snowShare));
    record.emplace_back("Weather / Snow mm/h", precipMmH * s.snowShare);
    record.emplace_back("Weather / Wind east m/s", windLocal.x);
    record.emplace_back("Weather / Wind south m/s", windLocal.z);
    record.emplace_back("Weather / Cloud cover", s.cloudCover);
    record.emplace_back("Weather / Dust kg/m³", s.dust);
    record.emplace_back("Ocean / Current speed m/s", geometry::length(s.oceanCurrent));
    record.emplace_back("Ocean / Sea surface temp °C", s.seaSurfaceTemp - 273.15);
    record.emplace_back("Ocean / Upwelling m/day", s.oceanUpwelling * 86400.0);
    record.emplace_back("Ocean / Salinity kg/m³", s.salinity);
    record.emplace_back("Ocean / Sea ice fraction", s.seaIce);
    record.emplace_back("Hydrology / Freshwater ice cover", s.freshwaterIce);
    record.emplace_back("Hydrology / Freshwater ice m", s.freshwaterIceThicknessM);
    record.emplace_back("Seismic / Active quakes", double(s.geoEvents.activeQuakes));
    record.emplace_back("Seismic / Nearest quake km", s.geoEvents.nearestQuakeKm);
    record.emplace_back("Seismic / Nearest quake Mw", s.geoEvents.nearestQuakeMw);
    record.emplace_back("Volcanic / Active eruptions", double(s.geoEvents.activeEruptions));
    record.emplace_back("Volcanic / Nearest eruption km", s.geoEvents.nearestEruptionKm);
    record.emplace_back("Volcanic / Nearest eruption VEI", s.geoEvents.nearestEruptionVei);
    record.emplace_back("Volcanic / Ash optical depth", s.volcanicAshOpticalDepth);
    record.emplace_back("Volcanic / Settled ash kg/m²", volcanism::volcanicAshFallAt(game.nature.sphere.air, u));
    const auto& deposit = s.volcanicDeposit;
    if (deposit.lavaM > 0.0 || deposit.pyroclastM > 0.0 || deposit.alterationDepthM > 0.0) {
        record.emplace_back("Volcanic / Solidified lava m", deposit.lavaM);
        record.emplace_back("Volcanic / Dense deposits m", deposit.pyroclastM);
        record.emplace_back("Volcanic / Altered substrate m", deposit.alterationDepthM);
        if (deposit.lavaSilicaMassFraction > 0.0)
            record.emplace_back("Volcanic / Deposit silica wt%", deposit.lavaSilicaMassFraction * 100.0);
    }
    record.emplace_back("Impacts / Preserved craters", double(s.impacts.preservedCraters));
    record.emplace_back("Impacts / Nearest crater km", s.impacts.nearestCraterKm);
    record.emplace_back("Impacts / Nearest crater diam km", s.impacts.nearestCraterDiamKm);
    record.emplace_back("Impacts / Nearest crater age Myr", s.impacts.nearestCraterAgeMyr);
    record.emplace_back("Impacts / Nearest crater angle deg", s.impacts.nearestCraterAngleDeg);
    record.emplace_back("Impacts / Nearest crater ellipticity", s.impacts.nearestCraterEllipticity);
    record.emplace_back("Impacts / Inside crater", s.impacts.insideCrater ? 1.0 : 0.0);
    record.emplace_back("Solar irradiance W/m²", s.solarIrradiance);
    record.emplace_back("Gravity m/s²", geometry::length(s.gravity));
    // Local 12.5 cm voxel, 1/16 SurfaceCover & quantized per-voxel temperature directly under player.
    const Position feet = game.physics.feet();
    Cell localCell = cellAt({feet[0], feet[1] - 0.05, feet[2]});
    if (known(game.world, chunkOf(localCell)) && materialAt(game.world, localCell) == Material::Air) {
        localCell = localCell - Cell{0, 1, 0};
    }
    if (known(game.world, chunkOf(localCell))) {
        const Material vm = materialAt(game.world, localCell);
        const SurfaceCover sc = coverAt(game.world.cover, localCell);
        const uint8_t tc = sc.steps ? sc.thermal : thermalAt(game.world.thermal, localCell);
        record.emplace_back("Local / Voxel", std::string(materialInfo(vm).name));
        if (sc.steps > 0) {
            std::string coverDesc(materialInfo(sc.material).name);
            if (sc.secondarySteps > 0 && sc.secondary != Material::Air) {
                coverDesc += " + ";
                coverDesc += materialInfo(sc.secondary).name;
                coverDesc += " (" + std::to_string(coverPrimarySteps(sc)) + "/16 + "
                           + std::to_string(int(sc.secondarySteps)) + "/16)";
            }
            record.emplace_back("Local / 1/16 Cover", std::move(coverDesc));
            record.emplace_back("Local / Cover sixteenths", double(sc.steps));
            record.emplace_back("Local / Cover mm", double(sc.steps) * CoverStepHeight * 1000.0);
            if (sc.moisture > 0) {
                record.emplace_back("Local / Pore Moisture %", double(coverMoistureFrac(sc)) * 100.0);
            }
        }
        if (tc > 0) {
            record.emplace_back("Local / Thermal K", decodeThermal(tc));
        }
    }
    return record;
}

} // namespace derivean
