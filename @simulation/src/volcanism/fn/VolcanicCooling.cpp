#include "volcanism/fn/VolcanicFlowStep.hpp"

#include "petrology/fn/MeltHeat.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::volcanism {

double volcanicLavaSolidus(double silicaMassFraction) {
    // Representative mobile-to-rigid transition (crystallization plus rheology); see FLOWGO.
    return std::lerp(1240.0, 1030.0, std::clamp((silicaMassFraction - 0.49) / 0.17, 0.0, 1.0));
}

void heatVolcanicFloor(VolcanicDepositRegion& deposits, VolcanicFlowEdits& edits, uint32_t cell,
                       double kelvin, double dt, double substrateTop, double ambientKelvin, material::Material substrate) {
    if (kelvin < 710.0) return;
    const auto previous = volcanicDepositCell(deposits, cell);
    auto warmed = previous;
    if (previous.heatingSeconds <= 0.0f) warmed.contactBaseM = float(substrateTop);
    const double shielding = std::max(0.0, substrateTop - warmed.contactBaseM);
    conductVolcanicContact(warmed, kelvin, dt, shielding, ambientKelvin, substrate);
    if (warmed.heatingSeconds == previous.heatingSeconds) return;
    editVolcanicDepositCell(deposits, cell) = warmed;
    const auto responseBand = [](const VolcanicDepositCell& thermal) {
        // Avoid re-streaming unchanged collision/meshes for each new second of contact.
        // The band is finer than a voxel and tracks the diffusive length and entry temperature.
        if (thermal.contactSeconds < 600.0f || thermal.peakContactK < 710.0f) return 0;
        const auto& mat = material::definitionOf(thermal.substrateMaterial == material::Material::Air ? material::Material::Soil : thermal.substrateMaterial);
        const double diff = std::max(1.0e-8, double(mat.thermalConductivity) / (double(mat.heatCapacity) * double(mat.density)));
        const int span = int(4.0 * std::sqrt(diff * thermal.contactSeconds) / 0.015);
        const int regime = (thermal.peakContactK > 925.0f && thermal.contactSeconds >= 21'600.0f ? 1 : 0)
                         + (thermal.peakContactK > 975.0f && thermal.contactSeconds >= 21'600.0f ? 1 : 0)
                         + (thermal.peakContactK > 1000.0f && thermal.contactSeconds >= 86'400.0f ? 1 : 0);
        return 1 + 4 * span + regime;
    };
    if (responseBand(warmed) != responseBand(previous)) edits.touch(cell);
}

VolcanicCoolingOutput coolVolcanicBody(VolcanicMobile& body, VolcanicFlowRegion& region, VolcanicDepositRegion& deposits,
                                       VolcanicFlowEdits& edits, uint32_t cell, double thickness, double waterDepth,
                                       double substrateTop, double dt) {
    VolcanicCoolingOutput out;
    const auto floorIt = region.ground.find(cell);
    if (floorIt == region.ground.end() || !(thickness > 0.0) || !(dt > 0.0) || !(body.kelvin > 0.0)) return out;
    const auto floor = floorIt->second;
    const auto stamp = volcanicDepositCell(deposits, cell);
    const auto& weather = region.weather;
    const double solidus = volcanicLavaSolidus(body.silicaMassFraction);
    const double oldTopK = body.surfaceKelvin > 0.0 ? body.surfaceKelvin : body.kelvin;
    const double oldBotK = body.baseKelvin > 0.0 ? body.baseKelvin : body.kelvin;
    const petrology::MeltHeat old{oldTopK, body.kelvin, oldBotK, body.exposureSeconds};
    constexpr double DenseRock = 2600.0;
    constexpr double IceDensity = 917.0;
    constexpr double LiquidWaterDensity = 1000.0;
    constexpr double MeltingHeatOfIce = 333'550.0;
    constexpr double StefanBoltzmann = 5.670374419e-8;
    const double skin = petrology::meltSkinDepth(thickness);
    const double interior = thickness - 2.0 * skin;
    const double skinMass = skin * DenseRock;
    const double coreMass = interior * DenseRock;
    const double hBeforeJm2 = skinMass * (petrology::meltEnthalpy(oldTopK, solidus) + petrology::meltEnthalpy(oldBotK, solidus))
                            + coreMass * petrology::meltEnthalpy(body.kelvin, solidus);
    const double shielding = stamp.contactSeconds > 0.0 ? std::max(0.0, substrateTop - stamp.contactBaseM) : 0.0;
    const petrology::MeltContact contact{.airKelvin = weather.airTemperatureK, .windMps = weather.windMps, .rainMps = weather.rainMps,
                              .groundKelvin = floor.groundTemperatureK, .waterDepthM = std::max(0.0, waterDepth),
                              .iceDepthM = std::max(0.0, floor.iceM - stamp.iceMeltM), .insulationM = shielding};
    const auto cooled = petrology::coolMelt(old, thickness, solidus, contact, dt);
    body.kelvin = cooled.heat.coreKelvin;
    body.surfaceKelvin = cooled.heat.surfaceKelvin;
    body.baseKelvin = cooled.heat.baseKelvin;
    body.exposureSeconds = cooled.heat.exposureSeconds;
    const double hAfterJm2 = skinMass * (petrology::meltEnthalpy(body.surfaceKelvin, solidus)
                                       + petrology::meltEnthalpy(body.baseKelvin, solidus))
                           + coreMass * petrology::meltEnthalpy(body.kelvin, solidus);
    const double totalHeatJm2 = std::max(0.0, hBeforeJm2 - hAfterJm2);
    const double areaM2 = body.volumeM3 > 0.0 ? std::min(VolcanicCellArea, body.volumeM3 / thickness) : 0.0;
    const double iceJPerM = IceDensity * (MeltingHeatOfIce + 2100.0 * std::max(0.0, 273.15 - floor.groundTemperatureK));
    double actualIceMeltM = 0.0;
    if (cooled.iceMeltM > 0.0) {
        auto& changed = editVolcanicDepositCell(deposits, cell);
        const double nextMelt = std::min(floor.iceM, double(stamp.iceMeltM) + cooled.iceMeltM);
        actualIceMeltM = std::max(0.0, nextMelt - double(stamp.iceMeltM));
        changed.iceMeltM = float(nextMelt);
        if (int(changed.iceMeltM / 0.015) != int(stamp.iceMeltM / 0.015)) edits.touch(cell);
    }
    if (cooled.groundHeatJm2 > 0.0 && waterDepth <= 0.05 && thickness > 0.015)
        heatVolcanicFloor(deposits, edits, cell, 0.5 * (oldBotK + body.baseKelvin), dt, substrateTop,
                          floor.groundTemperatureK, floor.substrate);
    const double iceHeatJm2 = std::min(totalHeatJm2, cooled.iceMeltM * iceJPerM);
    const double groundHeatJm2 = std::min(std::max(0.0, totalHeatJm2 - iceHeatJm2), std::max(0.0, cooled.groundHeatJm2));
    const double remJm2 = std::max(0.0, totalHeatJm2 - iceHeatJm2 - groundHeatJm2);
    const double wet = std::clamp(std::max(0.0, waterDepth) / std::max(0.08, thickness), 0.0, 1.0);
    double waterHeatJm2 = 0.0;
    if (wet >= 1.0) {
        waterHeatJm2 = remJm2;
    } else if (wet > 0.0 && remJm2 > 0.0) {
        const double airK = std::max(180.0, weather.airTemperatureK);
        const double waterK = std::clamp(floor.groundTemperatureK, 273.15, 330.0);
        const double topMidK = 0.5 * (oldTopK + body.surfaceKelvin);
        const double botMidK = 0.5 * (oldBotK + body.baseKelvin);
        const double hRad = 0.98 * StefanBoltzmann * (topMidK + airK) * (topMidK * topMidK + airK * airK);
        const double hConv = 5.0 + 13.0 * std::sqrt(std::max(0.0, weather.windMps));
        const double rainKgM2S = std::max(0.0, weather.rainMps) * 1000.0;
        const double boil = std::clamp((topMidK - 373.15) / 120.0, 0.0, 1.0);
        const double hRain = topMidK > airK
            ? rainKgM2S * (4184.0 * std::max(0.0, std::min(topMidK, 373.15) - airK) + boil * 2.26e6) / std::max(topMidK - airK, 1.0)
            : 0.0;
        const double qAir = (hRad + hConv + hRain) * (1.0 - wet) * std::max(0.0, topMidK - airK);
        const double qWater = 380.0 * wet * (std::max(0.0, topMidK - waterK)
                            + (cooled.iceMeltM <= 0.0 ? std::max(0.0, botMidK - waterK) : 0.0));
        const double qSum = qAir + qWater;
        waterHeatJm2 = qSum > 0.0 ? remJm2 * (qWater / qSum) : 0.0;
    }
    const double airHeatJm2 = std::max(0.0, remJm2 - waterHeatJm2);
    out.lavaHeatLostJ = totalHeatJm2 * areaM2;
    out.groundHeatJ = groundHeatJm2 * areaM2;
    out.iceHeatJ = iceHeatJm2 * areaM2;
    out.waterHeatJ = waterHeatJm2 * areaM2;
    out.airHeatJ = airHeatJm2 * areaM2;
    out.meltWaterM3 = actualIceMeltM * areaM2 * (IceDensity / LiquidWaterDensity);
    if (out.waterHeatJ > 0.0 && waterDepth > 0.0) {
        const double waterK = std::clamp(floor.groundTemperatureK, 273.15, 330.0);
        const double topMidK = 0.5 * (oldTopK + body.surfaceKelvin);
        const double botMidK = 0.5 * (oldBotK + body.baseKelvin);
        const double boilShare = std::clamp((std::max(topMidK, botMidK) - 373.15) / 120.0, 0.0, 1.0);
        const double hVapSpecific = 4184.0 * std::max(0.0, 373.15 - waterK) + 2.26e6;
        const double availWaterKg = waterDepth * areaM2 * LiquidWaterDensity;
        out.steamMassKg = std::min(availWaterKg, (out.waterHeatJ * boilShare) / hVapSpecific);
    }
    return out;
}

VolcanicCoolingOutput coolVolcanicLava(VolcanicFlowRegion& region, VolcanicDepositRegion& deposits, double dt,
                                       VolcanicFlowEdits& edits, const VolcanicExternalHeight& externalGround,
                                       const VolcanicGroundSampler& sampleGround) {
    VolcanicCoolingOutput total;
    for (auto it = region.cooling.begin(); it != region.cooling.end();) {
        auto& [cell, body] = *it;
        if (!region.ground.contains(cell)) {
            if (!sampleGround) { ++it; continue; }
            volcanicFlowGroundAt(region, cell, sampleGround);
        }
        const auto floor = region.ground.at(cell);
        const auto stamp = volcanicDepositCell(deposits, cell);
        const double external = externalGround ? externalGround(cell) : 0.0;
        const double wetDepth = floor.waterM - (floor.altitudeM + stamp.lavaM + stamp.pyroclastM + external - stamp.iceMeltM);
        const double thickness = body.volumeM3 / VolcanicCellArea;
        const double oldLava = std::max(0.0, double(stamp.lavaM) - thickness);
        total += coolVolcanicBody(body, region, deposits, edits, cell, thickness, wetDepth,
                                  oldLava + stamp.pyroclastM + external, dt);
        if (std::max({body.kelvin, body.surfaceKelvin, body.baseKelvin}) <= 720.0) it = region.cooling.erase(it);
        else ++it;
    }
    return total;
}

} // namespace derivean::volcanism
