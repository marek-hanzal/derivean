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

void coolVolcanicBody(VolcanicMobile& body, VolcanicFlowRegion& region, VolcanicDepositRegion& deposits,
                      VolcanicFlowEdits& edits, uint32_t cell, double thickness, double waterDepth,
                      double substrateTop, double dt) {
    const auto floor = region.ground.at(cell);
    const auto stamp = volcanicDepositCell(deposits, cell);
    const auto& weather = region.weather;
    const double basalK = body.baseKelvin > 0.0 ? body.baseKelvin : body.kelvin;
    const petrology::MeltHeat old{body.surfaceKelvin > 0.0 ? body.surfaceKelvin : body.kelvin,
                       body.kelvin, basalK, body.exposureSeconds};
    const double shielding = stamp.contactSeconds > 0.0 ? std::max(0.0, substrateTop - stamp.contactBaseM) : 0.0;
    const petrology::MeltContact contact{.airKelvin = weather.airTemperatureK, .windMps = weather.windMps, .rainMps = weather.rainMps,
                              .groundKelvin = floor.groundTemperatureK, .waterDepthM = std::max(0.0, waterDepth),
                              .iceDepthM = std::max(0.0, floor.iceM - stamp.iceMeltM), .insulationM = shielding};
    const auto cooled = petrology::coolMelt(old, thickness, volcanicLavaSolidus(body.silicaMassFraction), contact, dt);
    body.kelvin = cooled.heat.coreKelvin;
    body.surfaceKelvin = cooled.heat.surfaceKelvin;
    body.baseKelvin = cooled.heat.baseKelvin;
    body.exposureSeconds = cooled.heat.exposureSeconds;
    if (cooled.iceMeltM > 0.0) {
        auto& changed = editVolcanicDepositCell(deposits, cell);
        changed.iceMeltM = float(std::min(floor.iceM, stamp.iceMeltM + cooled.iceMeltM));
        if (int(changed.iceMeltM / 0.015) != int(stamp.iceMeltM / 0.015)) edits.touch(cell);
    }
    if (cooled.groundHeatJm2 > 0.0 && waterDepth <= 0.05 && thickness > 0.015)
        heatVolcanicFloor(deposits, edits, cell, 0.5 * (basalK + body.baseKelvin), dt, substrateTop,
                          floor.groundTemperatureK, floor.substrate);
}

void coolVolcanicLava(VolcanicFlowRegion& region, VolcanicDepositRegion& deposits, double dt, VolcanicFlowEdits& edits,
                      const VolcanicExternalHeight& externalGround) {
    for (auto it = region.cooling.begin(); it != region.cooling.end();) {
        auto& [cell, body] = *it;
        const auto floor = region.ground.at(cell);
        const auto stamp = volcanicDepositCell(deposits, cell);
        const double external = externalGround ? externalGround(cell) : 0.0;
        const double wetDepth = floor.waterM - (floor.altitudeM + stamp.lavaM + stamp.pyroclastM + external - stamp.iceMeltM);
        const double thickness = body.volumeM3 / VolcanicCellArea;
        const double oldLava = std::max(0.0, double(stamp.lavaM) - thickness);
        coolVolcanicBody(body, region, deposits, edits, cell, thickness, wetDepth, oldLava + stamp.pyroclastM + external, dt);
        if (std::max({body.kelvin, body.surfaceKelvin, body.baseKelvin}) <= 720.0) it = region.cooling.erase(it);
        else ++it;
    }
}

} // namespace derivean::volcanism
