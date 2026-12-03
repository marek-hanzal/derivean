#include "volcanism/fn/VolcanicDeposit.hpp"

#include "core/fn/Exact.hpp"
#include "volcanism/fn/VolcanicFlow.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::volcanism {
namespace {

constexpr int PageSide = 8;
constexpr int PagesAcross = (VolcanicFlowSide + PageSide - 1) / PageSide;

std::array<uint32_t, 2> pageLocation(uint32_t cell) {
    const int x = int(cell % VolcanicFlowSide), z = int(cell / VolcanicFlowSide);
    return {uint32_t(z / PageSide * PagesAcross + x / PageSide), uint32_t(z % PageSide * PageSide + x % PageSide)};
}

struct Alteration {
    material::Material result{material::Material::Air};
    double thresholdK{}, minimumSeconds{};
};

Alteration alteration(material::Material substrate) {
    switch (substrate) {
    case material::Material::Soil:
    case material::Material::Clay:
    case material::Material::Silt:
        return {material::Material::BakedEarth, 710.0, 600.0};
    case material::Material::Mudstone:
    case material::Material::Shale:
        return {material::Material::Hornfels, 925.0, 6.0 * 3600.0};
    case material::Material::Tuff:
    case material::Material::LapilliTuff:
        return {material::Material::Hornfels, 975.0, 6.0 * 3600.0};
    case material::Material::Ignimbrite:
        return {material::Material::Hornfels, 1000.0, 24.0 * 3600.0};
    default:
        return {};
    }
}

} // namespace

geometry::Vec3 volcanicFlowDirection(const geometry::TangentAnchor& anchor, uint32_t cell) {
    const auto [x, z] = volcanicFlowCoordinates(cell);
    return normalized(anchor.up * anchor.radius + anchor.east * (x * VolcanicFlowCellM) + anchor.south * (z * VolcanicFlowCellM));
}

const VolcanicDepositCell& volcanicDepositCell(const VolcanicDepositRegion& region, uint32_t cell) {
    static constexpr VolcanicDepositCell empty;
    const auto [key, index] = pageLocation(cell);
    const auto page = region.pages.find(key);
    return page == region.pages.end() ? empty : page->second->cells[index];
}

VolcanicDepositCell& editVolcanicDepositCell(VolcanicDepositRegion& region, uint32_t cell) {
    const auto [key, index] = pageLocation(cell);
    auto& page = region.pages[key];
    if (!page) page = std::make_shared<VolcanicDepositPage>();
    else if (page.use_count() > 1) page = std::make_shared<VolcanicDepositPage>(*page);
    return page->cells[index];
}

void conductVolcanicContact(VolcanicDepositCell& cell, double kelvin, double seconds,
                            double insulation, double ambientKelvin, material::Material substrate) {
    // Carslaw & Jaeger (1959, credits/planet.md) / Tsang et al. (2019, credits/volcanism.md): two semi-infinite
    // media in contact reach interface temperature weighted by thermal effusivity e = sqrt(k rho c_p).
    // Raw heating exposure `heatingSeconds` advances thermal diffusion length across insulated ticks
    // (avoiding any discrete Zeno trap when insulation >= 0.15 m).
    if (!(seconds > 0.0)) return;
    const double tAmb = std::clamp(ambientKelvin, 100.0, 600.0);
    const material::Material sub = substrate == material::Material::Air ? material::Material::Soil : substrate;
    const auto& lavaMat = material::definitionOf(material::Material::Basalt);
    const auto& subMat = material::definitionOf(sub);
    const double effLava = std::sqrt(std::max(1.0, double(lavaMat.thermalConductivity) * lavaMat.density * lavaMat.heatCapacity));
    const double effSub = std::sqrt(std::max(1.0, double(subMat.thermalConductivity) * subMat.density * subMat.heatCapacity));
    const double effWeight = effLava / (effLava + effSub);
    const double contact = tAmb + std::max(0.0, kelvin - tAmb) * effWeight;
    if (contact <= 600.0) return;
    cell.ambientKelvin = float(tAmb);
    cell.substrateMaterial = sub;
    cell.heatingSeconds += float(seconds);
    const double diffusivity = std::max(1.0e-8,
        double(subMat.thermalConductivity) / (double(subMat.heatCapacity) * double(subMat.density)));
    const double diffusionLength = std::sqrt(diffusivity * double(cell.heatingSeconds));
    const double shielding = insulation > 0.0
        ? core::exact::erfc(insulation / std::max(0.02, 2.0 * diffusionLength)) : 1.0;
    cell.contactSeconds += float(seconds * shielding);
    cell.peakContactK = std::max(cell.peakContactK, float(tAmb + (contact - tAmb) * shielding));
}

double volcanicContactDepth(material::Material substrate, double seconds, double interfaceK, double ambientKelvin) {
    const Alteration change = alteration(substrate);
    if (change.result == material::Material::Air || seconds < change.minimumSeconds || interfaceK <= change.thresholdK) return 0.0;
    const double tAmb = std::clamp(ambientKelvin, 100.0, 600.0);
    if (interfaceK <= tAmb) return 0.0;
    const auto& properties = material::definitionOf(substrate);
    const double diffusivity = properties.thermalConductivity / (properties.heatCapacity * properties.density);
    const double argument = (change.thresholdK - tAmb) / (interfaceK - tAmb);
    double lo = 0.0, hi = 2.0;
    for (int i = 0; i < 10; ++i) {
        const double mid = 0.5 * (lo + hi);
        if (core::exact::erfc(mid) > argument) lo = mid;
        else hi = mid;
    }
    return 2.0 * std::sqrt(diffusivity * seconds) * (0.5 * (lo + hi));
}

material::Material volcanicContactAt(material::Material substrate, double depth, double seconds, double interfaceK, double ambientKelvin) {
    if (depth < 0.0) return substrate;
    const Alteration change = alteration(substrate);
    if (change.result == material::Material::Air || seconds < change.minimumSeconds || interfaceK <= change.thresholdK) return substrate;
    const double tAmb = std::clamp(ambientKelvin, 100.0, 600.0);
    const auto& properties = material::definitionOf(substrate);
    const double diffusivity = properties.thermalConductivity / (properties.heatCapacity * properties.density);
    const double localK = tAmb + (interfaceK - tAmb) * core::exact::erfc(depth / (2.0 * std::sqrt(diffusivity * seconds)));
    return localK >= change.thresholdK ? change.result : substrate;
}

VolcanicDepositSample sampleVolcanicDeposit(const VolcanicDepositSnapshot& snapshot, geometry::Vec3 dir, double filter, size_t skipRegion) {
    constexpr double Reach = VolcanicFlowCellM * (VolcanicFlowHalfCells + 1) * 1.42;
    const double filterExtent = std::clamp(filter / VolcanicFlowCellM, 0.0, 4.0);
    VolcanicDepositSample total;
    double lastSurface = -std::numeric_limits<double>::infinity();
    double lastLava = lastSurface, lastPyroclast = lastSurface;
    for (size_t index = 0; index < snapshot.regions.size(); ++index) {
        if (index == skipRegion) continue;
        const auto& region = snapshot.regions[index];
        if ((1.0 - dot(dir, region->anchor.up)) * (2.0 * geometry::PlanetRadius * geometry::PlanetRadius) > Reach * Reach) continue;
        const geometry::Vec3 local = geometry::ecefToLocal(region->anchor, dir);
        const double lx = local.x / VolcanicFlowCellM, lz = local.z / VolcanicFlowCellM;
        if (std::max(std::abs(lx), std::abs(lz)) >= VolcanicFlowHalfCells + 0.5) continue;
        const int cx = int(std::round(lx)), cz = int(std::round(lz));
        const auto& nearest = volcanicDepositCell(*region, volcanicFlowCell(cx, cz));
        VolcanicDepositSample out;
        if (filterExtent <= 1.0) {
            // One cell owns its original heated footprint. The geometric deposits can be
            // smoothed at coarse LOD without spreading substrate damage across the edge.
            out.lavaM = nearest.lavaM;
            out.pyroclastM = nearest.pyroclastM;
        } else {
            const int radius = int(std::ceil(0.5 * filterExtent));
            double weightSum = 0.0;
            for (int z = cz - radius; z <= cz + radius; ++z) for (int x = cx - radius; x <= cx + radius; ++x) {
                if (!volcanicFlowHasCell(x, z)) continue;
                const auto& at = volcanicDepositCell(*region, volcanicFlowCell(x, z));
                const double weight = 1.0 / (1.0 + (lx - x) * (lx - x) + (lz - z) * (lz - z));
                out.lavaM += weight * at.lavaM;
                out.pyroclastM += weight * at.pyroclastM;
                weightSum += weight;
                if (at.lavaM > 0.0 && out.lavaMaterial == material::Material::Air) out.lavaMaterial = at.lavaMaterial;
                if (at.pyroclastM > 0.0 && out.pyroclastMaterial == material::Material::Air) out.pyroclastMaterial = at.pyroclastMaterial;
            }
            out.lavaM /= weightSum;
            out.pyroclastM /= weightSum;
        }
        out.contactSeconds = nearest.contactSeconds;
        out.contactTemperatureK = nearest.peakContactK;
        out.contactBaseM = nearest.contactBaseM;
        out.ambientKelvin = nearest.ambientKelvin;
        out.iceMeltM = nearest.iceMeltM;
        out.lavaSilicaMassFraction = nearest.lavaSilicaMassFraction;
        out.surfaceMaterial = nearest.surfaceMaterial;
        if (nearest.lavaMaterial != material::Material::Air) out.lavaMaterial = nearest.lavaMaterial;
        if (nearest.pyroclastMaterial != material::Material::Air) out.pyroclastMaterial = nearest.pyroclastMaterial;
        if (out.surfaceMaterial == material::Material::Air)
            out.surfaceMaterial = out.lavaM >= out.pyroclastM ? out.lavaMaterial : out.pyroclastMaterial;
        const auto latest = [&](double& time, material::Material existing, material::Material incoming) {
            if (incoming == material::Material::Air) return false;
            if (nearest.lastLayerSeconds < time || (nearest.lastLayerSeconds == time && incoming <= existing)) return false;
            time = nearest.lastLayerSeconds;
            return true;
        };
        if (out.lavaM > 0.0) {
            const double combined = total.lavaM + out.lavaM;
            total.lavaSilicaMassFraction = std::lerp(total.lavaSilicaMassFraction, out.lavaSilicaMassFraction, out.lavaM / combined);
            total.lavaM = combined;
            if (latest(lastLava, total.lavaMaterial, out.lavaMaterial)) total.lavaMaterial = out.lavaMaterial;
        }
        if (out.pyroclastM > 0.0) {
            total.pyroclastM += out.pyroclastM;
            if (latest(lastPyroclast, total.pyroclastMaterial, out.pyroclastMaterial)) total.pyroclastMaterial = out.pyroclastMaterial;
        }
        if (out.lavaM + out.pyroclastM > 0.0 && latest(lastSurface, total.surfaceMaterial, out.surfaceMaterial))
            total.surfaceMaterial = out.surfaceMaterial;
        if (out.contactSeconds > total.contactSeconds) {
            total.contactSeconds = out.contactSeconds;
            total.contactTemperatureK = out.contactTemperatureK;
            total.contactBaseM = out.contactBaseM;
            total.ambientKelvin = out.ambientKelvin;
        }
        total.iceMeltM = std::max(total.iceMeltM, out.iceMeltM);
    }
    return total;
}

VolcanicDepositSample volcanicFlowDepositAt(const planet::Planet& planet, geometry::Vec3 dir, double filter) {
    return planet.volcanicDeposits ? sampleVolcanicDeposit(*planet.volcanicDeposits, dir, filter) : VolcanicDepositSample{};
}

double volcanicMouthElevation(const planet::Planet& planet, const seismology::GeoEvent& eruption) {
    const auto deposit = volcanicFlowDepositAt(planet, eruption.unitDir);
    return eruption.ventElevationM + deposit.lavaM + deposit.pyroclastM - deposit.iceMeltM;
}

} // namespace derivean::volcanism
