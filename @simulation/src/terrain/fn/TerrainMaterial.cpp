#include "terrain/fn/TerrainInternal.hpp"

#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "petrology/fn/MagmaComposition.hpp"
#include "terrain/fn/StratigraphicQuery.hpp"
#include "volcanism/fn/VolcanicDeposit.hpp"
#include "volcanism/fn/VolcanicFlow.hpp"

#include <algorithm>

namespace derivean::terrain {
namespace {

material::Material depositMaterialAt(const volcanism::VolcanicDepositSample& deposit, double depth) {
    if (deposit.surfaceMaterial == deposit.lavaMaterial)
        return depth < deposit.lavaM ? deposit.lavaMaterial : deposit.pyroclastMaterial;
    return depth < deposit.pyroclastM ? deposit.pyroclastMaterial : deposit.lavaMaterial;
}

} // namespace

material::Material rockAtDepth(const TerrainColumn& column, double depth) {
    if (column.basement == petrology::Basement::Primordial) {
        const material::Material rock = petrology::volcanicRock(column.primordialSilicaMassFraction);
        return depth >= column.primordialCrustM && column.primordialMeltFraction > 0.35 ? material::moltenMaterial(rock) : rock;
    }
    const double coverSpan = column.iceThicknessM > 0.0
        ? (column.iceThicknessM + column.sedimentCoverM) : column.preVolcanicCoverM;
    double bedDepth = std::max(0.0, depth - coverSpan);
    if (bedDepth < column.felsicM)
        return column.basement == petrology::Basement::Orogen ? material::Material::Gneiss : material::Material::Granite;
    bedDepth -= column.felsicM;
    if (bedDepth < column.basaltM) return material::Material::Basalt;
    bedDepth -= column.basaltM;
    if (bedDepth < column.felsicIntrusionM) return material::moltenMaterial(material::Material::Granite);
    bedDepth -= column.felsicIntrusionM;
    if (bedDepth < column.maficIntrusionM) return material::moltenMaterial(material::Material::Basalt);
    bedDepth -= column.maficIntrusionM;
    if (bedDepth < column.residueM) return material::Material::Eclogite;
    return material::Material::Peridotite;
}

void applyVolcanicDeposit(TerrainColumn& column, const volcanism::VolcanicDepositSnapshot* deposits, geometry::Vec3 u,
                          double filterMeters, geometry::Vec3& gradient) {
    if (!deposits) return;
    column.volcanicDeposit = volcanism::volcanicFlowDepositAt(deposits, u, filterMeters);
    auto& deposit = column.volcanicDeposit;
    const bool hadIce = column.surface == material::Material::Snow || column.surface == material::Material::Ice;
    const double iceBefore = hadIce ? column.cover : 0.0;
    if (hadIce && deposit.iceMeltM > 0.0) {
        deposit.iceMeltM = std::min(deposit.iceMeltM, column.cover);
        column.ground -= deposit.iceMeltM;
        column.cover -= deposit.iceMeltM;
        column.iceThicknessM = std::max(0.0, column.iceThicknessM - deposit.iceMeltM);
        column.preVolcanicCoverM = column.cover;
        if (column.cover <= 0.001) {
            column.iceThicknessM = 0.0;
            column.cover = column.sedimentCoverM;
            column.preVolcanicCoverM = column.sedimentCoverM;
            column.preVolcanicSurface = column.surface = column.sedimentCoverM > 0.0
                ? column.sedimentSurface : rockAtDepth(column, column.cover);
        }
    }
    const double deposited = deposit.lavaM + deposit.pyroclastM;
    if (deposited > 0.0) {
        column.ground += deposited;
        column.rock = column.ground;
        column.cover = 0.0;
        column.surface = deposit.surfaceMaterial;
    } else if (deposit.contactSeconds > 0.0) {
        column.surface = volcanicContactMaterial(column.surface, column.ground, column);
    }
    if (deposited > 0.0 || (hadIce && column.cover != iceBefore)) {
        const double stepM = std::max(filterMeters, volcanism::VolcanicFlowCellM);
        const double stepRad = stepM / geometry::PlanetRadius;
        const auto frame = geometry::geographicFrame(u);
        const auto netOffset = [&](geometry::Vec3 dir) {
            const auto s = volcanism::volcanicFlowDepositAt(deposits, normalized(dir), filterMeters);
            return s.lavaM + s.pyroclastM - (hadIce ? std::min(s.iceMeltM, iceBefore) : 0.0);
        };
        const double dE = (netOffset(u + frame.first * stepRad) - netOffset(u - frame.first * stepRad)) / (2.0 * stepM);
        const double dN = (netOffset(u + frame.second * stepRad) - netOffset(u - frame.second * stepRad)) / (2.0 * stepM);
        gradient = gradient + frame.first * dE + frame.second * dN;
        column.slope = length(gradient - u * dot(gradient, u));
    }
    if (deposit.contactSeconds > 0.0) {
        const material::Material contact = deposit.contactBaseM > 0.005 && deposit.pyroclastMaterial != material::Material::Air
            ? deposit.pyroclastMaterial
            : column.geologicalLavaM > 0.0 ? material::moltenMaterial(material::Material::Basalt) : column.preVolcanicSurface;
        deposit.alterationDepthM = volcanism::volcanicContactDepth(contact, deposit.contactSeconds,
                                                        deposit.contactTemperatureK, deposit.ambientKelvin);
    }
}

double waterSurface(const TerrainColumn& column) {
    const double ocean = column.oceanConnected && column.seaLevel > column.ground ? column.seaLevel : ocean::DryWaterLevel;
    const double fresh = column.freshwaterLevel > column.ground ? column.freshwaterLevel : ocean::DryWaterLevel;
    const double river = column.riverLevel > column.ground ? column.riverLevel : ocean::DryWaterLevel;
    return std::max({ocean, fresh, river});
}

double marineSurface(const TerrainColumn& column) {
    const double head = column.marinePool ? column.freshwaterLevel
        : column.oceanConnected ? column.seaLevel : ocean::DryWaterLevel;
    return head > column.ground ? head : ocean::DryWaterLevel;
}

double snowCover(double tempK, double aboveSea, double slope, double precip) {
    if (aboveSea <= 0.0) return 0.0;
    const double coldSnow = std::clamp((273.15 - tempK) / 3.5, 0.0, 1.0);
    const double highSnow = std::clamp((273.65 - tempK) / 3.2, 0.0, 1.0)
                          * std::clamp((aboveSea - 1650.0) / 500.0, 0.0, 1.0);
    // Dry polar interiors (Antarctica-like polar deserts) still accumulate permanent snow/ice
    // once temperatures stay below freezing because ablation ceases.
    const double polarFloor = std::clamp((272.5 - tempK) / 4.5, 0.35, 1.0);
    const double dryLimit = std::clamp((precip - 0.03) / 0.10, polarFloor, 1.0);
    const double slopeShed = std::clamp((0.90 - slope) / 0.28, 0.0, 1.0);
    return std::max(coldSnow, highSnow) * dryLimit * slopeShed;
}

material::Material volcanicContactMaterial(material::Material material, double altitude, const TerrainColumn& column) {
    const auto& deposit = column.volcanicDeposit;
    const double depth = column.ground - (deposit.lavaM + deposit.pyroclastM) + deposit.contactBaseM - altitude;
    return volcanism::volcanicContactAt(material, depth, deposit.contactSeconds,
                             deposit.contactTemperatureK, deposit.ambientKelvin);
}

material::Material solidAt(const TerrainColumn& column, geometry::Vec3, double altitude) {
    if (altitude > column.ground) return material::Material::Air;
    const auto& deposit = column.volcanicDeposit;
    const double depth = column.ground - deposit.lavaM - deposit.pyroclastM - altitude;
    const double rockDepth = depth - column.geologicalLavaM;
    // Below a shallow unconsolidated surficial veneer (~4 m), buried sediment compacts into
    // lithified sedimentary rock determined strictly by ordered persistent stratigraphic units
    // (when present) or provenance & burial depth (Sclater & Christie 1980, credits/planet.md).
    constexpr double UnconsolidatedCoverM = 4.0;
    const auto resolveRockMaterial = [&]() -> material::Material {
        if (column.iceThicknessM > 0.0 && rockDepth < column.iceThicknessM)
            return material::Material::Ice;
        const double subIceDepth = column.iceThicknessM > 0.0 ? (rockDepth - column.iceThicknessM) : rockDepth;
        const double coverM = column.iceThicknessM > 0.0 ? column.sedimentCoverM : column.preVolcanicCoverM;
        const material::Material coverSurf = column.iceThicknessM > 0.0 ? column.sedimentSurface : column.preVolcanicSurface;
        if (column.strataCount > 0) {
            double totalStrataM = 0.0;
            for (uint8_t i = 0; i < column.strataCount; ++i)
                totalStrataM += std::max(0.0, double(column.strata[i].thicknessM));
            const double strataSpanM = coverM > 0.0 ? coverM : totalStrataM;
            if (totalStrataM > 0.0 && subIceDepth < strataSpanM) {
                // Map compacted cover depth proportionally across solid stratigraphic units so
                // basement and Moho remain 0 m-aligned with ColumnLoad.
                double depthInStack = coverM > 0.0
                    ? subIceDepth * (totalStrataM / coverM) : subIceDepth;
                for (int i = int(column.strataCount) - 1; i >= 0; --i) {
                    const auto& u = column.strata[size_t(i)];
                    const double h = std::max(0.0, double(u.thicknessM));
                    if (depthInStack < h || i == 0) {
                        if (subIceDepth < UnconsolidatedCoverM && coverM > 0.0
                            && u.lithology != tectonics::StratigraphicLithology::VolcanicBasalt
                            && u.lithology != tectonics::StratigraphicLithology::VolcanicFelsic
                            && u.cementation < 0.35f) {
                            return coverSurf;
                        }
                        return stratigraphicMaterialOf(u);
                    }
                    depthInStack -= h;
                }
            }
            return rockAtDepth(column, rockDepth);
        }
        if (subIceDepth < coverM) {
            if (subIceDepth < UnconsolidatedCoverM) return coverSurf;
            return coverSurf == material::Material::Silt ? material::Material::Mudstone : material::Material::Sandstone;
        }
        return rockAtDepth(column, rockDepth);
    };
    const material::Material material = depth < 0.0 ? depositMaterialAt(deposit, column.ground - altitude)
        : rockDepth < 0.0 ? material::moltenMaterial(material::Material::Basalt)
        : resolveRockMaterial();
    return volcanicContactMaterial(material, altitude, column);
}

material::Material bedrockAt(const TerrainColumn& column, geometry::Vec3) {
    if (column.volcanicDeposit.lavaM + column.volcanicDeposit.pyroclastM > 0.0) return column.surface;
    const double depth = column.iceThicknessM > 0.0
        ? (column.iceThicknessM + column.sedimentCoverM) : column.preVolcanicCoverM;
    const double altitude = column.ground - column.geologicalLavaM - depth;
    return material::voxelLithology(volcanicContactMaterial(rockAtDepth(column, depth), altitude, column));
}

} // namespace derivean::terrain
