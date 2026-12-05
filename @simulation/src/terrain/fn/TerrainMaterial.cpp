#include "terrain/fn/TerrainInternal.hpp"

#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "glaciology/constant/Ice.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "petrology/fn/MagmaComposition.hpp"
#include "physics/constant/Water.hpp"
#include "terrain/fn/StratigraphicQuery.hpp"
#include "volcanism/fn/VolcanicDeposit.hpp"
#include "volcanism/fn/VolcanicFlow.hpp"

#include <algorithm>
#include <cmath>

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
    if (column.cascadeLithology != material::Material::Air && bedDepth < 32.0) return column.cascadeLithology;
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

double solidSurface(const TerrainColumn& column) {
    return column.seaIceThicknessM > 0.0 ? std::max(column.ground, column.seaIceTopM) : column.ground;
}

material::Material surfaceMaterial(const TerrainColumn& column) {
    return (column.seaIceThicknessM > 0.0 && column.seaIceTopM >= column.ground)
        ? material::Material::Ice : column.surface;
}

void applyFloatingSeaIce(TerrainColumn& column, const TerrainContext& ctx,
                         const grid::TriangleSample& tri, bool primordial) {
    if (primordial || column.geologicalLavaM > 0.0 || column.volcanicDeposit.lavaM > 0.0
        || ctx.ocean.surfaceWater <= 0.0 || ctx.ocean.seaIce.size() != size_t(ctx.grid.cells)) return;
    const double marineHead = marineSurface(column);
    const double waterDepthM = marineHead != ocean::DryWaterLevel ? (marineHead - column.ground) : 0.0;
    if (waterDepthM <= 0.0) return;

    grid::TriangleSample marineTri = tri;
    if (!ocean::restrictMarineTriangle(ctx.ocean, ctx.topography.elevation, marineHead, marineTri)) return;
    const double seaIceFrac = std::clamp(grid::sampleField(ctx.ocean.seaIce, marineTri), 0.0, 1.0);
    column.seaIceFraction = seaIceFrac;
    // Consolidated marine pack ice (seaIce >= 0.50) forms a continuous load-bearing floating slab.
    constexpr double PackConsolidationMin = 0.50;
    if (seaIceFrac < PackConsolidationMin) return;

    const double salinity = ctx.ocean.oceanSalinity.size() == size_t(ctx.grid.cells)
        ? std::max(0.0, grid::sampleField(ctx.ocean.oceanSalinity, marineTri)) : std::max(0.0, ctx.ocean.salinity);
    // Seawater freezing depression (Millero 1978), sqrt(DeltaT) pack thickness (Stefan 1891; Maykut 1982),
    // and Gold (1971) load-bearing onset ramp.
    const double coldK = std::max(0.0, (273.15 - 0.054 * salinity) - column.temperatureK);
    const double eqThicknessM = std::clamp(2.0 + 0.55 * std::sqrt(coldK), 2.0, 6.0);
    const double packShare = std::clamp((seaIceFrac - PackConsolidationMin) / (1.0 - PackConsolidationMin), 0.0, 1.0);
    // Archimedes hydrostatic buoyancy (Cuffey & Paterson 2010 rho_ice = 917; UNESCO 1981 rho_sw = 1025).
    constexpr double DraftRatio = glaciology::IceDensityKgM3 / physics::SeawaterDensity;
    constexpr double FreeboardRatio = 1.0 - DraftRatio;
    const double thicknessM = std::min(eqThicknessM * (0.10 + 0.90 * packShare), waterDepthM / DraftRatio);
    if (thicknessM <= 0.0) return;
    column.seaIceThicknessM = thicknessM;
    column.seaIceTopM = marineHead + thicknessM * FreeboardRatio;
    column.seaIceBottomM = marineHead - thicknessM * DraftRatio;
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
    if (column.seaIceThicknessM > 0.0
        && altitude >= column.seaIceBottomM
        && altitude <= column.seaIceTopM) {
        return material::Material::Ice;
    }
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
