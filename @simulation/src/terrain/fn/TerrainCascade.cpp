#include "terrain/fn/TerrainInternal.hpp"

#include "geomorphology/fn/CascadeSample.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "terrain/fn/StratigraphicQuery.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::terrain {
namespace {

material::Material dominantCascadeRock(const geomorphology::CascadeLithology& lith, double slope) noexcept {
    const double felsic = std::max(0.0, lith.shares[0]);
    const double mafic = std::max(0.0, lith.shares[1]);
    const double sed = std::max(0.0, lith.shares[2]);
    const double meta = std::max(0.0, lith.shares[3]);
    if (felsic + mafic + sed + meta <= 1.0e-12) return material::Material::Air;
    if (meta >= felsic && meta >= mafic && meta >= sed) return material::Material::Gneiss;
    if (mafic >= felsic && mafic >= sed) return material::Material::Basalt;
    if (sed >= felsic) return slope >= 0.70 ? material::Material::Sandstone : material::Material::Shale;
    return material::Material::Granite;
}

} // namespace

void applyCascadeSample(TerrainColumn& column, const TerrainContext& ctx,
                        geometry::Vec3 u, double filterMeters, bool primordial,
                        TerrainBreakdown* breakdown) {
    if (!ctx.cascade || primordial || column.geologicalLavaM > 0.0) return;

    const geomorphology::CascadeSurfaceSample cs = ctx.cascade->sampleCascade(u, filterMeters);
    if (!cs.valid || !std::isfinite(cs.elevationM)) return;

    const double preCascadeGround = column.ground;
    const double cascadeDeltaM = cs.elevationM - preCascadeGround;
    column.ground = cs.elevationM;
    if (breakdown) breakdown->cascadeDeltaM = cascadeDeltaM;

    if (std::isfinite(cs.slope) && cs.slope >= 0.0) column.slope = cs.slope;

    const double sedM = (std::isfinite(cs.sedimentM) && cs.sedimentM > 0.0) ? cs.sedimentM : 0.0;
    const double iceM = (std::isfinite(cs.iceThicknessM) && cs.iceThicknessM > 0.0) ? cs.iceThicknessM : 0.0;
    const double lithSum = std::max(0.0, cs.lithology.shares[0]) + std::max(0.0, cs.lithology.shares[1])
                         + std::max(0.0, cs.lithology.shares[2]) + std::max(0.0, cs.lithology.shares[3]);
    column.basaltSedimentM = lithSum > 1.0e-12
        ? sedM * std::clamp(std::max(0.0, cs.lithology.shares[1]) / lithSum, 0.0, 1.0)
        : 0.0;
    const material::Material domRock = dominantCascadeRock(cs.lithology, column.slope);
    column.cascadeLithology = domRock;

    column.sedimentCoverM = sedM;
    column.iceThicknessM = iceM;
    column.rock = column.ground - sedM - iceM;
    if (sedM > 0.0) {
        if (column.slope >= 0.55) {
            column.sedimentSurface = material::Material::Scree;
        } else if (iceM > 0.0 || (column.temperatureK < 273.15 && sedM > 0.5 && column.slope >= 0.12)) {
            column.sedimentSurface = material::Material::Till;
        } else if (column.basement == petrology::Basement::Oceanic && column.slope < 0.04) {
            column.sedimentSurface = material::Material::Silt;
        } else {
            column.sedimentSurface = material::Material::Gravel;
        }
    } else {
        column.sedimentSurface = domRock != material::Material::Air ? domRock : rockAtDepth(column, 0.0);
    }

    if (iceM > 0.0) {
        column.cover = iceM;
        column.surface = material::Material::Ice;
    } else if (sedM > 0.0) {
        column.cover = sedM;
        column.surface = column.sedimentSurface;
    } else {
        column.cover = 0.0;
        if (domRock != material::Material::Air && (column.strataCount == 0 || column.slope >= 0.90)) {
            column.surface = domRock;
        } else {
            column.surface = column.strataCount > 0
                ? stratigraphicMaterialOf(column.strata[size_t(column.strataCount - 1)])
                : rockAtDepth(column, 0.0);
        }
    }
    column.preVolcanicSurface = column.surface;
    column.preVolcanicCoverM = column.cover;

    if (std::isfinite(cs.riverDischargeM3Yr) && cs.riverDischargeM3Yr >= 0.0) {
        column.riverDischarge = cs.riverDischargeM3Yr;
    }

    // Preserve distinct marine, freshwater, and river identities: never add a collapsed ocean depth
    // onto a refined seabed elevation to invent a phantom freshwater surface above seaLevel.
    if (cs.hasWaterIdentity) {
        column.oceanConnected = cs.isMarineConnected;
        const bool hasMarineHead = std::isfinite(cs.marineHeadM)
            && cs.marineHeadM > geomorphology::CascadeDryHeadM * 0.5;
        const bool marineSubmerged = hasMarineHead && cs.marineHeadM > column.ground;
        if (column.marinePool) {
            column.freshwaterLevel = marineSubmerged ? cs.marineHeadM : ocean::DryWaterLevel;
        } else {
            const double freshD = (std::isfinite(cs.freshwaterDepthM) && cs.freshwaterDepthM > 1.0e-4)
                ? cs.freshwaterDepthM : 0.0;
            const double freshSurf = freshD > 0.0 ? (column.ground + freshD) : ocean::DryWaterLevel;
            if (freshSurf > column.ground && (!marineSubmerged || freshSurf > cs.marineHeadM + 1.0e-4)) {
                column.freshwaterLevel = freshSurf;
            } else {
                column.freshwaterLevel = ocean::DryWaterLevel;
            }
        }
        const bool hasRiver = std::isfinite(cs.riverHeadM)
            && cs.riverHeadM > geomorphology::CascadeDryHeadM * 0.5
            && cs.riverHeadM > column.ground + 1.0e-4;
        if (hasRiver && (!marineSubmerged || cs.riverHeadM > cs.marineHeadM + 1.0e-4)) {
            column.riverLevel = cs.riverHeadM;
            if (breakdown) breakdown->riverDepthM = cs.riverHeadM - column.ground;
        } else {
            column.riverLevel = ocean::DryWaterLevel;
        }
    } else {
        const double waterDepth = (std::isfinite(cs.waterDepthM) && cs.waterDepthM > 0.0) ? cs.waterDepthM : 0.0;
        const double waterSurfaceM = waterDepth > 1.0e-4 ? (column.ground + waterDepth) : ocean::DryWaterLevel;
        const bool marineWet = column.oceanConnected && column.seaLevel > column.ground;
        if (waterSurfaceM > column.ground && !marineWet) {
            if (column.riverDischarge > 0.0 && !column.marinePool) {
                column.riverLevel = waterSurfaceM;
                if (breakdown) breakdown->riverDepthM = waterDepth;
            } else {
                column.freshwaterLevel = waterSurfaceM;
            }
        } else if (!marineWet) {
            if (!column.marinePool) column.freshwaterLevel = ocean::DryWaterLevel;
            column.riverLevel = ocean::DryWaterLevel;
        }
    }
    if (column.freshwaterLevel <= column.ground) column.freshwaterLevel = ocean::DryWaterLevel;
    if (column.riverLevel <= column.ground) column.riverLevel = ocean::DryWaterLevel;
}

} // namespace derivean::terrain
