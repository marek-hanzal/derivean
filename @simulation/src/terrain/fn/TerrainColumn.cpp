#include "terrain/fn/TerrainInternal.hpp"

#include "geometry/constant/Sphere.hpp"
#include "geomorphology/fn/Landform.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "channels/fn/RiverWater.hpp"
#include "impacts/fn/Impacts.hpp"
#include "landform/fn/LandformCoastline.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/MagmaComposition.hpp"
#include "petrology/fn/SedimentCompaction.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "terrain/fn/StratigraphicQuery.hpp"

#include <algorithm>
#include <numbers>

namespace derivean::terrain {
namespace {

double thickness(const grid::IcoGrid& grid, const std::vector<double>& amount, const grid::TriangleSample& tri) {
    double total = 0.0;
    for (int k = 0; k < 3; ++k) if (tri.w[k] > 0.0) total += tri.w[k] * amount[tri.v[k]] / grid.area[tri.v[k]];
    return total;
}

} // namespace

TerrainColumn sampleTerrain(const TerrainContext& ctx, geometry::Vec3 unitDir, int32_t* cellHint,
                            double filterMeters, TerrainBreakdown* breakdown) {
    const geometry::Vec3 u = normalized(unitDir);
    const grid::IcoGrid& grid = ctx.grid;
    int32_t coarseFace = -1;
    const grid::TriangleSample tri = grid::locateTriangleUnit(grid, u, cellHint ? *cellHint : -1, &coarseFace);
    if (cellHint) *cellHint = tri.v[0];
    return sampleTerrain(ctx, tri, u, filterMeters, coarseFace, breakdown);
}

TerrainColumn sampleTerrain(const TerrainContext& ctx, const grid::TriangleSample& tri, geometry::Vec3 unitDir,
                            double filterMeters, int32_t coarseFace, TerrainBreakdown* breakdown) {
    const geometry::Vec3 u = normalized(unitDir);
    const grid::IcoGrid& grid = ctx.grid;
    const int vertex = int(std::max_element(tri.w.begin(), tri.w.end()) - tri.w.begin());
    const int cell = tri.v[vertex];
    const double melt = grid::sampleField(ctx.crust.magmaShare, tri);
    const double lidM = ctx.lid.solidLid.empty() ? ctx.lithosphereM : grid::sampleField(ctx.lid.solidLid, tri);
    const bool primordial = melt > 0.35 || (melt > 0.0 && lidM <= 0.0);

    TerrainColumn column;
    column.ground = grid::sampleField(ctx.topography.elevation, tri);
    if (breakdown) {
        *breakdown = TerrainBreakdown{};
        breakdown->dominantCell = cell;
        breakdown->primordial = primordial;
        breakdown->macroElevationM = column.ground;
    }
    column.seaLevel = ctx.ocean.seaLevel;
    column.geotherm = grid::sampleField(ctx.crust.geotherm, tri);
    column.digFloor = grid::sampleField(ctx.crust.digFloor, tri);
    column.basement = primordial ? petrology::Basement::Primordial : ctx.crust.basement[cell];
    if (!primordial && column.basement == petrology::Basement::Primordial) column.basement = petrology::Basement::Oceanic;
    column.felsicM = thickness(grid, ctx.crust.felsic, tri);
    // Match ColumnLoad mechanical basalt thickness under metamorphic P-T densification
    // (compressedBasaltVol = basalt * BasaltDensity / effBasaltDensity) so sampled crust base
    // and Moho align identically with mechanical column load (0 m mismatch).
    const bool canEvalLoad = !primordial && ctx.mantleTemp.size() == size_t(grid.cells)
                          && ctx.topography.elevation.size() == size_t(grid.cells);
    if (breakdown && canEvalLoad) {
        const auto clView = ctx.columnLoadView();
        const tectonics::ColumnLoad cl = tectonics::columnLoadAt(clView, size_t(cell));
        double triAiry = 0.0;
        for (int k = 0; k < 3; ++k) if (tri.w[k] > 0.0) triAiry += tri.w[k] * tectonics::columnLoadAt(clView, size_t(tri.v[k])).airyM;
        breakdown->hasColumnLoad = true;
        breakdown->dominantCellElevM = double(ctx.topography.elevation[size_t(cell)]);
        breakdown->triAiryM = triAiry;
        breakdown->columnLoadCrustM = cl.crustM;
        breakdown->columnLoadAiryM = cl.airyM;
        breakdown->columnLoadBasaltDensityKgM3 = cl.basaltDensityKgM3;
        breakdown->columnLoadExcessKgM2 = cl.sinking.excessKgM2;
        breakdown->columnLoadThermalExcessKgM2 = cl.sinking.thermalExcessKgM2;
        breakdown->columnLoadEclogiteExcessKgM2 = cl.sinking.eclogiteExcessKgM2;
        breakdown->columnLoadContinental = cl.sinking.continental;
    }
    column.basaltM = 0.0;
    for (int k = 0; k < 3; ++k) {
        if (tri.w[k] <= 0.0) continue;
        const size_t i = size_t(tri.v[k]);
        const double weight = tri.w[k] / grid.area[i];
        const double basaltScale = (canEvalLoad && ctx.crust.basalt[i] > 0.0)
            ? (petrology::BasaltDensity / tectonics::columnLoadAt(ctx.columnLoadView(), i).basaltDensityKgM3)
            : 1.0;
        column.basaltM += weight * ctx.crust.basalt[i] * basaltScale;
        if (!ctx.crust.magmaticCrust.empty()) {
            const auto& magma = ctx.crust.magmaticCrust[i];
            column.geologicalLavaM += weight * magma.lava.volume;
            column.felsicIntrusionM += weight * magma.felsic.volume;
            column.maficIntrusionM += weight * magma.intrusion.volume;
        }
        if (!ctx.crust.alteredCrust.empty()) {
            const auto& alt = ctx.crust.alteredCrust[i];
            column.basaltM += weight * tectonics::granuliteVolume(alt.granulite);
            column.residueM += weight * tectonics::residueVolume(alt.residue);
        }
    }
    column.temperatureK = grid::sampleField(ctx.climate.temperature, tri);
    column.precipitation = grid::sampleField(ctx.climate.precipitation, tri);

    geometry::Vec3 gradient;
    if (!ctx.topography.macroGrad.empty())
        for (int k = 0; k < 3; ++k) if (tri.w[k] > 0.0) gradient = gradient + ctx.topography.macroGrad[tri.v[k]] * tri.w[k];
    if (!primordial) {
        const bool hasBSed = !ctx.crust.basaltSediment.empty();
        double compactedCover = 0.0;
        for (int k = 0; k < 3; ++k) {
            if (tri.w[k] <= 0.0) continue;
            const size_t i = size_t(tri.v[k]);
            const double invA = 1.0 / grid.area[i];
            const double felSolidM = ctx.crust.sediment[i] * invA;
            const double basSolidM = hasBSed ? ctx.crust.basaltSediment[i] * invA : 0.0;
            compactedCover += tri.w[k] * petrology::compactSedimentColumn(felSolidM, basSolidM, 0.0).compactedThicknessM;
        }
        column.cover = compactedCover;
        if (breakdown) breakdown->compactedSedimentM = compactedCover;
        if (ctx.landform) {
            const auto detail = geomorphology::sampleLandform(*ctx.landform, tri, u, filterMeters, coarseFace);
            const double dFelsic = std::max(-column.felsicM, double(detail.layers[0]));
            const double dBasalt = std::max(-column.basaltM, double(detail.layers[1]));
            const double dCover = std::max(-column.cover, double(detail.layers[2]) + double(detail.layers[3]));
            column.felsicM += dFelsic;
            column.basaltM += dBasalt;
            column.cover += dCover;
            column.ground += dFelsic + dBasalt + dCover;
            gradient = gradient + detail.gradient;
            if (breakdown) { breakdown->landformDFelsicM = dFelsic; breakdown->landformDBasaltM = dBasalt; breakdown->landformDCoverM = dCover; }
        }
    }
    const auto water = landform::evaluateMarineStillWater(ctx.ocean, ctx.hydrology, tri);
    const double level = water.stillLevel;
    const double wetShare = water.wetShare;
    column.oceanConnected = water.oceanConnected;
    column.marinePool = water.marinePool;

    if (!primordial && !ctx.impacts.craters.empty()) {
        impacts::ImpactRelief impact = impacts::evaluateImpactRelief(ctx.impacts.craters, u, filterMeters, ctx.time);
        if (impact.offset != 0.0 || impact.residualHeatK > 0.0) {
            // Keep sub-L5 zero-net-volume craters strictly on their side of the local water
            // surface so shallow submarine rims or coastal cavities never cross sea level and
            // create off-ledger water volume; scale uniformly per crater so grad stays exact.
            double craterScale = 1.0;
            const double waterHead = wetShare > 0.5 ? level
                : (column.oceanConnected ? column.seaLevel : ocean::DryWaterLevel);
            if (ctx.ocean.surfaceWater > 0.0 && waterHead != ocean::DryWaterLevel
                && impact.dominant != nullptr && !impact.dominant->excavatedOnGrid) {
                const impacts::ImpactCrater& dom = *impact.dominant;
                const double bedCenter = grid::sampleField(ctx.topography.elevation, grid::locateTriangleUnit(grid, dom.unitDir, cell));
                const double maxRim = std::max(1.0, dom.rimHeightM * dom.freshness * 1.4);
                const double maxDepth = std::max(1.0, dom.depthM * dom.freshness);
                if (bedCenter < waterHead) {
                    if (bedCenter + maxRim > waterHead)
                        craterScale = std::clamp((waterHead - bedCenter) / maxRim, 0.0, 1.0);
                } else {
                    if (bedCenter - maxDepth < waterHead)
                        craterScale = std::clamp((bedCenter - waterHead) / maxDepth, 0.0, 1.0);
                }
            }
            column.ground += impact.offset * craterScale;
            gradient = gradient + impact.grad * craterScale;
            column.impactHeatK = impact.residualHeatK;
            if (breakdown) breakdown->impactOffsetM = impact.offset * craterScale;
        }
    }
    column.slope = length(gradient - u * dot(gradient, u));
    if (!ctx.topography.curvature.empty()) {
        // Evaluate physical Laplacian curvature (m^-1) against a fixed 1 deg great-circle reference span
        // (~111.2 km, 1300 m characteristic relief -> |laplacian z| ~ 1.05e-7 m^-1) independent of grid spacing.
        constexpr double RefCurvatureSpanM = geometry::PlanetRadius * (std::numbers::pi / 180.0);
        const double relief = grid::sampleField(ctx.topography.curvature, tri) * (RefCurvatureSpanM * RefCurvatureSpanM);
        column.valley = std::clamp(relief / 1300.0, 0.0, 1.0);
        column.ridge = std::clamp(-relief / 1300.0, 0.0, 1.0);
    }

    if (wetShare > 0.5 && level > column.ground) column.freshwaterLevel = level;
    if (!ctx.hydrology.riverDischarge.empty()) column.riverDischarge = grid::sampleField(ctx.hydrology.riverDischarge, tri);

    if (column.basement == petrology::Basement::Primordial) {
        column.primordialSilicaMassFraction = petrology::primordialMeltSilica(ctx.primitiveSilicaMassFraction, melt);
        column.primordialMeltFraction = melt;
        column.primordialExposure = petrology::primordialMeltExposure(melt);
        column.primordialCrustM = lidM;
    } else column.primordialExposure = 0.0;

    if (!primordial && ctx.structuralFabric && ctx.structuralFabric->cells.size() == size_t(grid.cells)) {
        uint32_t truncId = 0;
        float contrast = 0.0f;
        sampleStratigraphicStack(grid, ctx.structuralFabric->cells, tri, size_t(cell), tri.w[vertex], u,
                                 column.strata, column.strataCount, truncId, column.surfaceCompetence, contrast);
    }

    column.rock = column.ground - column.cover;
    column.surface = column.strataCount > 0
        ? stratigraphicMaterialOf(column.strata[size_t(column.strataCount - 1)])
        : rockAtDepth(column, 0.0);
    // Determine surficial sediment lithology from depositional provenance (abyssal oceanic
    // basin vs continental/arc/steep clastic cover) rather than instantaneous sea-level
    // flooding, so submerging an existing column never rewrites its subsurface rock/density.
    if (column.cover > 0.0)
        column.surface = (column.basement == petrology::Basement::Oceanic && column.slope < 0.04) ? material::Material::Silt : material::Material::Gravel;
    column.sedimentCoverM = column.cover;
    column.sedimentSurface = column.surface;
    // Wire spatial glacier thickness from IceState into TerrainColumn so glaciated surfaces
    // expose real ice thickness to VolcanicCooling and terrain/voxel queries while keeping
    // sub-glacial rock and Moho depths aligned with ColumnLoad.
    if (!primordial && column.geologicalLavaM <= 0.0 && ctx.ice && ctx.ice->thicknessM.size() == size_t(grid.cells)) {
        const double iceM = std::max(0.0, grid::sampleField(ctx.ice->thicknessM, tri));
        if (iceM > 0.0) {
            column.iceThicknessM = iceM;
            column.ground += iceM;
            column.cover = iceM;
            column.surface = material::Material::Ice;
            if (column.freshwaterLevel <= column.ground) column.freshwaterLevel = ocean::DryWaterLevel;
            if (breakdown) breakdown->glacierIceM = iceM;
        }
    }
    column.preVolcanicSurface = column.surface;
    column.preVolcanicCoverM = column.cover;
    if (column.geologicalLavaM > 0.0) {
        column.rock = column.ground;
        column.surface = material::moltenMaterial(material::Material::Basalt);
    }
    const double naturalBed = column.ground;
    applyVolcanicDeposit(column, ctx.volcanicDeposits, u, filterMeters, gradient);
    if (breakdown) breakdown->volcanicDepositOffsetM = column.ground - naturalBed;
    if (!primordial && waterSurface(column) == ocean::DryWaterLevel && ctx.riverWater) {
        const auto channel = channels::sampleRiver({ctx.grid, ctx.landform, ctx.riverWater}, tri, u, filterMeters, coarseFace);
        if (channel.depthM > 0.0 && naturalBed + channel.depthM > column.ground) {
            column.riverLevel = naturalBed + channel.depthM;
            column.riverVelocity = channel.velocity;
            if (breakdown) breakdown->riverDepthM = channel.depthM;
        }
    }
    applyCascadeSample(column, ctx, u, filterMeters, primordial, breakdown);
    applyFloatingSeaIce(column, ctx, tri, primordial);
    if (breakdown) breakdown->finalGroundM = column.ground;
    return column;
}

} // namespace derivean::terrain
