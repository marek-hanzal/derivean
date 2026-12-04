#include "terrain/fn/TerrainInternal.hpp"

#include "geometry/constant/Sphere.hpp"
#include "geomorphology/fn/Landform.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "hydrology/fn/RiverWater.hpp"
#include "impacts/fn/Impacts.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "tectonics/fn/CrustCut.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/MagmaComposition.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "weather/fn/Climate.hpp"

#include <algorithm>
#include <numbers>

namespace derivean::terrain {
namespace {

double thickness(const grid::IcoGrid& grid, const std::vector<double>& amount, const grid::TriangleSample& tri) {
    double total = 0.0;
    for (int k = 0; k < 3; ++k) total += tri.w[k] * amount[tri.v[k]] / grid.area[tri.v[k]];
    return total;
}

} // namespace

TerrainColumn sampleTerrain(const planet::Planet& planet, geometry::Vec3 unitDir, int32_t* cellHint, double filterMeters) {
    const geometry::Vec3 u = normalized(unitDir);
    const grid::IcoGrid& grid = *planet.grid;
    int32_t coarseFace = -1;
    const grid::TriangleSample tri = grid::locateTriangleUnit(grid, u, cellHint ? *cellHint : -1, &coarseFace);
    if (cellHint) *cellHint = tri.v[0];
    return sampleTerrain(planet, tri, u, filterMeters, coarseFace);
}

TerrainColumn sampleTerrain(const planet::Planet& planet, const grid::TriangleSample& tri, geometry::Vec3 unitDir,
                            double filterMeters, int32_t coarseFace) {
    const geometry::Vec3 u = normalized(unitDir);
    const grid::IcoGrid& grid = *planet.grid;
    const int vertex = int(std::max_element(tri.w.begin(), tri.w.end()) - tri.w.begin());
    const int cell = tri.v[vertex];
    const double melt = grid::sampleField(planet.crust.magmaShare, tri);
    const double lidM = planet.lid.solidLid.empty() ? planet.state.lithosphereM : grid::sampleField(planet.lid.solidLid, tri);
    const bool primordial = melt > 0.35 || (melt > 0.0 && lidM <= 0.0);

    TerrainColumn column;
    column.ground = grid::sampleField(planet.topography.elevation, tri);
    column.seaLevel = planet.ocean.seaLevel;
    column.geotherm = grid::sampleField(planet.crust.geotherm, tri);
    column.digFloor = grid::sampleField(planet.crust.digFloor, tri);
    column.basement = primordial ? petrology::Basement::Primordial : planet.crust.basement[cell];
    if (!primordial && column.basement == petrology::Basement::Primordial) column.basement = petrology::Basement::Oceanic;
    column.felsicM = thickness(grid, planet.crust.felsic, tri);
    // Match ColumnLoad mechanical basalt thickness under metamorphic P-T densification
    // (compressedBasaltVol = basalt * BasaltDensity / effBasaltDensity) so sampled crust base
    // and Moho align identically with mechanical column load (0 m mismatch).
    const bool canEvalLoad = !primordial && planet.mantleTemp.size() == size_t(grid.cells)
                          && planet.topography.elevation.size() == size_t(grid.cells);
    column.basaltM = 0.0;
    for (int k = 0; k < 3; ++k) {
        const size_t i = size_t(tri.v[k]);
        const double weight = tri.w[k] / grid.area[i];
        const double basaltScale = (canEvalLoad && planet.crust.basalt[i] > 0.0)
            ? (petrology::BasaltDensity / tectonics::columnLoadAt(planet::planetColumnLoadView(planet), i).basaltDensityKgM3)
            : 1.0;
        column.basaltM += weight * planet.crust.basalt[i] * basaltScale;
        if (!planet.crust.magmaticCrust.empty()) {
            const auto& magma = planet.crust.magmaticCrust[i];
            column.geologicalLavaM += weight * magma.lava.volume;
            column.felsicIntrusionM += weight * magma.felsic.volume;
            column.maficIntrusionM += weight * magma.intrusion.volume;
        }
        if (!planet.crust.alteredCrust.empty()) column.residueM += weight * tectonics::residueVolume(planet.crust.alteredCrust[i].residue);
    }
    column.temperatureK = grid::sampleField(planet.climate.temperature, tri);
    column.precipitation = grid::sampleField(planet.climate.precipitation, tri);

    geometry::Vec3 gradient;
    if (!planet.topography.macroGrad.empty())
        for (int k = 0; k < 3; ++k) gradient = gradient + planet.topography.macroGrad[tri.v[k]] * tri.w[k];
    if (!primordial) {
        const double felsicCover = thickness(grid, planet.crust.sediment, tri) * (petrology::FelsicDensity / petrology::SedimentDensity);
        const double basaltCover = planet.crust.basaltSediment.empty() ? 0.0
            : thickness(grid, planet.crust.basaltSediment, tri) * (petrology::BasaltDensity / petrology::SedimentDensity);
        column.cover = felsicCover + basaltCover;
        if (planet.landform) {
            const auto detail = geomorphology::sampleLandform(*planet.landform, tri, u, filterMeters, coarseFace);
            const double dFelsic = std::max(-column.felsicM, double(detail.layers[0]));
            const double dBasalt = std::max(-column.basaltM, double(detail.layers[1]));
            const double dCover = std::max(-column.cover, double(detail.layers[2]) + double(detail.layers[3]));
            column.felsicM += dFelsic;
            column.basaltM += dBasalt;
            column.cover += dCover;
            column.ground += dFelsic + dBasalt + dCover;
            gradient = gradient + detail.gradient;
        }
    }
    const bool hasPools = !planet.ocean.marinePoolLevel.empty();
    const double pool = hasPools ? planet.ocean.marinePoolLevel[cell] : ocean::DryWaterLevel;
    const bool marine = pool != ocean::DryWaterLevel;
    const auto stillWaterAt = [&](int index) {
        if (marine) return planet.ocean.marinePoolLevel[index];
        return planet.hydrology.freshwaterLevel.empty() ? ocean::DryWaterLevel : double(planet.hydrology.freshwaterLevel[index]);
    };
    const double level = stillWaterAt(cell);
    double wetShare = 0.0;
    if (level != ocean::DryWaterLevel)
        for (int k = 0; k < 3; ++k) if (stillWaterAt(tri.v[k]) == level) wetShare += tri.w[k];
    column.oceanConnected = planet.ocean.surfaceWater > 0.0 && wetShare <= 0.5
        && (planet.ocean.oceanMask.empty() || grid::sampleField(planet.ocean.oceanMask, tri) > ocean::OceanMaskCutoff);
    column.marinePool = marine && wetShare > 0.5;

    if (!primordial && !planet.impacts.craters.empty()) {
        impacts::ImpactRelief impact = impacts::evaluateImpactRelief(planet.impacts.craters, u, filterMeters, planet.time);
        if (impact.offset != 0.0 || impact.residualHeatK > 0.0) {
            // Keep sub-L5 zero-net-volume craters strictly on their side of the local water
            // surface so shallow submarine rims or coastal cavities never cross sea level and
            // create off-ledger water volume; scale uniformly per crater so grad stays exact.
            double craterScale = 1.0;
            const double waterHead = wetShare > 0.5 ? level
                : (column.oceanConnected ? column.seaLevel : ocean::DryWaterLevel);
            if (planet.ocean.surfaceWater > 0.0 && waterHead != ocean::DryWaterLevel
                && impact.dominant != nullptr && !impact.dominant->excavatedOnGrid) {
                const impacts::ImpactCrater& dom = *impact.dominant;
                const double bedCenter = grid::sampleField(planet.topography.elevation, grid::locateTriangleUnit(grid, dom.unitDir, cell));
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
        }
    }
    column.slope = length(gradient - u * dot(gradient, u));
    if (!planet.topography.curvature.empty()) {
        // Evaluate physical Laplacian curvature (m^-1) against a fixed 1 deg great-circle reference span
        // (~111.2 km, 1300 m characteristic relief -> |laplacian z| ~ 1.05e-7 m^-1) independent of grid spacing.
        constexpr double RefCurvatureSpanM = geometry::PlanetRadius * (std::numbers::pi / 180.0);
        const double relief = grid::sampleField(planet.topography.curvature, tri) * (RefCurvatureSpanM * RefCurvatureSpanM);
        column.valley = std::clamp(relief / 1300.0, 0.0, 1.0);
        column.ridge = std::clamp(-relief / 1300.0, 0.0, 1.0);
    }

    if (wetShare > 0.5 && level > column.ground) column.freshwaterLevel = level;
    if (!planet.hydrology.riverDischarge.empty()) column.riverDischarge = grid::sampleField(planet.hydrology.riverDischarge, tri);

    if (column.basement == petrology::Basement::Primordial) {
        column.primordialSilicaMassFraction = petrology::primordialMeltSilica(planet.primitiveSilicaMassFraction, melt);
        column.primordialMeltFraction = melt;
        column.primordialExposure = petrology::primordialMeltExposure(melt);
        column.primordialCrustM = lidM;
    } else column.primordialExposure = 0.0;

    column.rock = column.ground - column.cover;
    column.surface = rockAtDepth(column, 0.0);
    // Determine surficial sediment lithology from depositional provenance (abyssal oceanic
    // basin vs continental/arc/steep clastic cover) rather than instantaneous sea-level
    // flooding, so submerging an existing column never rewrites its subsurface rock/density.
    if (column.cover > 0.0)
        column.surface = (column.basement == petrology::Basement::Oceanic && column.slope < 0.04) ? material::Material::Silt : material::Material::Gravel;
    column.preVolcanicSurface = column.surface;
    column.preVolcanicCoverM = column.cover;
    if (column.geologicalLavaM > 0.0) {
        column.rock = column.ground;
        column.surface = material::moltenMaterial(material::Material::Basalt);
    }
    const double naturalBed = column.ground;
    applyVolcanicDeposit(column, planet, u, filterMeters, gradient);
    if (!primordial && waterSurface(column) == ocean::DryWaterLevel && planet.riverWater) {
        const auto channel = hydrology::sampleRiver(planet, tri, u, filterMeters, coarseFace);
        if (channel.depthM > 0.0 && naturalBed + channel.depthM > column.ground) {
            column.riverLevel = naturalBed + channel.depthM;
            column.riverVelocity = channel.velocity;
        }
    }
    return column;
}

} // namespace derivean::terrain
