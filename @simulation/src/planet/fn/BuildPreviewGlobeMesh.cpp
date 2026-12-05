#include "planet/fn/GlobeMeshInternal.hpp"

#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "material/constant/Materials.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/MagmaComposition.hpp"
#include "terrain/fn/StratigraphicQuery.hpp"
#include "terrain/fn/Terrain.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::planet {
namespace {

inline std::array<float, 3> unpackRgb(uint32_t rgb) noexcept {
    constexpr float Inv255 = 1.0f / 255.0f;
    return {
        float((rgb >> 16) & 0xffu) * Inv255,
        float((rgb >> 8) & 0xffu) * Inv255,
        float(rgb & 0xffu) * Inv255,
    };
}

} // namespace

GlobeMeshData buildPreviewGlobeMesh(const Planet& planet, core::Workers* workers) {
    if (!planet.grid || planet.grid->cells <= 0) return {};
    const grid::IcoGrid& grid = *planet.grid;
    const auto topoPtr = cachedGlobeTopology(grid, 0);
    const GlobeTopology& topo = *topoPtr;
    const auto& verts = topo.verts;
    const size_t n = verts.size();

    GlobeMeshData mesh;
    mesh.radius = geometry::PlanetRadius;
    mesh.seaLevel = planet.ocean.seaLevel;
    mesh.surfaceKelvin = planet.climate.surfaceKelvin;
    mesh.positions.resize(n * 3);
    mesh.normals.resize(n * 3);
    mesh.elevations.resize(n);
    mesh.waterLevel.resize(n);
    mesh.crust.resize(n);
    mesh.tectonics.resize(n * 3);
    mesh.meltShare.resize(n);
    mesh.diagnostics.resize(n * 4);
    mesh.oceanFlow.assign(n * 4, 0.0f);
    mesh.colors.resize(n * 3);
    mesh.indices = topo.indices;

    std::vector<float> fineValley(n, 0.0f);
    std::vector<float> fineRidge(n, 0.0f);

    const bool hasElev = planet.topography.elevation.size() == n;
    const bool hasGrad = planet.topography.macroGrad.size() == n;
    const bool hasCurv = planet.topography.curvature.size() == n;
    const bool hasFelsic = planet.crust.felsic.size() == n;
    const bool hasBasalt = planet.crust.basalt.size() == n;
    const bool hasSed = planet.crust.sediment.size() == n;
    const bool hasBSed = planet.crust.basaltSediment.size() == n;
    const bool hasMagma = planet.crust.magmaShare.size() == n;
    const bool hasMagmatic = planet.crust.magmaticCrust.size() == n;
    const bool hasBasement = planet.crust.basement.size() == n;
    const bool hasSolidLid = planet.lid.solidLid.size() == n;
    const bool hasDiv = planet.lid.divergence.size() == n;
    const bool hasShear = planet.lid.shearRate.size() == n;
    const bool hasTemp = planet.climate.temperature.size() == n;
    const bool hasPrec = planet.climate.precipitation.size() == n;
    const bool hasFresh = planet.hydrology.freshwaterLevel.size() == n;
    const bool hasIce = planet.ice.thicknessM.size() == n;
    const bool hasFabric = planet.tectonics.fabric.cells.size() == n;
    const bool hasSst = planet.ocean.seaSurfaceTemp.size() == n;
    const bool hasCurrent = planet.ocean.oceanCurrent.size() == n;
    const bool hasSeaIce = planet.ocean.seaIce.size() == n;
    const bool hasUpwelling = planet.ocean.oceanUpwelling.size() == n;
    const bool hasMarineWater = planet.ocean.surfaceWater > 0.0;
    const bool hasOceanDatum = hasMarineWater && planet.ocean.seaLevel > -50000.0;
    const bool hasOceanWet = planet.ocean.oceanWet.size() == n;
    const bool hasMarinePool = planet.ocean.marinePoolLevel.size() == n;

    const std::array<float, 3> snowRgb = unpackRgb(material::definitionOf(material::Material::Snow).color);
    const std::array<float, 3> meltRgb = unpackRgb(material::definitionOf(material::Material::Magma).color);
    constexpr double RefCurvatureSpanM = geometry::PlanetRadius * (std::numbers::pi / 180.0);
    constexpr double RefSpanSq = RefCurvatureSpanM * RefCurvatureSpanM;
    constexpr double InvFusionJ = 1.0 / (petrology::BasaltDensity * petrology::SilicateFusionJkg);
    constexpr double SedFilling = petrology::SedimentDensity / (0.5 * (petrology::BasaltDensity + petrology::FelsicDensity));

    const auto fillRange = [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t i = size_t(idx);
            const geometry::Vec3 u = verts[i];
            const double invArea = grid.area[i] > 0.0 ? (1.0 / grid.area[i]) : 0.0;

            const double magmaShare = hasMagma ? double(planet.crust.magmaShare[i]) : 0.0;
            const double lidM = hasSolidLid ? double(planet.lid.solidLid[i]) : planet.state.lithosphereM;
            const bool primordial = magmaShare > 0.35 || (magmaShare > 0.0 && lidM <= 0.0);

            double lavaVol = 0.0;
            double lavaEnthalpy = 0.0;
            if (hasMagmatic) {
                const auto& lava = planet.crust.magmaticCrust[i].lava;
                lavaVol = lava.volume;
                lavaEnthalpy = lava.enthalpy;
            }

            const double bedElev = hasElev ? double(planet.topography.elevation[i]) : 0.0;
            const double iceM = (!primordial && lavaVol <= 0.0 && hasIce)
                ? std::max(0.0, double(planet.ice.thicknessM[i]))
                : 0.0;
            const double elev = bedElev + iceM;

            double marineHead = ocean::DryWaterLevel;
            if (hasMarineWater) {
                if (planet.ocean.seaLevel > elev && (!hasOceanWet || planet.ocean.oceanWet[i])) {
                    marineHead = planet.ocean.seaLevel;
                } else if (hasMarinePool && planet.ocean.marinePoolLevel[i] > elev) {
                    marineHead = planet.ocean.marinePoolLevel[i];
                }
            }
            const bool marineSample = marineHead != ocean::DryWaterLevel;
            const double freshHead = (hasMarineWater && hasFresh && planet.hydrology.freshwaterLevel[i] > elev)
                ? planet.hydrology.freshwaterLevel[i]
                : ocean::DryWaterLevel;
            const double water = std::max(marineHead, freshHead);

            mesh.positions[i * 3 + 0] = float(u.x);
            mesh.positions[i * 3 + 1] = float(u.y);
            mesh.positions[i * 3 + 2] = float(u.z);
            mesh.elevations[i] = float(elev);
            mesh.waterLevel[i] = float(water);

            const double hf = hasFelsic ? (planet.crust.felsic[i] * invArea) : 0.0;
            mesh.crust[i] = float(hf);

            const double divergence = hasDiv ? double(planet.lid.divergence[i]) : 0.0;
            const double shear = hasShear ? double(planet.lid.shearRate[i]) : 0.0;
            mesh.tectonics[i * 3 + 0] = float(std::max(0.0, -divergence) * 1.0e8);
            mesh.tectonics[i * 3 + 1] = float(std::max(0.0, divergence) * 1.0e8);
            mesh.tectonics[i * 3 + 2] = float(std::max(0.0, shear - 0.5 * std::abs(divergence)) * 1.0e8);

            const geometry::Vec3 grad = hasGrad ? planet.topography.macroGrad[i] : geometry::Vec3{};
            const double slope = length(grad - u * dot(grad, u));
            if (hasCurv) {
                const double curvRelief = double(planet.topography.curvature[i]) * RefSpanSq;
                fineValley[i] = float(std::clamp(curvRelief / 1300.0, 0.0, 1.0));
                fineRidge[i] = float(std::clamp(-curvRelief / 1300.0, 0.0, 1.0));
            }

            double lavaCover = 0.0;
            if (lavaVol > 0.0) {
                const double cellSpan = std::sqrt(std::max(1.0, grid.area[i]));
                const double relief = std::max(1.0, slope * cellSpan);
                const double moltenVolume = std::min(lavaVol, lavaEnthalpy * InvFusionJ);
                lavaCover = std::clamp((moltenVolume * invArea) / relief, 0.0, 1.0);
            }
            const float magma = float(std::clamp(std::max(lavaCover, magmaShare), 0.0, 1.0));
            mesh.meltShare[i] = magma;

            petrology::Basement base = hasBasement ? planet.crust.basement[i] : petrology::Basement::Oceanic;
            if (primordial) base = petrology::Basement::Primordial;
            else if (base == petrology::Basement::Primordial) base = petrology::Basement::Oceanic;

            material::Material bedrock = material::Material::Peridotite;
            if (primordial) {
                const double silica = petrology::primordialMeltSilica(planet.primitiveSilicaMassFraction, magmaShare);
                bedrock = petrology::volcanicRock(silica);
            } else if (hf > 0.0) {
                bedrock = (base == petrology::Basement::Orogen) ? material::Material::Gneiss : material::Material::Granite;
            } else if (hasBasalt && planet.crust.basalt[i] > 0.0) {
                bedrock = material::Material::Basalt;
            }

            material::Material surface = bedrock;
            double coverM = 0.0;
            if (iceM > 0.0) {
                surface = material::Material::Ice;
                coverM = iceM;
            } else if (!primordial) {
                const double sedM = (hasSed ? planet.crust.sediment[i] : 0.0) * invArea;
                const double bSedM = (hasBSed ? planet.crust.basaltSediment[i] : 0.0) * invArea;
                coverM = sedM + bSedM;
                if (coverM > 0.0) {
                    surface = (base == petrology::Basement::Oceanic && slope < 0.04)
                        ? material::Material::Silt : material::Material::Gravel;
                } else if (hasFabric && planet.tectonics.fabric.cells[i].strataCount > 0) {
                    const auto& cellFabric = planet.tectonics.fabric.cells[i];
                    surface = terrain::stratigraphicMaterialOf(cellFabric.strata[size_t(cellFabric.strataCount - 1)]);
                }
            }

            const auto& matDef = material::definitionOf(surface);
            const std::array<float, 3> coverRgb = unpackRgb(matDef.color);
            std::array<float, 3> rockRgb = coverRgb;
            float coverage = 1.0f;
            if ((surface == material::Material::Gravel || surface == material::Material::Silt) && coverM > 0.0) {
                const double thickness = 1.5 * SedFilling * coverM / matDef.grainSize;
                const double slopeExpose = core::approx::exp(-slope / 0.030);
                coverage = float(-core::approx::expm1(-thickness) * slopeExpose);
                if (coverage < 1.0f) rockRgb = unpackRgb(material::definitionOf(bedrock).color);
            }

            const double airTempK = hasTemp ? double(planet.climate.temperature[i]) : planet.climate.surfaceKelvin;
            const double prec = hasPrec ? double(planet.climate.precipitation[i]) : 0.0;
            const double aboveSea = hasOceanDatum ? (elev - planet.ocean.seaLevel) : 0.0;
            const float snow = (!marineSample && magma < 0.1f)
                ? float(terrain::snowCover(airTempK, aboveSea, slope, prec))
                : 0.0f;

            for (int c = 0; c < 3; ++c) {
                const float dryColor = std::fma(coverage, coverRgb[c] - rockRgb[c], rockRgb[c]);
                const float solidColor = std::fma(snow, snowRgb[c] - dryColor, dryColor);
                mesh.colors[i * 3 + c] = std::fma(magma, meltRgb[c] - solidColor, solidColor);
            }

            const double temp = (marineSample && hasSst) ? double(planet.ocean.seaSurfaceTemp[i]) : airTempK;
            mesh.diagnostics[i * 4 + 0] = float(slope);
            mesh.diagnostics[i * 4 + 2] = float(temp - 273.15);
            mesh.diagnostics[i * 4 + 3] = float(prec);

            if (marineSample) {
                const geometry::SurfaceFrame frame = geometry::geographicFrame(u);
                const geometry::Vec3 cur = hasCurrent ? planet.ocean.oceanCurrent[i] : geometry::Vec3{};
                const double ice = hasSeaIce ? std::clamp(double(planet.ocean.seaIce[i]), 0.0, 1.0) : 0.0;
                const double upw = hasUpwelling ? double(planet.ocean.oceanUpwelling[i]) * 86400.0 : 0.0;
                mesh.oceanFlow[i * 4 + 0] = float(dot(cur, frame.first));
                mesh.oceanFlow[i * 4 + 1] = float(dot(cur, frame.second));
                mesh.oceanFlow[i * 4 + 2] = float(ice);
                mesh.oceanFlow[i * 4 + 3] = float(upw);
            }
        }
    };

    if (workers && int(n) >= 2048) workers->parallelFor(int(n), fillRange, 2048);
    else fillRange(0, int(n));

    computeGlobeNormalsAndTpi(mesh, topo, fineValley, fineRidge, workers);
    return mesh;
}

} // namespace derivean::planet
