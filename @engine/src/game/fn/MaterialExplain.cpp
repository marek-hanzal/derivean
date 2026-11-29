#include "game/fn/MaterialExplain.hpp"

#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SphereVolumetrics.hpp"
#include "voxel/constant/Materials.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean {
namespace {

const char* basementLabel(sim::Basement b) {
    switch (b) {
        case sim::Basement::Primordial: return "Primordial Crust";
        case sim::Basement::Oceanic:    return "Oceanic Crust";
        case sim::Basement::Craton:     return "Continental Craton";
        case sim::Basement::Orogen:     return "Orogenic Belt";
        case sim::Basement::Arc:        return "Volcanic Arc";
    }
    return "Continental Crust";
}

const char* lithologyClassOf(Material m) {
    switch (m) {
        case Material::Sandstone:
        case Material::Limestone:
        case Material::Shale:
        case Material::Chalk:
        case Material::Conglomerate:
        case Material::Mudstone:
        case Material::RockSalt:
        case Material::Coal:
        case Material::IronFormation:
        case Material::Travertine:
        case Material::Sinter:
            return "Sedimentary";
        case Material::Basalt:
        case Material::Andesite:
        case Material::Tuff:
        case Material::PillowLava:
        case Material::Ignimbrite:
        case Material::Hyaloclastite:
        case Material::LapilliTuff:
        case Material::Kimberlite:
            return "Volcanic / Igneous";
        case Material::Granite:
        case Material::Gneiss:
        case Material::Schist:
        case Material::Quartzite:
        case Material::Marble:
        case Material::Bedrock:
        case Material::OreVein:
            return "Plutonic / Metamorphic";
        case Material::Peridotite:
        case Material::Magma:
            return "Mantle / Molten";
        case Material::Sand:
        case Material::Silt:
        case Material::Clay:
        case Material::Soil:
        case Material::Gravel:
        case Material::Scree:
        case Material::Till:
        case Material::Regolith:
            return "Loose Sediment";
        case Material::Snow:
        case Material::Ice:
            return "Cryogenic";
        case Material::Moss:
        case Material::Timber:
        case Material::Leaf:
            return "Organic Cover";
        case Material::Water:
            return "Liquid";
        case Material::Air:
            return "Atmosphere";
        case Material::Count:
            return "Rock";
    }
    return "Rock";
}

std::string buildExplanation(Material mat, const sim::SphereTerrainColumn& col, const sim::SphereSample& s,
                             double ageMa, bool hasOcean, bool nearArch) {
    const double relSea = hasOcean ? (col.ground - col.seaLevel) : col.ground;
    const double tempC = col.temperatureK - 273.15;
    char buf[320];

    if (mat == Material::Peridotite) {
        std::snprintf(buf, sizeof(buf),
                      "Ultramafic upper-mantle rock exposed at the brittle-ductile dig floor (%.0f m depth, geotherm %.0f C/km).",
                      col.digFloor, col.geotherm * 1000.0);
        return buf;
    }
    if (mat == Material::Magma || col.basement == sim::Basement::Primordial) {
        std::snprintf(buf, sizeof(buf),
                      "Young primordial crust at %.0f Ma with high heat flux (%.0f C/km); incandescent magma and thin quenching basalt lid dominate before full ocean cooling.",
                      ageMa, col.geotherm * 1000.0);
        return buf;
    }
    if (mat == Material::OreVein) {
        return "Deep hydrothermal ore vein precipitated along crustal fractures below 165 m stratigraphic depth.";
    }
    if (mat == Material::Sandstone) {
        if (nearArch) {
            return "Cross-bedded cratonic sandstone sculpted by differential weathering and jointing into a natural volumetric rock arch.";
        }
        return "Layered cratonic sandstone bed tilted by regional folding; forms steep resistant ledges and cliffs where bare rock is exposed.";
    }
    if (mat == Material::Limestone) {
        return "Soluble marine carbonate strata on continental crust; meteoric groundwater dissolves interconnected karst cave tunnels along bedding.";
    }
    if (mat == Material::Chalk) {
        return "Fine marine chalk band exposed along a steep wave-cut coastal cliff face above sea level.";
    }
    if (mat == Material::Shale) {
        return "Fine-grained compacted mudstone/shale layer interbedded beneath stronger sandstone and limestone strata.";
    }
    if (mat == Material::Tuff || mat == Material::Andesite) {
        return "Explosive volcanic arc strata built above a convergent subduction zone by rising arc magmatism.";
    }
    if (mat == Material::PillowLava || mat == Material::Basalt) {
        if (s.divergence > 5e-10) {
            return "Mafic basaltic crust erupted along an active divergent rift or spreading ridge.";
        }
        return "Dense mafic basaltic rock from volcanic outpouring or oceanic crust.";
    }
    if (mat == Material::Gneiss || mat == Material::Granite || mat == Material::Quartzite || mat == Material::Schist) {
        return "Exhumed crystalline core of a thickened orogenic mountain belt forged by tectonic collision and deep metamorphism.";
    }
    if (mat == Material::Snow || mat == Material::Ice) {
        std::snprintf(buf, sizeof(buf),
                      "Cryogenic %s maintained by cold local mean climate (%.1f C) at %.0f m above sea level where slopes can hold accumulation.",
                      mat == Material::Ice ? "perennial glacier ice" : "snow cover", tempC, relSea);
        return buf;
    }
    if (mat == Material::Sand) {
        if (col.oceanConnected && std::abs(relSea) < 18.0) {
            return "Wave-sorted coastal beach and nearshore sand accumulated along gentle shoreline slopes.";
        }
        if (!col.oceanConnected && relSea < -12.0) {
            return "Arid landlocked endorheic basin floor below global sea level blanketed by wind-worked sand.";
        }
        return "Arid aeolian sand cover shaped by wind transport in a low-precipitation continental climate.";
    }
    if (mat == Material::Silt) {
        return "Fine marine silt settled in deeper coastal shelf water below wave-agitated beach sands.";
    }
    if (mat == Material::Gravel || mat == Material::Till) {
        return "Coarse alpine gravel and glacial till shed from steep high-elevation slopes above the treeline.";
    }
    if (mat == Material::Regolith) {
        return "Weathered mechanical regolith mantling dry, sloping rocky terrain with sparse moisture.";
    }
    if (mat == Material::Moss) {
        return "Humid moss and organic mat thriving in high-precipitation valley floors and wet temperate uplands.";
    }
    if (mat == Material::Soil) {
        return "Weathered surface soil overlying continental bedrock on gentle vegetated slopes.";
    }
    return "Simulated planetary crustal material shaped by tectonics, stratigraphy, and surface weathering.";
}

} // namespace

GeologyReport explainPointGeology(const sim::SpherePlanet& planet, const sim::TangentAnchor& anchor,
                                  Position localPoint, std::optional<Target> target,
                                  Material underfootMaterial) {
    Position queryPos = localPoint;
    if (target) {
        queryPos = {
            (double(target->voxel.x) + 0.5) * double(VoxelSize),
            (double(target->voxel.y) + 0.5) * double(VoxelSize),
            (double(target->voxel.z) + 0.5) * double(VoxelSize),
        };
    }

    const sim::Vec3 u = sim::normalized(
        anchor.up * anchor.radius + anchor.east * queryPos[0] + anchor.south * queryPos[2]);
    const sim::SphereTerrainColumn col = sim::sampleSphereTerrain(planet, u);
    const sim::TriangleSample tri = sim::locateTriangle(*planet.grid, u, -1);
    sim::SphereSample s{};
    s.latitude = std::asin(std::clamp(u.z, -1.0, 1.0));
    s.longitude = std::atan2(u.y, u.x);
    s.plateVelocity = planet.velocity[size_t(tri.v[0])];
    s.divergence = sim::sampleField(planet.divergence, tri);

    const bool aimed = target.has_value() && target->material != Material::Air;
    const Material mat = aimed ? target->material
                       : (underfootMaterial != Material::Air ? underfootMaterial : col.surface);
    const double radToDeg = 180.0 / std::numbers::pi;
    const double ageMa = planet.time * 1e-6;
    const bool hasOcean = planet.surfaceWater > 0.0 && col.seaLevel > -50000.0;
    const bool nearArch = sim::findNearestSphereArch(planet, u, 48.0).has_value();

    GeologyReport r{};
    r.material = mat;
    r.materialName = std::string(materialInfo(mat).name);
    r.lithologyClass = lithologyClassOf(mat);
    r.bedrockName = basementLabel(col.basement);
    r.tectonicRegime = s.divergence > 5e-10 ? "Divergent Ridge / Rift"
                     : (s.divergence < -5e-10 ? "Subduction / Orogeny" : "Plate Interior");
    r.whyHere = buildExplanation(mat, col, s, ageMa, hasOcean, nearArch);
    r.latDeg = s.latitude * radToDeg;
    r.lonDeg = s.longitude * radToDeg;
    const double elevBase = aimed ? queryPos[1] : col.ground;
    r.elevationAslM = hasOcean ? (elevBase - col.seaLevel) : elevBase;
    r.slopeDeg = std::atan(col.slope) * radToDeg;
    r.geothermCPerKm = col.geotherm * 1000.0;
    r.digFloorM = col.digFloor;
    r.plateSpeedCmYr = sim::length(s.plateVelocity) * 100.0;
    r.planetAgeMa = ageMa;
    r.hasOcean = hasOcean;
    r.nearArch = nearArch;
    r.aimedAtVoxel = aimed;
    return r;
}

GeologyReport explainPointGeology(const sim::SphereWorld& world, const sim::TangentAnchor& anchor,
                                  Position localPoint, std::optional<Target> target,
                                  Material underfootMaterial) {
    return explainPointGeology(world.planet, anchor, localPoint, target, underfootMaterial);
}

} // namespace derivean
