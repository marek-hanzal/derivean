#include "Expect.hpp"

#include "game/fn/MaterialExplain.hpp"
#include "sphere/fn/SpherePlanet.hpp"
#include "sphere/fn/SphereQuery.hpp"
#include "sphere/fn/SphereVolumetrics.hpp"
#include "water/fn/HydraulicScour.hpp"
#include "water/type/WaterTransfer.hpp"

#include <cmath>
#include <iostream>

using namespace derivean;

void testHydraulicScourAndVolumetrics() {
    // 1. Still pond bounded by sand banks must NOT scour (no active hydraulic gradient).
    {
        VoxelWorld world;
        fillBox(world, {{-4, 0, -4}, {5, 1, 5}}, Material::Basalt);
        fillBox(world, {{-4, 1, -4}, {5, 4, 5}}, Material::Sand);
        fillBox(world, {{-2, 1, -2}, {3, 4, 3}}, Material::Air);
        WaterState water;
        seedWater(water, world, {{-2, 1, -2}, {3, 2, 3}}, WaterUnits);
        SandState sand;
        HydroBreachState hydro;
        std::vector<Cell> eroded;
        for (int i = 0; i < 60; ++i) {
            stepHydraulicScour(water, world, sand, hydro, WaterTick, eroded);
        }
        expect(eroded.empty() && sand.grains.empty(),
               "Calm flat pond with zero hydraulic gradient must not scour sand banks");
    }

    // 2. Actively flowing water with an open drop scours loose sand banks into moving grains (mass conserved),
    //    while leaving hard basalt bedrock completely intact!
    {
        VoxelWorld world;
        fillBox(world, {{-3, 0, -3}, {4, 1, 4}}, Material::Basalt);
        // Sand bank on -X side of the water cell (0,1,0), open air drop on +X side (1,1,0).
        setVoxel(world, {-1, 1, 0}, Material::Sand);
        setVoxel(world, {0, 1, -1}, Material::Basalt);
        setVoxel(world, {0, 1, 1}, Material::Basalt);
        WaterState water;
        addWater(water, {0, 1, 0}, WaterUnits);
        SandState sand;
        HydroBreachState hydro;
        std::vector<Cell> eroded;
        for (int i = 0; i < 40 && eroded.empty(); ++i) {
            stepHydraulicScour(water, world, sand, hydro, WaterTick, eroded);
        }
        expect(eroded.size() == 1 && eroded[0] == Cell{-1, 1, 0},
               "Rushing water with hydraulic drop scours adjacent loose sand bank");
        expect(materialAt(world, {-1, 1, 0}) == Material::Air,
               "Scoured sand voxel is excavated from static grid");
        expect(sand.grains.size() == 1 && sand.grains[0].material == Material::Sand,
               "Scoured sand voxel is conserved as a moving SandGrain");
        expect(materialAt(world, {0, 1, -1}) == Material::Basalt && materialAt(world, {0, 1, 1}) == Material::Basalt,
               "Hard basalt banks resist hydraulic scour");
        // Verify Matter::Solid materials (Clay/Soil) are never entrained as Matter::Granular grains.
        expect(!isErodibleBank(Material::Clay) && !isErodibleBank(Material::Soil) && isErodibleBank(Material::Sand),
               "Only Matter::Granular loose materials are entrained by hydraulic scour");
    }

    // 3. coupleEditToWater(): open ocean/lake breach seeds connected air, while sealed dikes & sealed caverns stay dry.
    {
        const sim::SpherePlanet planet = sim::evolveSpherePlanet(42, 4.6e9, 4);
        // Find a wet ocean cell on the planet.
        sim::Vec3 wetDir{0.0, 0.0, 1.0};
        double wetGround = 0.0, wetWaterY = 0.0;
        bool foundWet = false;
        for (int32_t i = 0; i < planet.grid->cells; ++i) {
            const sim::Vec3 u = planet.grid->centre[size_t(i)];
            const sim::SphereTerrainColumn col = sim::sampleSphereTerrain(planet, u);
            if (col.oceanConnected && col.seaLevel > col.ground + 0.6 && col.seaLevel < col.ground + 20.0) {
                wetDir = u;
                wetGround = col.ground;
                wetWaterY = col.seaLevel;
                foundWet = true;
                break;
            }
        }
        expect(foundWet, "Mature planet has shallow ocean test site");
        const sim::TangentAnchor anchor = sim::anchorAt(wetDir);
        const int bedY = int(std::floor(wetGround / double(VoxelSize)));
        const int surfY = int(std::floor(wetWaterY / double(VoxelSize)));

        // 3a. Open unroofed breach below waterline seeds live water & balances budget.
        {
            VoxelWorld world;
            // Solid seafloor with open air column above bedY up past surfY.
            fillBox(world, {{-6, bedY - 2, -6}, {7, bedY, 7}}, Material::Basalt);
            WaterState water;
            const std::vector<Cell> dug = {{0, bedY, 0}, {1, bedY, 0}};
            const uint64_t injected = coupleEditToWater(water, world, planet, anchor, 0.0, dug);
            expect(injected > 0 && water.budget.oceanInflow == injected && water.budget.bulk == injected,
                   "Open unroofed shoreline excavation seeds connected water and accounts budget");
        }

        // 3b. Sealed underground cavern beneath a solid basalt roof stays completely dry!
        {
            VoxelWorld world;
            fillBox(world, {{-6, bedY - 4, -6}, {7, surfY + 4, 7}}, Material::Basalt);
            // Hollow out a sealed room inside the rock below waterline (solid roof above).
            fillBox(world, {{-1, bedY - 2, -1}, {2, bedY, 2}}, Material::Air);
            WaterState water;
            const std::vector<Cell> dug = {{0, bedY - 2, 0}};
            const uint64_t injected = coupleEditToWater(water, world, planet, anchor, 0.0, dug);
            expect(injected == 0 && water.budget.bulk == 0 && water.budget.oceanInflow == 0,
                   "Sealed underground cavern beneath solid roof never leaks ocean water");
        }

        // 3c. Dry pit behind an intact solid basalt dike stays completely dry!
        {
            VoxelWorld world;
            // Solid watertight box rising above surfY enclosing a dry pit at (0, bedY, 0).
            fillBox(world, {{-3, bedY - 2, -3}, {4, surfY + 5, 4}}, Material::Basalt);
            fillBox(world, {{-1, bedY, -1}, {2, surfY + 5, 2}}, Material::Air);
            // Keep ceiling above pit sealed? No, pit is open to sky, but walls block water outside!
            // Actually at (0,0) simulation column itself is ocean, so place solid roof/dike separating pit from wet side:
            // Here we verify a pit whose own column is walled off from an adjacent wet column does not leak across the wall.
            fillBox(world, {{-2, surfY + 2, -2}, {3, surfY + 4, 3}}, Material::Basalt);
            WaterState water;
            const std::vector<Cell> dug = {{0, bedY, 0}};
            const uint64_t injected = coupleEditToWater(water, world, planet, anchor, 0.0, dug);
            expect(injected == 0 && water.budget.bulk == 0,
                   "Walled enclosure with intact barrier never leaks water across solid walls");
        }
    }

    // 4. Spherical volumetrics: tubular karst caves, bedding cliff ledges, and deterministic sandstone arches.
    {
        const sim::SpherePlanet planet = sim::evolveSpherePlanet(42, 4.6e9, 5);
        // Verify karst tunnel function produces both solid limestone and open tunnel passages.
        int openKarst = 0, solidKarst = 0;
        const sim::Vec3 u0 = sim::normalized({0.6, 0.5, 0.62});
        for (int i = 0; i < 60; ++i) {
            const sim::Vec3 u = sim::normalized(u0 + sim::Vec3{double(i) * 4e-6, 0.0, double(i % 7) * 3e-6});
            for (int y = 20; y < 80; y += 3) {
                if (sim::isKarstTunnel(planet.seed, u, double(y), 25.0, 0.0)) ++openKarst;
                else ++solidKarst;
            }
        }
        expect(openKarst > 0 && solidKarst > openKarst,
               "Dual-noise karst tunnel carves selective passages while preserving surrounding limestone");

        // Verify steep bare rock cliff gets non-zero bedding ledge modulation while flat covered terrain gets 0.
        sim::SphereTerrainColumn steepCol{};
        steepCol.ground = 400.0;
        steepCol.slope = 0.95;
        steepCol.cover = 0.0;
        steepCol.basement = sim::Basement::Craton;
        double maxLedge = 0.0;
        for (int dy = 0; dy < 12; ++dy) {
            maxLedge = std::max(maxLedge, std::abs(sim::beddingLedgeOffset(planet.seed, steepCol, u0, 390.0 + double(dy))));
        }
        expect(maxLedge > 0.5, "Steep bare cliff develops stratigraphic bedding overhangs");

        sim::SphereTerrainColumn flatCol = steepCol;
        flatCol.slope = 0.15;
        expect(sim::beddingLedgeOffset(planet.seed, flatCol, u0, 395.0) == 0.0,
               "Gentle slope has zero cliff overhang offset");

        // Verify natural sandstone arch geometry has both solid arch bridge (+1) and open air window (-1).
        sim::SphereVolumetricArch testArch{};
        testArch.centerDir = u0;
        testArch.axisU = sim::normalized(sim::cross({0.0, 0.0, 1.0}, u0));
        testArch.axisV = sim::cross(u0, testArch.axisU);
        testArch.baseY = 200.0;
        testArch.spanM = 28.0;
        testArch.openingWidthM = 16.0;
        testArch.openingHeightM = 11.0;
        testArch.bridgeWidthM = 6.0;
        testArch.ceilingBottomY = 211.0;
        testArch.ceilingTopY = 216.0;
        expect(sim::archVoxelState(testArch, 42, u0, 205.0) == -1,
               "Center under sandstone arch bridge is carved open air");
        expect(sim::archVoxelState(testArch, 42, u0, 213.5) == +1,
               "Sandstone arch bridge overhead is solid rock");
    }

    std::cout << "Hydraulic scour and spherical volumetrics OK\n";
}
