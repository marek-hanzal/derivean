// Covers volcanic ground from material sampling and meshing to native terrain
// refresh, collision and persistence across anchors (285 lines).
#include "planet/fn/SurfaceContext.hpp"
#include "Expect.hpp"
#include "terrain/fn/Terrain.hpp"
#include "game/type/Game.hpp"
#include "game/type/WorldProjection.hpp"
#include "particles/type/VoxelContact.hpp"
#include "planet/fn/Planet.hpp"
#include "volcanism/fn/VolcanicDeposit.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <chrono>
#include <thread>

using namespace derivean;

namespace {

bool hasMaterial(const FaceMesh& faces, Material material) {
    for (size_t i = 7; i < faces.size(); i += FaceWords)
        if (unpackFaceMaterial(faces[i]) == material) return true;
    return false;
}

template<typename Condition>
void advanceUntil(Game& game, Condition condition, const char* message) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(8);
    do {
        if (condition(advance(game, {}))) return;
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    } while (std::chrono::steady_clock::now() < deadline);
    expect(false, message);
}

void moltenRockKeepsItsLithology() {
    const Material moltenBasalt = material::moltenMaterial(Material::Basalt);
    const Material moltenPeridotite = material::moltenMaterial(Material::Peridotite);
    const Bounds inner{{0, 0, 0}, {3, 1, 1}};
    Voxels samples(inner.padded(1));
    samples[{0, 0, 0}] = moltenBasalt;
    samples[{1, 0, 0}] = moltenPeridotite;
    samples[{2, 0, 0}] = Material::Peridotite;
    const FaceMesh faces = meshFaces(samples, inner);
    expect(moltenBasalt != moltenPeridotite && material::voxelLithology(moltenPeridotite) == Material::Peridotite &&
               materialInfo(moltenPeridotite).matter == Matter::Liquid,
           "Melting changes the voxel phase and retains its source lithology");
    expect(hasMaterial(faces, moltenBasalt) && hasMaterial(faces, moltenPeridotite),
           "The voxel mesher keeps the phase and both lithologies in the face material byte");
    const auto solids = mergeSolids(samples);
    expect(solids.size() == 1 && solids.front().min == Cell{2, 0, 0},
           "Only solidified rock enters the Jolt terrain mesh");

    const auto primordial = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    bool visible = false;
    for (const geometry::Vec3 dir : primordial.grid->centre) {
        const Material surface = terrain::sampleTerrain(planet::planetTerrainContext(primordial), dir).surface;
        if (!material::voxelIsMolten(surface)) continue;
        const auto horizon = buildCubes(primordial, geometry::anchorAt(dir), {FinestCubes, 0, 0});
        for (const CubeChunk& chunk : horizon.chunks) {
            for (size_t i = 0; i < chunk.faces.size(); i += FaceWords) {
                if (chunk.faces[i] == 1 && chunk.faces[i + 1] > 0 && unpackFaceMaterial(chunk.faces[i + 7]) == surface)
                    visible = surface != Material::Magma;
            }
        }
        if (visible) break;
    }
    expect(visible, "A native Hadean horizon cube preserves the sampled molten source on its visible top");
}

void horizonSamplesGeologicalLavaThickness() {
    auto planet = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(1, 1, 3));
    const auto& grid = *planet.grid;
    planet.climate.surfaceKelvin = 250.0;
    planet.ocean.surfaceWater = 0.0;
    planet.ocean.seaLevel = ocean::DryWaterLevel;
    std::fill(planet.topography.elevation.begin(), planet.topography.elevation.end(), 0.0f);
    std::fill(planet.climate.temperature.begin(), planet.climate.temperature.end(), 250.0f);
    std::fill(planet.crust.basement.begin(), planet.crust.basement.end(), petrology::Basement::Oceanic);
    std::fill(planet.crust.magmaShare.begin(), planet.crust.magmaShare.end(), 0.0f);
    planet.crust.magmaticCrust.resize(size_t(grid.cells));
    for (int i = 0; i < grid.cells; ++i) planet.crust.basalt[i] = 1000.0 * grid.area[i];

    constexpr int level = CoarsestCubes;
    constexpr double footprint = yEdgeOf(level);
    const auto anchor = geometry::anchorAt(grid.centre.front());
    const auto setLava = [&](double metres) {
        for (int i = 0; i < grid.cells; ++i) planet.crust.magmaticCrust[i].lava.volume = metres * grid.area[i];
    };
    const Material lava = material::moltenMaterial(Material::Basalt);
    const auto checkHorizon = [&](bool mixed) {
        bool coldBasalt = false, exposedLava = false;
        const auto horizon = buildCubes(planet, anchor, {level, 0, 0});
        for (const auto& chunk : horizon.chunks) {
            for (size_t i = 0; i < chunk.faces.size(); i += FaceWords) {
                const int16_t word = chunk.faces[i + 7];
                const auto material = unpackFaceMaterial(word);
                const bool top = chunk.faces[i] == 1 && chunk.faces[i + 1] > 0;
                if (material == Material::Basalt) {
                    expect(word == packMaterialThermal(Material::Basalt),
                           "Geological lava does not heat a neighboring solid horizon cube as primordial crust");
                    coldBasalt |= top;
                }
                if (material == lava && top) {
                    expect(word != packMaterialThermal(lava), "A filled horizon lava cube keeps its heat");
                    exposedLava = true;
                }
            }
        }
        expect(coldBasalt && exposedLava == mixed, "A far cube represents the dominant material in its occupied height");
    };

    setLava(0.01);
    const auto exact = terrain::sampleTerrain(planet::planetTerrainContext(planet), anchor.up);
    expect(exact.surface == lava &&
               terrain::solidAt(exact, anchor.up, exact.ground - 0.005) == lava,
           "The centimeter geological film remains present in exact surface and point queries");
    checkHorizon(false);

    setLava(0.5 * footprint);
    const double ramp = 2.0 * footprint * anchor.radius / (CubeSide * edgeOf(level));
    for (int i = 0; i < grid.cells; ++i) planet.topography.elevation[i] = float(ramp * geometry::dot(grid.centre[i], anchor.east));
    checkHorizon(true);
}

void terrainInvalidationIsLocal() {
    const TerrainRegion footprint{-1.0, 8.0, -1.0, 8.0};
    const Cell center{}, outside{300, 0, 300};
    TerrainStream stream;
    stream.columns[center].resolved = true;
    stream.columns[outside].resolved = true;
    invalidateTerrain(stream, std::span(&footprint, 1));
    expect(stream.columns.at(center).dirty && !stream.columns.at(outside).dirty,
           "A volcanic terrain refresh touches the footprint and its mesh halo only");

    FarCubes far;
    CubeLevel& level = far.levels.front();
    level.slots[center].shown.push_back(7);
    level.slots[outside].shown.push_back(9);
    invalidateCubes(far, std::span(&footprint, 1));
    expect(level.slots.at(center).dirty && !level.slots.at(outside).dirty && level.todo.size() == 1 &&
               level.slots.at(center).shown.front() == 7,
           "The affected far mesh remains shown until its replacement is generated");
}

void depositedGroundRefreshesPhysics() {
    PlanetOptions options{};
    options.cubeReach = 64;
    Game game(options);
    game.nature.sphere.geoSites.clear();
    // This fixture owns its own deposit page. Exclude the natural currents still alive
    // after the world's atmospheric spin-up, whose indices refer to a different snapshot.
    game.nature.sphere.volcanicFlows = {};
    game.nature.sphere.volcanicFlows.initialized = true;
    game.nature.sphere.volcanicFlows.solvedSeconds = game.calendar.seconds;
    game.nature.sphere.planet.volcanicDeposits.reset();
    game.nature.publishPlanetSnapshot();
    Command jump;
    jump.calendarTarget = game.calendar.seconds + 120.25;
    const Frame landed = advance(game, jump);
    expect(landed.timeJumped && landed.calendar.seconds == *jump.calendarTarget && landed.volcanicFlowsReady,
           "An exact forward calendar jump is ready at a fractional flow timestep");

    const Cell seat = cellAt(game.physics.feet());
    const Cell side = seat + Cell{1, 0, 0};
    const Cell other = seat + Cell{2, 0, 0};
    const auto ray = [&] { return game.physics.aimContact({0.0, -1.0, 0.0}, 12.0f); };
    const auto surface = [&](Cell p) { return coverSurface(game, p.x, p.z); };
    constexpr int cellsPerCubeChunk = CubeSide * (1 << FinestCubes);
    const Cell cubeKey{floorDiv(seat.x, cellsPerCubeChunk), 0, floorDiv(seat.z, cellsPerCubeChunk)};
    advanceUntil(game, [&](const Frame&) {
        const auto& slots = game.cubes.levels.front().slots;
        const auto shown = slots.find(cubeKey);
        return surface(seat) && surface(side) && surface(other) && ray() && shown != slots.end() && !shown->second.shown.empty();
    }, "The volcanic floor fixture must start with native voxels and a Jolt terrain body");
    const Cell initialTop = *surface(seat);
    const Cell cut = *surface(side);
    const Cell laterClay = *surface(other);
    const auto heightBefore = ray()->first[1];
    const uint64_t epoch = game.anchorEpoch;
    const geometry::TangentAnchor anchor = game.anchor;
    const Cell placed = initialTop + Cell{0, 1, 0};
    setVoxel(game.world, initialTop, Material::Clay);
    setVoxel(game.world, cut, Material::Air);
    setVoxel(game.world, laterClay, Material::Air);
    const Cell changed[]{initialTop, cut, laterClay};
    markTerrainChanged(game, changed);

    auto deposited = std::make_shared<volcanism::VolcanicDepositSnapshot>();
    deposited->revision = 1;
    auto region = std::make_shared<volcanism::VolcanicDepositRegion>();
    region->anchor = anchor;
    auto& deposit = volcanism::editVolcanicDepositCell(*region, volcanism::volcanicFlowCell(0, 0));
    deposit.lavaM = 2.5f;
    deposit.lavaMaterial = Material::Basalt;
    deposit.surfaceMaterial = Material::Basalt;
    deposit.contactSeconds = 1000.0f;
    deposit.peakContactK = 1100.0f;
    auto& ignimbrite = volcanism::editVolcanicDepositCell(*region, volcanism::volcanicFlowCell(1, 0));
    ignimbrite.pyroclastM = 1.25f;
    ignimbrite.pyroclastMaterial = Material::Ignimbrite;
    ignimbrite.surfaceMaterial = Material::Ignimbrite;
    deposited->regions.push_back(std::move(region));
    game.nature.sphere.volcanicFlows.deposits = deposited;
    game.nature.sphere.planet.volcanicDeposits = deposited;
    game.groundFlows.pending.push_back({anchor.up, 68.0});

    const Cell key = chunkOf(initialTop);
    bool seenNear = false, seenFar = false;
    const auto observe = [&](const Frame& frame) {
        for (const ChunkMesh& chunk : frame.chunks)
            seenNear |= hasMaterial(chunk.faces, Material::Basalt) && chunk.key.x == key.x && chunk.key.z == key.z;
        for (const CubeChunk& chunk : frame.cubes.added)
            seenFar |= chunk.level == FinestCubes && chunk.at.x == cubeKey.x && chunk.at.z == cubeKey.z &&
                       hasMaterial(chunk.faces, Material::Basalt);
    };
    advanceUntil(game, [&](const Frame& frame) {
        observe(frame);
        return game.stream.columns.at({key.x, 0, key.z}).refreshing;
    }, "A deposited field queues an asynchronous replacement while the previous voxel column is still loaded");
    expect(materialAt(game.world, placed) == Material::Air, "The original column remains usable while its refresh is pending");
    setVoxel(game.world, placed, Material::Clay);
    markTerrainChanged(game, std::span(&placed, 1));
    const uint64_t editSequence = game.worldEditSeq;
    expect(game.worldEdits.at(game.localEditKeys.at(placed).back()).priorContact == 1000.0f,
           "A placement while geometry rebuilds remembers the actual thermal dose already accumulated");

    auto warmed = std::make_shared<volcanism::VolcanicDepositSnapshot>(*deposited);
    auto warmedRegion = std::make_shared<volcanism::VolcanicDepositRegion>(*deposited->regions.front());
    volcanism::editVolcanicDepositCell(*warmedRegion, volcanism::volcanicFlowCell(0, 0)).contactSeconds = 32000.0f;
    warmed->regions.front() = std::move(warmedRegion);
    ++warmed->revision;
    game.nature.sphere.volcanicFlows.deposits = warmed;
    game.nature.sphere.planet.volcanicDeposits = warmed;
    game.groundFlows.pending.push_back({anchor.up, 68.0});

    advanceUntil(game, [&](const Frame& frame) {
        observe(frame);
        const auto contact = ray();
        return seenNear && seenFar && contact && contact->first[1] > heightBefore + 2.0 &&
               materialAt(game.world, initialTop) == Material::BakedEarth &&
               materialAt(game.world, placed) == Material::BakedEarth;
    }, "Cooled lava raises the native and far mesh and Jolt collider, and bakes edited clay beneath the flow");
    expect(game.anchorEpoch == epoch && game.worldEditSeq == editSequence && materialAt(game.world, cut) == Material::Air,
           "Local lava refresh preserves the active anchor, excavation and explicit edit journal");

    // A calendar waypoint can still be unresolved when a player acts. Once the solver reaches
    // it, the new clay receives none of the contact that accumulated before it was placed.
    game.nature.sphere.volcanicFlows.solvedSeconds -= 60.0;
    game.groundFlows.solverReady = false;
    setVoxel(game.world, laterClay, Material::Clay);
    markTerrainChanged(game, std::span(&laterClay, 1));
    const auto clayKey = game.localEditKeys.at(laterClay).back();
    expect(game.worldEdits.at(clayKey).priorContact == UnresolvedContact, "Placement waits for its flow calendar waypoint");
    advanceUntil(game, [&](const Frame&) { return game.worldEdits.at(clayKey).priorContact == 32000.0f; },
                 "Catching up samples the existing thermal history at the placement waypoint");
    Command reload;
    reload.teleportSphere = geometry::normalized(anchor.up + anchor.east * 0.075);
    advance(game, reload);
    reload.teleportSphere = anchor.up;
    advance(game, reload);
    advanceUntil(game, [&](const Frame&) {
        return materialAt(game.world, laterClay) == Material::Clay && materialAt(game.world, cut) == Material::Air &&
               materialAt(game.world, initialTop) == Material::BakedEarth && materialAt(game.world, placed) == Material::BakedEarth;
    }, "Reload after lava cools preserves fresh clay, baked earlier blocks and excavation across reanchor");

    const double x = volcanism::VolcanicFlowCellM;
    const auto target = geometry::normalized(geometry::localToEcef(anchor, x, 0.0, 0.0));
    const auto ground = terrain::sampleTerrain(planet::planetTerrainContext(game.nature.sphere.planet), target);
    Command teleport;
    teleport.teleport = Position{x, ground.ground + 2.0, 0.0};
    advance(game, teleport);
    const Cell pyroProbe = cellAt(*teleport.teleport);
    advanceUntil(game, [&](const Frame&) {
        const auto top = surface(pyroProbe);
        return top && materialAt(game.world, *top) == Material::Ignimbrite;
    }, "Streaming at a new viewpoint retains the permanent pyroclastic deposit from the same snapshot");
}

} // namespace

void testVolcanicGround() {
    moltenRockKeepsItsLithology();
    horizonSamplesGeologicalLavaThickness();
    terrainInvalidationIsLocal();
    depositedGroundRefreshesPhysics();
}
