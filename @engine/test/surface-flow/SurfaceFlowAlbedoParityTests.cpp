// Cohesive authoritative EOS matte albedo parity tests (~265 lines): checks dry peridotite/felsic parity and cold
// granite cap over molten mantle across 0/64/112/127/129 m radii, molten overrun modulation, and archive overlay reads.
#include "surface-flow/LocalSurfaceFlowPatchTests.hpp"

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/SampleOwnerTileOverlay.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-relief/fn/EvaluateCrustalStratigraphyOptical.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>

namespace derivean::engine::test {
namespace {

using namespace surfaceFlowPatch;
using namespace surfaceExplorer;

[[nodiscard]] std::shared_ptr<const planetRun::Snapshot> makeUniformSpeciesCrustalSnapshot(
    const planetRun::Snapshot& baseWorld, std::uint8_t primarySpeciesKey, float skinTemperatureKelvin,
    std::uint64_t crustalRevision) {
    if (!baseWorld.crustalSurface) {
        return nullptr;
    }
    auto customCrustal = std::make_shared<simulation::crustalSurface::CrustalSurfaceState>(*baseWorld.crustalSurface);
    customCrustal->revision = crustalRevision;
    std::ranges::fill(customCrustal->surfaceElevationMeters, 0.0f);
    std::ranges::fill(customCrustal->surfaceSkinTemperatureKelvin, skinTemperatureKelvin);
    std::ranges::fill(customCrustal->plasticDamage, 0.0f);
    std::ranges::fill(customCrustal->surfaceFluidHeatFluxWattsPerSquareMeter, 0.0f);
    std::ranges::fill(customCrustal->emplacedSurfaceFluidThicknessMeters, 0.0f);
    customCrustal->impactCatalog = {};
    for (std::uint32_t layerIndex = 0U; layerIndex < simulation::crustalSurface::crustalStratigraphyLayerCount;
         ++layerIndex) {
        std::ranges::fill(customCrustal->layerThicknessMeters[layerIndex], 200.0f);
        std::ranges::fill(customCrustal->layerPrimarySpeciesKeys[layerIndex], primarySpeciesKey);
        std::ranges::fill(customCrustal->layerSecondarySpeciesKeys[layerIndex], static_cast<std::uint8_t>(0U));
        std::ranges::fill(customCrustal->layerSecondaryFractionBytes[layerIndex], static_cast<std::uint8_t>(0U));
        customCrustal->layerMultiSpeciesInventories[layerIndex] = {};
    }

    auto customSnapshot = std::make_shared<planetRun::Snapshot>(baseWorld);
    customSnapshot->crustalSurface = std::move(customCrustal);
    return customSnapshot;
}

[[nodiscard]] double maximumChannelDifference(glm::vec3 firstAlbedo, glm::vec3 secondAlbedo) noexcept {
    return std::max({static_cast<double>(std::abs(firstAlbedo.r - secondAlbedo.r)),
                     static_cast<double>(std::abs(firstAlbedo.g - secondAlbedo.g)),
                     static_cast<double>(std::abs(firstAlbedo.b - secondAlbedo.b))});
}

struct SpeciesAlbedoParityCase {
    const char* label;
    std::uint8_t speciesKey;
    float skinTemperatureKelvin;
    glm::vec3 expectedMineralAlbedoRgb;
    std::uint64_t crustalRevision;
    bool zeroMobileDepthBeforePublish;
};

[[nodiscard]] bool verifySpeciesAlbedoParityCase(const planetRun::Snapshot& baseWorld,
                                                 const SpeciesAlbedoParityCase& testCase, core::WorkQueue& workQueue) {
    const auto customSnapshot = makeUniformSpeciesCrustalSnapshot(
        baseWorld, testCase.speciesKey, testCase.skinTemperatureKelvin, testCase.crustalRevision);
    if (!customSnapshot) {
        return false;
    }

    auto baseRelief = prepareSurfaceRelief(*customSnapshot, nullptr);
    if (!baseRelief || !baseRelief->planetaryCells) {
        return false;
    }

    const double radiusMeters = customSnapshot->reference.meanSurfaceRadiusMeters;
    const glm::dvec3 siteDirection{1.0, 0.0, 0.0};
    PersistentSurfaceFlowStore store{};
    auto acquired =
        selectOrAcquirePersistentSurfaceFlowTile(store, *customSnapshot, siteDirection, 0.0, false, &workQueue);
    if (!acquired || !(*acquired)->hasActiveMobileFlow) {
        std::fprintf(stderr, "[4g3d3-albedo] Case '%s' failed to initialize active flow tile!\n", testCase.label);
        return false;
    }

    LocalSurfaceFlowPatch& activePatch = **acquired;
    if (testCase.zeroMobileDepthBeforePublish) {
        for (auto& cell : activePatch.state.cells) {
            cell.mobileDepthMeters = 0.0;
            cell.accretedBedThicknessMeters = 0.0;
        }
        static_cast<void>(publishPersistentSurfaceFlowNeighborhoodSnapshot(store, activePatch, 0U, &workQueue));

        // Dry-rock parity cases must also clear Step-0 molten fluid outside the 128 m patch so 129 m probes
        // genuinely sample dry crust rather than a 999 K skin over a 1 km deep molten magma ocean.
        auto dryPlanetaryCells = std::make_shared<PlanetarySurfaceRelief>(*baseRelief->planetaryCells);
        std::ranges::fill(dryPlanetaryCells->cellMobileFluidDepthMeters, 0.0f);
        std::ranges::fill(dryPlanetaryCells->cellLiquidMassFractions, 0.0f);
        std::ranges::fill(dryPlanetaryCells->cellHasNearbyMoltenFluid, static_cast<std::uint8_t>(0U));
        dryPlanetaryCells->hasAuthoritativeMoltenSurface = false;
        auto dryBaseRelief = std::make_shared<SurfaceRelief>(*baseRelief);
        dryBaseRelief->planetaryCells = std::move(dryPlanetaryCells);
        baseRelief = std::move(dryBaseRelief);
    }
    if (!activePatch.snapshot) {
        return false;
    }

    const auto reliefWithFlow = attachLocalSurfaceFlowSnapshot(baseRelief, activePatch.snapshot);
    if (!reliefWithFlow) {
        return false;
    }

    const glm::dvec3 patchCenter = activePatch.centerDirectionUnit;
    const glm::dvec3 eastAxis = activePatch.eastAxisUnit;
    const glm::dvec3 southAxis = activePatch.southAxisUnit;
    const std::array<double, 5U> probeRadiiMeters{0.0, 64.0, 112.0, 127.0, 129.0};
    const std::array<glm::dvec3, 4U> cardinalAxes{eastAxis, -eastAxis, southAxis, -southAxis};

    const glm::vec3 expectedModulatedAlbedo =
        modulateStratumMatteAlbedoRgb(testCase.expectedMineralAlbedoRgb, 0.0f, testCase.skinTemperatureKelvin);

    std::array<double, 5U> maximumDeltaByRadius{};
    double overallMaximumDelta = 0.0;
    double maximumExpectedDeviation = 0.0;
    glm::vec3 sampledCenterAlbedo{};

    std::uint32_t planetaryHint = invalidDelaunayTriangleHint;
    std::uint32_t combinedHint = invalidDelaunayTriangleHint;
    for (std::size_t radiusIndex = 0U; radiusIndex < probeRadiiMeters.size(); ++radiusIndex) {
        const double probeRadius = probeRadiiMeters[radiusIndex];
        const std::size_t directionCount = probeRadius == 0.0 ? 1U : cardinalAxes.size();
        for (std::size_t axisIndex = 0U; axisIndex < directionCount; ++axisIndex) {
            const glm::dvec3 probeDirection =
                glm::normalize(patchCenter + cardinalAxes[axisIndex] * (probeRadius / radiusMeters));
            const SurfaceMaterialSample planetarySample =
                samplePlanetarySurfaceWithHint(*baseRelief->planetaryCells, probeDirection, planetaryHint);
            const SurfaceMaterialSample overlaySample =
                sampleSurfaceReliefWithHint(*reliefWithFlow, probeDirection, combinedHint);
            const double parityDelta =
                maximumChannelDifference(overlaySample.matteAlbedoRgb, planetarySample.matteAlbedoRgb);
            const double expectedDelta =
                maximumChannelDifference(overlaySample.matteAlbedoRgb, expectedModulatedAlbedo);
            maximumDeltaByRadius[radiusIndex] = std::max(maximumDeltaByRadius[radiusIndex], parityDelta);
            overallMaximumDelta = std::max(overallMaximumDelta, parityDelta);
            maximumExpectedDeviation = std::max(maximumExpectedDeviation, expectedDelta);
            if (radiusIndex == 0U && axisIndex == 0U) {
                sampledCenterAlbedo = overlaySample.matteAlbedoRgb;
            }
        }
    }

    // Also verify single-tile standalone publishLocalSurfaceFlowSnapshot preserves identical EOS albedo.
    const auto standaloneSnapshot = publishLocalSurfaceFlowSnapshot(activePatch, 0U);
    double standaloneMaximumDelta = 0.0;
    if (!standaloneSnapshot) {
        return false;
    }
    for (const glm::vec3& cellAlbedo : standaloneSnapshot->matteAlbedoRgb) {
        standaloneMaximumDelta =
            std::max(standaloneMaximumDelta, maximumChannelDifference(cellAlbedo, expectedModulatedAlbedo));
    }

    std::printf("  [4G3d3-albedo %-22s] rgb=(%.4f,%.4f,%.4f) exp=(%.4f,%.4f,%.4f) "
                "maxDiff(0/64/112/127/129m)=(%.2e/%.2e/%.2e/%.2e/%.2e) standalone=%.2e\n",
                testCase.label, static_cast<double>(sampledCenterAlbedo.r), static_cast<double>(sampledCenterAlbedo.g),
                static_cast<double>(sampledCenterAlbedo.b), static_cast<double>(expectedModulatedAlbedo.r),
                static_cast<double>(expectedModulatedAlbedo.g), static_cast<double>(expectedModulatedAlbedo.b),
                maximumDeltaByRadius[0], maximumDeltaByRadius[1], maximumDeltaByRadius[2], maximumDeltaByRadius[3],
                maximumDeltaByRadius[4], standaloneMaximumDelta);

    return overallMaximumDelta <= 1.0e-4 && maximumExpectedDeviation <= 1.0e-4 && standaloneMaximumDelta <= 1.0e-4;
}

[[nodiscard]] bool verifyMoltenOverrunAndArchivedCodecAlbedoParity(const planetRun::Snapshot& baseWorld,
                                                                   core::WorkQueue& workQueue) {
    const auto felsicSnapshot = makeUniformSpeciesCrustalSnapshot(
        baseWorld, static_cast<std::uint8_t>(simulation::thermodynamics::felsicComponent), 268.0f, 1099U);
    if (!felsicSnapshot) {
        return false;
    }

    PersistentSurfaceFlowStore store{};
    auto acquired = selectOrAcquirePersistentSurfaceFlowTile(store, *felsicSnapshot, glm::dvec3{1.0, 0.0, 0.0}, 0.0,
                                                             false, &workQueue);
    if (!acquired || !(*acquired)->hasActiveMobileFlow) {
        return false;
    }

    LocalSurfaceFlowPatch& activePatch = **acquired;
    for (std::size_t cellIndex = 0U; cellIndex < activePatch.state.cells.size(); ++cellIndex) {
        activePatch.state.cells[cellIndex].mobileDepthMeters = 0.0;
        activePatch.state.cells[cellIndex].accretedBedThicknessMeters = 0.0;
        activePatch.cellSkinTemperaturesKelvin[cellIndex] = 268.0;
    }

    // Overrun one interior cell with active 1400 K molten flow (0.25 m thick) while leaving adjacent cell dry at 268 K.
    const std::size_t hotCellIndex = 32U * activePatch.gridSideCells + 32U;
    const std::size_t dryCellIndex = 32U * activePatch.gridSideCells + 33U;
    activePatch.state.cells[hotCellIndex].mobileDepthMeters = 0.25;
    activePatch.cellSkinTemperaturesKelvin[hotCellIndex] = 1400.0;

    const auto published = publishLocalSurfaceFlowSnapshot(activePatch, 0U);
    if (!published) {
        return false;
    }

    const glm::vec3 felsicBaseMatteAlbedoRgb{0.54f, 0.47f, 0.41f};
    const glm::vec3 expectedMoltenFelsicAlbedoRgb =
        modulateStratumMatteAlbedoRgb(felsicBaseMatteAlbedoRgb, 0.0f, 1400.0f);
    const double dryCellError =
        maximumChannelDifference(published->matteAlbedoRgb[dryCellIndex], felsicBaseMatteAlbedoRgb);
    const double hotCellError =
        maximumChannelDifference(published->matteAlbedoRgb[hotCellIndex], expectedMoltenFelsicAlbedoRgb);

    const ArchivedSurfaceFlowTileState archived = archiveLocalSurfaceFlowPatch(activePatch, 1U);
    const double archivedDryError = maximumChannelDifference(
        readOwnerCellOverlay({nullptr, &archived}, dryCellIndex).matteAlbedoRgb, felsicBaseMatteAlbedoRgb);
    const double archivedHotError = maximumChannelDifference(
        readOwnerCellOverlay({nullptr, &archived}, hotCellIndex).matteAlbedoRgb, expectedMoltenFelsicAlbedoRgb);

    std::printf("  [4G3d3-albedo molten+archive] dryErr=%.2e hotErr=%.2e archDryErr=%.2e archHotErr=%.2e\n",
                dryCellError, hotCellError, archivedDryError, archivedHotError);
    return dryCellError <= 1.0e-4 && hotCellError <= 1.0e-4 && archivedDryError <= 1.0e-4 && archivedHotError <= 1.0e-4;
}

} // namespace

bool checkAuthoritativeEquationOfStateAlbedoParity(const planetRun::Snapshot& world, core::WorkQueue& workQueue) {
    const std::array<SpeciesAlbedoParityCase, 4U> cases{{
        {"peridotite-268K-dry", static_cast<std::uint8_t>(simulation::thermodynamics::forsteriteComponent), 268.0f,
         glm::vec3{0.13f, 0.16f, 0.10f}, 1001U, true},
        {"peridotite-999K-dry", static_cast<std::uint8_t>(simulation::thermodynamics::forsteriteComponent), 999.0f,
         glm::vec3{0.13f, 0.16f, 0.10f}, 1002U, true},
        {"granite-268K-dry", static_cast<std::uint8_t>(simulation::thermodynamics::felsicComponent), 268.0f,
         glm::vec3{0.54f, 0.47f, 0.41f}, 1003U, true},
        {"granite-268K-capped", static_cast<std::uint8_t>(simulation::thermodynamics::felsicComponent), 268.0f,
         glm::vec3{0.54f, 0.47f, 0.41f}, 1004U, false},
    }};

    bool allPassed = true;
    for (const SpeciesAlbedoParityCase& testCase : cases) {
        allPassed &= verifySpeciesAlbedoParityCase(world, testCase, workQueue);
    }
    allPassed &= verifyMoltenOverrunAndArchivedCodecAlbedoParity(world, workQueue);
    return allPassed;
}

} // namespace derivean::engine::test
