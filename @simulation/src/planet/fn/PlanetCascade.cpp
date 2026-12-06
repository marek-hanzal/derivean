#include "planet/fn/PlanetInternal.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/WorldQuery.hpp"

#include "grid/fn/IcoGrid.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "terrain/fn/StructuralQuery.hpp"
#include "terrain/fn/Terrain.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::planet {
namespace {

double unitCompetenceValue(const tectonics::StratigraphicUnit& u) noexcept {
    if (u.competence > 0.01f) return std::clamp(double(u.competence), 0.05, 0.98);
    switch (u.lithology) {
        case tectonics::StratigraphicLithology::Sandstone:
        case tectonics::StratigraphicLithology::Conglomerate: return 0.78;
        case tectonics::StratigraphicLithology::Limestone: return 0.72;
        case tectonics::StratigraphicLithology::VolcanicBasalt:
        case tectonics::StratigraphicLithology::VolcanicFelsic:
        case tectonics::StratigraphicLithology::Hornfels:
        case tectonics::StratigraphicLithology::Metamorphic: return 0.88;
        case tectonics::StratigraphicLithology::Mudstone: return 0.22;
        case tectonics::StratigraphicLithology::Evaporite: return 0.14;
    }
    return 0.50;
}

geomorphology::CascadeTectonicRegime mapRegime(tectonics::TectonicRegime r) noexcept {
    using TR = tectonics::TectonicRegime;
    using CR = geomorphology::CascadeTectonicRegime;
    switch (r) {
        case TR::Oceanic: return CR::Oceanic;
        case TR::StableInterior: return CR::StableInterior;
        case TR::PassiveMargin: return CR::PassiveMargin;
        case TR::ActiveRift: return CR::ActiveRift;
        case TR::VolcanicArc: return CR::VolcanicArc;
        case TR::CollisionalOrogen: return CR::CollisionalOrogen;
        case TR::TransformBelt: return CR::TransformBelt;
    }
    return CR::Neutral;
}

} // namespace

void recordRollingHistoryStep(Planet& committedNext, Planet& committedPrev, double dtYears) {
    committedNext.rollingHistory = std::move(committedPrev.rollingHistory);
    if (!committedNext.grid || committedNext.topography.elevation.empty()) return;
    const size_t n = size_t(committedNext.grid->cells);
    geomorphology::RollingHistoryStep step{};
    step.ageYears = committedNext.time;
    step.dtYears = dtYears;
    step.seaLevelM = committedNext.ocean.seaLevel;
    step.tidalRangeM = (committedNext.ocean.surfaceWater > 0.0 && committedNext.ocean.tideMoments.wetArea > 0.0) ? 1.4 : 0.0;
    const auto* latest = geomorphology::rollingHistoryLatest(committedNext.rollingHistory);
    step.snapshotRevision = latest ? (latest->snapshotRevision + 1u) : 1u;

    step.upliftM.assign(n, 0.0f);
    if (committedPrev.topography.elevation.size() == n && committedNext.topography.elevation.size() == n) {
        for (size_t i = 0; i < n; ++i) {
            step.upliftM[i] = float(double(committedNext.topography.elevation[i]) - double(committedPrev.topography.elevation[i]));
        }
    }
    constexpr double SecondsPerYear = 31557600.0;
    step.volcanicFeedM3.assign(n, 0.0f);
    for (size_t i = 0; i < std::min(n, committedNext.volcanism.feed.size()); ++i)
        step.volcanicFeedM3[i] = float(committedNext.volcanism.feed[i].extrusiveM3S * dtYears * SecondsPerYear);
    step.divergence.assign(n, 0.0f);
    for (size_t i = 0; i < std::min(n, committedNext.lid.divergence.size()); ++i)
        step.divergence[i] = float(committedNext.lid.divergence[i]);
    step.precipMYr.assign(n, 0.0f);
    for (size_t i = 0; i < std::min(n, committedNext.climate.precipitation.size()); ++i)
        step.precipMYr[i] = float(committedNext.climate.precipitation[i]);

    geomorphology::pushRollingHistory(committedNext.rollingHistory, std::move(step));
}

const geomorphology::RollingHistoryWindow* planetRollingHistory(const Planet& planet) noexcept {
    return &planet.rollingHistory;
}

geomorphology::CascadeSurfaceSample samplePlanetCascade(const Planet& planet, geometry::Vec3 unitDir) noexcept {
    geomorphology::CascadeSurfaceSample out{};
    if (!planet.grid) return out;
    const geometry::Vec3 u = geometry::normalized(unitDir);
    const grid::IcoGrid& grid = *planet.grid;
    int32_t coarseFace = -1;
    const grid::TriangleSample tri = grid::locateTriangleUnit(grid, u, -1, &coarseFace);
    const terrain::TerrainContext ctx = planetTerrainContext(planet, nullptr);
    const terrain::TerrainColumn col = terrain::sampleTerrain(ctx, tri, u, 0.0, coarseFace, nullptr);
    const terrain::StructuralContract sc = terrain::sampleStructuralContract(ctx, tri, u);

    // Strip any transient live volcanic deposit so cascade tiles always encode the natural bed
    // and live lava deposits compose cleanly on top in TerrainColumn without double-counting.
    const double liveVolcM = col.volcanicDeposit.lavaM + col.volcanicDeposit.pyroclastM;
    const double natGround = col.ground - liveVolcM + col.volcanicDeposit.iceMeltM;
    const bool molten = col.geologicalLavaM > 0.0 || col.basement == petrology::Basement::Primordial;

    out.elevationM = natGround;
    out.iceThicknessM = !molten ? std::max(0.0, col.iceThicknessM + col.volcanicDeposit.iceMeltM) : 0.0;
    out.sedimentM = (!molten && col.sedimentCoverM > 0.0) ? col.sedimentCoverM : 0.0;
    out.bedrockM = out.elevationM - out.sedimentM - out.iceThicknessM;
    out.riverDischargeM3Yr = std::max(0.0, col.riverDischarge);
    out.slope = std::max(0.0, col.slope);
    out.seaLevelM = col.seaLevel;

    // Explicit water identity: keep marine head, inland freshwater depth, and river head strictly separate.
    out.hasWaterIdentity = true;
    out.isMarineConnected = col.oceanConnected;
    const double mHead = col.marinePool
        ? ((col.freshwaterLevel > ocean::DryWaterLevel * 0.5) ? col.freshwaterLevel : geomorphology::CascadeDryHeadM)
        : (col.oceanConnected ? col.seaLevel : geomorphology::CascadeDryHeadM);
    out.marineHeadM = mHead;
    const double marineDepth = (mHead > geomorphology::CascadeDryHeadM * 0.5 && mHead > natGround) ? (mHead - natGround) : 0.0;
    const bool hasFresh = !col.marinePool && col.freshwaterLevel > natGround && col.freshwaterLevel > ocean::DryWaterLevel * 0.5;
    out.freshwaterDepthM = hasFresh ? (col.freshwaterLevel - natGround) : 0.0;
    const bool hasRiver = col.riverLevel > natGround && col.riverLevel > ocean::DryWaterLevel * 0.5;
    out.riverHeadM = hasRiver ? col.riverLevel : geomorphology::CascadeDryHeadM;
    const double riverDepth = hasRiver ? (col.riverLevel - natGround) : 0.0;
    out.waterDepthM = std::max({marineDepth, out.freshwaterDepthM, riverDepth});

    // Conserved 4-channel bulk lithology simplex + ordered near-surface stratigraphic bedding.
    double felsic = std::max(0.0, col.felsicM);
    double mafic = std::max(0.0, col.basaltM + col.geologicalLavaM);
    double sed = std::max(0.0, col.sedimentCoverM * 40.0);
    double meta = 0.0;
    if (col.basement == petrology::Basement::Orogen) {
        meta = 0.65 * felsic;
        felsic *= 0.35;
    }
    if (col.strataCount > 0) {
        out.hasStratigraphy = true;
        const auto& topU = col.strata[size_t(col.strataCount - 1)];
        out.topLayerCompetence = unitCompetenceValue(topU);
        if (col.strataCount >= 2) {
            const auto& subU = col.strata[size_t(col.strataCount - 2)];
            out.subLayerCompetence = unitCompetenceValue(subU);
            out.contactDepthM = std::max(0.0, double(topU.thicknessM));
        } else {
            out.subLayerCompetence = out.topLayerCompetence;
            out.contactDepthM = std::max(0.0, double(topU.thicknessM));
        }
    }
    const double lithSum = felsic + mafic + sed + meta;
    if (lithSum > 1.0e-9) {
        const double inv = 1.0 / lithSum;
        out.lithology.shares = {felsic * inv, mafic * inv, sed * inv, meta * inv};
    }

    // Authoritative structural, tectonic, and climate forcing driving real-planet sub-grid relief.
    const size_t nCells = size_t(grid.cells);
    const double crustM = col.felsicM + col.basaltM;
    const double thickEx = std::clamp((crustM - 30000.0) / 28000.0, 0.0, 1.0);
    const double elevEx = std::clamp((natGround - col.seaLevel - 400.0) / 2200.0, 0.0, 1.0);
    const double exhumEx = std::clamp(double(sc.cumulativeExhumationM) / 4000.0, 0.0, 1.0);
    const double convRate = (planet.lid.divergence.size() == nCells) ? -grid::sampleField(planet.lid.divergence, tri) : 0.0;
    const double convEx = std::clamp(convRate * 1.0e7, 0.0, 1.0);
    const double faultEx = std::clamp(std::abs(double(sc.edgeThrowM)) / 1500.0, 0.0, 1.0);
    double recentUpliftBoost = 0.0;
    if (const auto* latest = geomorphology::rollingHistoryLatest(planet.rollingHistory);
        latest && latest->upliftM.size() == nCells) {
        recentUpliftBoost = std::clamp(double(grid::sampleField(latest->upliftM, tri)) / 500.0, 0.0, 0.15);
    }

    geomorphology::CascadeStructuralForcing sf{};
    sf.regime = mapRegime(sc.regime);
    if (sf.regime == geomorphology::CascadeTectonicRegime::Oceanic && col.basement == petrology::Basement::Orogen) {
        sf.regime = geomorphology::CascadeTectonicRegime::CollisionalOrogen;
    }
    sf.strikeAxis = (std::abs(double(sc.edgeThrowM)) > 150.0 && geometry::length(sc.faultStrike) > 0.5)
        ? sc.faultStrike : sc.principalAxis;
    sf.faultThrowM = double(sc.edgeThrowM);
    sf.faultSignedDistM = sc.signedEdgeDistanceM;
    sf.convergenceRate = convRate;
    sf.crustThicknessM = crustM;
    sf.exhumationM = double(sc.cumulativeExhumationM);
    sf.volcanicEdificeM = double(sc.volcanicEdificeM);
    sf.groundTempK = col.temperatureK;
    sf.precipMYr = col.precipitation;
    if (sf.regime == geomorphology::CascadeTectonicRegime::CollisionalOrogen || col.basement == petrology::Basement::Orogen) {
        sf.orogenIntensity = std::clamp(0.55 + 0.25 * thickEx + 0.20 * elevEx
            + 0.15 * std::max({exhumEx, convEx, double(sc.anisotropy)}) + recentUpliftBoost, 0.55, 1.0);
    } else if (sf.regime == geomorphology::CascadeTectonicRegime::VolcanicArc) {
        sf.orogenIntensity = std::clamp(0.35 + 0.30 * elevEx + 0.25 * std::clamp(sf.volcanicEdificeM / 1500.0, 0.0, 1.0)
            + recentUpliftBoost, 0.35, 0.90);
    } else if (sf.regime == geomorphology::CascadeTectonicRegime::ActiveRift
               || sf.regime == geomorphology::CascadeTectonicRegime::TransformBelt) {
        sf.orogenIntensity = std::clamp(0.25 + 0.45 * faultEx + 0.20 * elevEx + recentUpliftBoost, 0.25, 0.85);
    } else if (sf.regime == geomorphology::CascadeTectonicRegime::Oceanic) {
        sf.orogenIntensity = std::clamp(0.04 + 0.20 * faultEx + 0.20 * std::clamp(sf.volcanicEdificeM / 1500.0, 0.0, 1.0), 0.04, 0.45);
    } else {
        sf.orogenIntensity = std::clamp(0.05 + 0.25 * elevEx + 0.20 * thickEx + 0.25 * faultEx + recentUpliftBoost, 0.05, 0.55);
    }
    sf.valid = true;
    out.structural = sf;
    out.valid = true;
    return out;
}

} // namespace derivean::planet
