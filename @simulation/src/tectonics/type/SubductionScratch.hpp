#pragma once

#include "geometry/type/Vec3.hpp"
#include "grid/type/IcoGrid.hpp"
#include "petrology/constant/Crust.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/type/SlabPath.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

namespace derivean::tectonics {

struct ArcGeometry {
    std::shared_ptr<const grid::IcoGrid> grid;
    std::vector<std::array<grid::TriangleSample, 2>> wedge;
};

struct SubductionColumn {
    double lidM{};
    double sinkingLidM{};
    double intactTeM{};
    double activePullKgPerM{};
    SinkingLoad sinking{};
};

struct SubductionStagedJob {
    int32_t cell{};
    uint8_t side{};
    int32_t edgeIndex{};
    int32_t slot{-1};
    double depth{};
    double ambientK{};
    double recycled{};
    double compression{};
    double deepExcessKg{};
    double dipRad{petrology::SlabDefaultDipRad};
    double rollbackPropensity{};
    double rollbackSpeedMPerYr{};
    SlabPathIntake intake;
};

struct SubductionFluxDeduct {
    int32_t edgeIndex{};
    double swept{};
};

struct SubductionArcEvent {
    int32_t edge{};
    int side{};
    double recycled{};
    double released{};
    double dipRad{petrology::SlabDefaultDipRad};
};

struct SubductionPullInit {
    int32_t cell{};
    uint8_t side{};
    double mass{};
};

struct SubductionBlockOut {
    double sinkingFelsic{}, recycledBasalt{}, sinkingWater{};
    double remainingWater{}, returnedWater{}, retainedWater{};
    double remainingLid{}, surfaceArea{}, sunkMaficHost{}, shallowCarbon{};
    std::vector<SubductionStagedJob> staged;
    std::vector<SubductionFluxDeduct> fluxDeducts;
    std::vector<std::pair<int32_t, double>> accreted;
    std::vector<std::pair<int32_t, double>> accretedBasaltSed;
    std::vector<SubductionArcEvent> arcEvents;
    std::vector<SubductionPullInit> pullInits;
    std::vector<int32_t> overridingHits;
    std::vector<int32_t> activeDonors;

    void reset() {
        sinkingFelsic = recycledBasalt = sinkingWater = 0.0;
        remainingWater = returnedWater = retainedWater = 0.0;
        remainingLid = surfaceArea = sunkMaficHost = shallowCarbon = 0.0;
        staged.clear();
        fluxDeducts.clear();
        accreted.clear();
        accretedBasaltSed.clear();
        arcEvents.clear();
        pullInits.clear();
        overridingHits.clear();
        activeDonors.clear();
    }
};

struct PathShadowHit {
    int32_t donor{};
    int32_t over{};
    double strength{};
};

struct StalledRetraction {
    int32_t cell{};
    SlabPathReturn ret;
};

struct StalledBlockOut {
    double pathWater{};
    SlabPathMaterial detached;
    std::vector<StalledRetraction> retracts;

    void reset() {
        pathWater = 0.0;
        detached = {};
        retracts.clear();
    }
};

struct ShadowWaveNode {
    int32_t cell{};
    int32_t src{};
    double strength{};
};

struct SubductionScratch {
    std::vector<SubductionColumn> columns;
    std::vector<uint8_t> blockHasOpen;
    std::vector<double> blockMaficHost;
    std::vector<int> pathSlot;
    std::vector<uint8_t> activeDonor;
    std::vector<uint8_t> overridingCell;
    std::vector<double> donorStrength;
    std::vector<double> overridingStrength;
    std::vector<double> shadowStrength;
    std::vector<geometry::Vec3> donorDir;
    std::vector<uint8_t> shadowed;
    std::vector<uint8_t> establishedMask;
    std::vector<uint8_t> hasDeepSlab;
    std::vector<geometry::Vec3> shadowDir;
    std::vector<int32_t> activeDonorList;
    std::vector<ShadowWaveNode> waveFrontier;
    std::vector<ShadowWaveNode> nextWaveFrontier;
    std::vector<SubductionBlockOut> blockOuts;
    std::vector<std::vector<PathShadowHit>> pathShadowBlocks;
    std::vector<SubductionStagedJob> allStaged;
    std::vector<SlabPathAdvance> deliveries;
    std::vector<double> slotFedDepth;
    std::vector<uint8_t> slotDipChanged;
    std::vector<uint8_t> slotDeferredSteps;
    std::vector<double> slotCachedWater;
    std::vector<double> stalledDeepPull;
    std::vector<StalledBlockOut> stalledBlocks;
    std::vector<SlabPathContact> mergeBuf;
    std::vector<double> stepArcWater;
    std::vector<int32_t> touchedArcCells;
    std::vector<double> donorSubductedBasalt;
    std::vector<grid::TriangleSample> stagedWedges;
    std::vector<uint8_t> stagedHasWedge;
    std::vector<SubductionArcEvent> flatArcEvents;
    std::vector<grid::TriangleSample> arcEventWedges;
};

struct SubductionScratchDeleter {
    void operator()(SubductionScratch* s) const noexcept;
};
using SubductionScratchPtr = std::unique_ptr<SubductionScratch, SubductionScratchDeleter>;

} // namespace derivean::tectonics
