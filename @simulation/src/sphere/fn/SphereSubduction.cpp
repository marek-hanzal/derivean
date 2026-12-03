// Contact motion, dynamic slab dip/rollback, attached rock and water all use the same swept area.
// Transit and dip-dependent arc projection stay in that contact's owner (1735 lines).
#include "sphere/fn/SphereSubduction.hpp"

#include "mantle/fn/SilicateThermal.hpp"
#include "sphere/fn/SphereCrust.hpp"
#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Earth.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "carbon/fn/Carbon.hpp"
#include "petrology/fn/SedimentMelting.hpp"
#include "sphere/fn/SphereColumnLoad.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "mantle/fn/Mantle.hpp"
#include "ocean/fn/Marine.hpp"
#include "profile/fn/StepProfile.hpp"
#include "sphere/fn/SphereSlabPath.hpp"
#include "sphere/fn/SphereTectonics.hpp"
#include "planet/type/Planet.hpp"
#include "isostasy/fn/ElasticThickness.hpp"
#include "isostasy/fn/SurfaceCut.hpp"

#include <algorithm>
#include <iterator>
#include <span>
#include <stdexcept>
#include <utility>

namespace derivean::sim {

struct ArcGeometry {
    std::shared_ptr<const grid::IcoGrid> grid;
    std::vector<std::array<grid::TriangleSample, 2>> wedge;
};

namespace {

geometry::Vec3 parallelTransport(geometry::Vec3 v, geometry::Vec3 from, geometry::Vec3 to) {
    return v - (from + to) * (dot(v, to) / (1.0 + dot(from, to)));
}

// Projects volcanic-arc delivery `arcOffsetM` behind the trench along the overriding
// great-circle normal on the icosahedral mesh (Syracuse & Abers 2006; Lallemand et al. 2005).
grid::TriangleSample projectArcWedge(const grid::IcoGrid& mesh, int32_t edgeIndex, int side, double arcOffsetM) {
    const auto& edge = mesh.edges[size_t(edgeIndex)];
    const double angle = std::clamp(arcOffsetM, 0.0, geometry::PlanetRadius) / geometry::PlanetRadius;
    double across = 0.0, along = 1.0;
    core::exact::sincos(angle, across, along);
    const geometry::Vec3 trench = normalized(mesh.centre[size_t(edge.left)] + mesh.centre[size_t(edge.right)]) * along;
    const geometry::Vec3 toward = edge.normal * (side == 0 ? 1.0 : -1.0);
    const int32_t overriding = side == 0 ? edge.right : edge.left;
    auto wedge = grid::locateTriangle(mesh, trench + toward * across, overriding);
    double weight = 0.0;
    for (size_t k = 0; k < wedge.v.size(); ++k) {
        if (dot(mesh.centre[size_t(wedge.v[k])], toward) <= 0.0) wedge.w[k] = 0.0;
        weight += wedge.w[k];
    }
    if (weight > 0.0) {
        for (double& share : wedge.w) share /= weight;
    } else {
        wedge = {{overriding, overriding, overriding}, {1.0, 0.0, 0.0}};
    }
    return wedge;
}

std::shared_ptr<const ArcGeometry> buildArcGeometry(std::shared_ptr<const grid::IcoGrid> grid, core::Workers* workers) {
    auto geometry = std::make_shared<ArcGeometry>();
    geometry->grid = std::move(grid);
    const grid::IcoGrid& mesh = *geometry->grid;
    geometry->wedge.resize(mesh.edges.size());

    // Syracuse & Abers (2006), Fig. 8b, credits/planet.md. Baseline cache at the midpoint
    // of the measured interquartile interval (SlabArcOffsetM = 227.5 km); dynamic-dip slabs
    // project via projectArcWedge(mesh, edge, side, slabArcOffsetM(dipRad)).
    const auto build = [&](int begin, int end) {
        for (int e = begin; e < end; ++e) {
            geometry->wedge[size_t(e)][0] = projectArcWedge(mesh, e, 0, petrology::SlabArcOffsetM);
            geometry->wedge[size_t(e)][1] = projectArcWedge(mesh, e, 1, petrology::SlabArcOffsetM);
        }
    };
    const int edges = int(mesh.edges.size());
    if (workers && edges >= 4096) workers->parallelFor(edges, build, 2048);
    else build(0, edges);
    return geometry;
}

void supplyWedge(std::span<tectonics::ArcSupply> arc, const grid::TriangleSample& wedge, tectonics::ArcSupply released,
                 std::vector<int32_t>* touchedCells = nullptr,
                 std::vector<double>* stepArcWater = nullptr) {
    const auto addCell = [&](int32_t cell, double basalt, double water, double sweptAreaM2, double activeLengthMYears) {
        auto& dst = arc[size_t(cell)];
        dst.basalt += basalt;
        dst.water += water;
        dst.sweptAreaM2 += sweptAreaM2;
        dst.activeLengthMYears += activeLengthMYears;
        if (stepArcWater && water > 0.0) {
            if ((*stepArcWater)[size_t(cell)] == 0.0 && touchedCells) touchedCells->push_back(cell);
            (*stepArcWater)[size_t(cell)] += water;
        }
    };
    const size_t largest = size_t(std::max_element(wedge.w.begin(), wedge.w.end()) - wedge.w.begin());
    tectonics::ArcSupply remainder = released;
    for (size_t k = 0; k < wedge.v.size(); ++k) {
        if (k == largest || wedge.w[k] <= 0.0) continue;
        const double basalt = released.basalt * wedge.w[k];
        const double water = released.water * wedge.w[k];
        const double area = released.sweptAreaM2 * wedge.w[k];
        const double lengthTime = released.activeLengthMYears * wedge.w[k];
        addCell(wedge.v[k], basalt, water, area, lengthTime);
        remainder.basalt -= basalt;
        remainder.water -= water;
        remainder.sweptAreaM2 -= area;
        remainder.activeLengthMYears -= lengthTime;
    }
    addCell(wedge.v[largest], remainder.basalt, remainder.water, remainder.sweptAreaM2, remainder.activeLengthMYears);
}

void supplySedimentMelt(std::span<tectonics::MagmaticCrust> magma, const grid::TriangleSample& wedge, tectonics::MagmaticStock melt) {
    const size_t largest = size_t(std::max_element(wedge.w.begin(), wedge.w.end()) - wedge.w.begin());
    tectonics::MagmaticStock remainder = melt;
    for (size_t k = 0; k < wedge.v.size(); ++k) {
        if (k == largest || wedge.w[k] <= 0.0) continue;
        const double vol = melt.volume * wedge.w[k];
        const double enth = melt.enthalpy * wedge.w[k];
        const double wat = melt.water * wedge.w[k];
        auto& dst = magma[size_t(wedge.v[k])].felsic;
        dst.volume += vol;
        dst.enthalpy += enth;
        dst.water += wat;
        remainder.volume -= vol;
        remainder.enthalpy -= enth;
        remainder.water -= wat;
    }
    auto& dst = magma[size_t(wedge.v[largest])].felsic;
    dst.volume += remainder.volume;
    dst.enthalpy += remainder.enthalpy;
    dst.water += remainder.water;
}

void relaminateFelsic(std::span<double> felsic, const grid::TriangleSample& wedge, double volume) {
    if (felsic.empty() || !(volume > 0.0)) return;
    const size_t largest = size_t(std::max_element(wedge.w.begin(), wedge.w.end()) - wedge.w.begin());
    double remainder = volume;
    for (size_t k = 0; k < wedge.v.size(); ++k) {
        if (k == largest || wedge.w[k] <= 0.0) continue;
        const double vol = volume * wedge.w[k];
        felsic[size_t(wedge.v[k])] += vol;
        remainder -= vol;
    }
    felsic[size_t(wedge.v[largest])] += remainder;
}

tectonics::SlabWater withdrawSlabHydration(tectonics::CrustAlteration& crust, double area, double basalt, double attached, double swept) {
    if (attached <= 0.0 || swept <= 0.0) return {};
    const double upper = std::min(basalt, area * petrology::CrustHydrationDepthM);
    const double lower = basalt - upper;
    const double shallowShare = std::min(1.0, attached / upper);
    const double buriedShare = lower > 0.0 ? std::max(0.0, (attached - upper) / lower) : shallowShare;
    const tectonics::SlabWater withdrawn{(swept * shallowShare) * crust.shallowWater, (swept * buriedShare) * crust.buriedWater};
    crust.shallowWater -= withdrawn.shallow;
    crust.buriedWater -= withdrawn.buried;
    const double remainingLower = lower * (1.0 - swept * buriedShare);
    if (remainingLower > 0.0) {
        // The exposed column is averaged after losing its swept area. Fill
        // that layer's vacated capacity from the remaining buried basalt.
        const double exposed = crust.buriedWater * std::min(1.0, swept * shallowShare * upper / remainingLower);
        crust.buriedWater -= exposed;
        crust.shallowWater += exposed;
    }
    return withdrawn;
}

double forcedSlideM(const grid::IcoEdge& edge, double compression, double donorLid, double intactElasticThicknessM,
                    double damage, double faultPlasticM, double massExcess, double attachedExcess, double wantedM,
                    double dipRad) {
    // Elastic bending work per trench metre F_bend = D(Te,bend) / (2 R_bend(dip)^2) (Lallemand et al.
    // 2008, credits/planet.md) plus remaining shear-zone contact resistance (Gao & Wang 2014),
    // weakened by diffuse damage or inherited localized plastic slip (Li & Gurnis 2024).
    const double rawBendingForce = slabBendingForceNPerM(intactElasticThicknessM, donorLid, dipRad);
    const double dmgClamped = std::clamp(damage, 0.0, 1.0);
    const double damageFactor = 1.0 - (1.0 - petrology::MinFaultFriction) * dmgClamped;
    const double faultWeakening = std::min(damageFactor, inheritedFaultStrengthShare(faultPlasticM));
    const double bendingForce = faultWeakening * rawBendingForce;
    const double intactResistance = slabHingeResistanceNPerM(intactElasticThicknessM, donorLid, dipRad);
    const double faultForce = std::max(0.0, intactResistance - rawBendingForce) * faultWeakening;
    const double hinge = bendingForce + faultForce;
    const double slope = slabDescent(dipRad);
    // LidContact recovers rock-on-rock normal compression across shear-damaged closed faults
    // directly on bridgeLoad without inflating intact flanking plate stress.
    const double normalPush = compression;
    // Exact down-dip gravitational force balance at the trench hinge (Conrad & Hager 1999;
    // Schellart 2004): a buoyant shallow attachment (attachedExcess < 0) resists sinking,
    // while a dense eclogitized slab (attachedExcess > 0) pulls itself through the bending
    // hinge even across a decoupled megathrust (triCompliance << 1) with low interface compression.
    const double attachedDrive = physics::Gravity * slope * attachedExcess / edge.length;
    const double spare = normalPush + attachedDrive - hinge;
    if (spare <= 0.0) return 0.0;
    // At most the extra closure that can pay for the untransformed intake.
    // Using its original buoyancy here also bounds a step that crosses a phase.
    const double addedResistancePerM = physics::Gravity * slope * std::max(0.0, -massExcess);
    return addedResistancePerM > 0.0 ? std::min(wantedM, spare / addedResistancePerM) : wantedM;
}

double retractingSlideM(const grid::IcoEdge& edge, double compression, double deepExcessKg,
                        const tectonics::SlabPath& path, double dtYears) {
    if (path.pending.empty() || !(dtYears > 0.0)) return 0.0;
    // A buoyant shallow slab rises back up the dipping interface at finite Stokes
    // speed when net buoyancy exceeds trench normal compression plus any connected deep
    // pull (Gurnis et al. 2004; Stern 2002; Lallemand et al. 2008, credits/planet.md).
    const double slope = slabDescent(path.dipRad);
    const double buoyLoad = physics::Gravity * slope * std::max(0.0, -path.signedAttachedKg) / edge.length;
    const double normalPush = std::max(0.0, compression);
    const double opposing = normalPush
        + physics::Gravity * slope * std::max(0.0, deepExcessKg) / edge.length;
    if (buoyLoad <= opposing) return 0.0;
    const double extent = path.pending.front().farM;
    if (!(extent > 0.0)) return 0.0;
    // Cap exhumation at the neutral burial depth where remaining buoyancy balances
    // opposing compression + deep pull so a long step never overshoots.
    const double stopDepth = slabPathBurialM(extent, path.dipRad) * std::max(0.0, opposing / buoyLoad);
    const double available = std::max(0.0, extent - slabPathDistanceM(stopDepth, path.dipRad));
    return std::min(available, dtYears * astronomy::JulianYear * (buoyLoad - opposing) / (petrology::BasalDrag * extent));
}

} // namespace

geometry::Vec3 slabPullForceAt(const planet::Planet& planet, std::size_t cell, std::span<const uint8_t> openedCells) {
    const auto& mass = planet.tectonics.slabPullMass;
    const auto& paths = planet.tectonics.underthrust;
    if ((mass.empty() && paths.empty()) || lithosphereDepthAt(planet, cell) <= 0.0 ||
        (!openedCells.empty() && openedCells[cell])) return {};
    const auto& grid = *planet.grid;
    const geometry::Vec3 up = grid.centre[cell];
    std::array<double, 6> attached{};
    if (!mass.empty()) attached = mass[cell];
    auto next = std::ranges::lower_bound(paths, int32_t(cell), {}, &tectonics::SlabPathContact::donor);
    for (; next != paths.end() && next->donor == int32_t(cell); ++next) {
        const auto& edge = grid.edges[next->edge];
        const int other = edge.left == int32_t(cell) ? edge.right : edge.left;
        if (lithosphereDepthAt(planet, size_t(other)) <= 0.0 || (!openedCells.empty() && openedCells[other])) continue;
        for (int k = 0; k < grid.degree[cell]; ++k)
            if (grid.cellEdges[cell][k] == next->edge) attached[k] += next->path.signedAttachedKg;
    }
    geometry::Vec3 pull{};
    // The stress guide transmits a net horizontal fraction of the weight
    // along the descending contact (Schellart 2004, credits/planet.md), capped
    // via shared MaxNetSlabPullNPerM from SphereSlabPath.hpp.
    constexpr double forcePerMass = SlabStressGuideEfficiency * physics::Gravity;
    for (int k = 0; k < grid.degree[cell]; ++k) {
        if (attached[k] <= 0.0) continue;
        const int neighbor = grid.neighbors[cell][k];
        if (lithosphereDepthAt(planet, size_t(neighbor)) <= 0.0
            || (!openedCells.empty() && openedCells[size_t(neighbor)])) continue;
        const double edgeLen = grid.edges[size_t(grid.cellEdges[cell][k])].length;
        const geometry::Vec3 across = grid.centre[size_t(neighbor)];
        const geometry::Vec3 toward = normalized(across - up * dot(up, across));
        pull = pull + toward * std::min(attached[k] * forcePerMass, MaxNetSlabPullNPerM * edgeLen);
    }
    return pull;
}

struct SubductionColumn {
    double lidM{};
    double sinkingLidM{};
    double intactTeM{};
    double activePullKgPerM{};
    SphereSinkingLoad sinking{};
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
    tectonics::SlabPathIntake intake;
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
    std::vector<StalledRetraction> retracts;

    void reset() {
        pathWater = 0.0;
        retracts.clear();
    }
};

struct ShadowWaveNode {
    int32_t cell{};
    int32_t src{};
    double strength{};
};

struct SphereSubductionScratch {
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
    std::vector<uint8_t> slotFed;
    std::vector<uint8_t> slotDipChanged;
    std::vector<uint8_t> slotDeferredSteps;
    std::vector<double> slotCachedWater;
    std::vector<double> stalledDeepPull;
    std::vector<StalledBlockOut> stalledBlocks;
    std::vector<tectonics::SlabPathContact> mergeBuf;
    std::vector<double> stepArcWater;
    std::vector<int32_t> touchedArcCells;
};

void SphereSubductionScratchDeleter::operator()(SphereSubductionScratch* s) const noexcept {
    delete s;
}

SphereSubductionScratchPtr makeSphereSubductionScratch() {
    return SphereSubductionScratchPtr(new SphereSubductionScratch());
}

void subductSphereCrustInto(planet::Planet& planet, double dtYears, std::vector<tectonics::ArcSupply>& arcSupply,
                            core::Workers* workers,
                            std::span<const double> compression, std::span<const uint8_t> openedCells,
                            std::span<double> edgeFlux, std::span<const double> localizedClosing,
                            std::vector<double>* edgeSlipAccumM,
                            SphereSubductionScratch* externalScratch,
                            std::span<const SphereColumnLoad> cachedColumnLoads,
                            bool finalizePaths,
                            std::span<const double> precomputedEdgeClosing,
                            bool isFirstSubstep,
                            bool accumulateArc) {
    const grid::IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    if ((!compression.empty() && compression.size() != grid.edges.size()) ||
        (!openedCells.empty() && openedCells.size() != size_t(n)) ||
        (!edgeFlux.empty() && edgeFlux.size() != grid.edges.size()) ||
        (!localizedClosing.empty() && localizedClosing.size() != grid.edges.size()) ||
        (!precomputedEdgeClosing.empty() && precomputedEdgeClosing.size() != grid.edges.size()))
        throw std::invalid_argument("subduction fields do not match the grid");
    if (!accumulateArc || arcSupply.size() != size_t(n)) arcSupply.assign(size_t(n), tectonics::ArcSupply{});
    if (dtYears <= 0.0) return;
    SphereSubductionScratch localScratch;
    SphereSubductionScratch& sc = externalScratch ? *externalScratch : localScratch;
    using Column = SubductionColumn;
    auto& columns = sc.columns;
    columns.resize(size_t(n));
    const bool hasLid = !planet.lid.solidLid.empty();
    auto& slabWater = planet.tectonics.slabWater;
    auto& slabPullMass = planet.tectonics.slabPullMass;
    auto& arcGeometry = planet.tectonics.arcGeometry;
    auto& paths = planet.tectonics.underthrust;
    if (!planet.crust.alteredCrust.empty() && slabWater.empty()) slabWater.resize(n);
    // van Keken et al. (2011) & Parai & Mukhopadhyay (2012), credits/planet.md.
    // Forearc and sub-arc dehydration returns ~96% of shallow upper-crust water
    // and ~92% of deeper gabbro/serpentinite water to the wedge and surface,
    // keeping long-term net mantle regassing within ~0.1 ocean masses over 4.6 Gyr.
    constexpr double shallowReturn = 0.96;
    constexpr double buriedReturn = 0.92;

    profile::StepProfile* prof = profile::activeProfile();
    auto subClock = prof ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
    const auto markSub = [&](std::atomic<uint64_t>* field) {
        if (!prof) return;
        const auto now = std::chrono::steady_clock::now();
        const auto us = std::chrono::duration_cast<std::chrono::microseconds>(now - subClock).count();
        field->fetch_add(uint64_t(us > 0 ? us : 0), std::memory_order_relaxed);
        subClock = now;
    };
    const bool hasCachedLoads = cachedColumnLoads.size() == size_t(n);
    const bool needMaficHost = planet.carbon.carbonateMol > 0.0;
    constexpr int ColBlockSize = 2048;
    const int colBlocks = (n + ColBlockSize - 1) / ColBlockSize;
    sc.blockHasOpen.assign(size_t(colBlocks), 0);
    sc.blockMaficHost.assign(size_t(colBlocks), 0.0);
    const auto prepareColumns = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            const int first = b * ColBlockSize;
            const int last = std::min(first + ColBlockSize, n);
            uint8_t hasOpen = 0;
            double localMafic = 0.0;
            for (int i = first; i < last; ++i) {
                if (needMaficHost) localMafic += planet.crust.basalt[size_t(i)] + planet.crust.basaltSediment[size_t(i)];
                const double lid = lithosphereDepthAt(planet, size_t(i));
                if (lid > 0.0) {
                    const SphereColumnLoad& load = hasCachedLoads
                        ? cachedColumnLoads[size_t(i)]
                        : sphereSubductionColumnAt(planet, size_t(i), lid);
                    const double intactTe = isostasy::effectiveElasticThicknessM(planet, size_t(i), false);
                    const double activePull = activeSlabPullThresholdKgPerM(intactTe, lid);
                    columns[size_t(i)] = {lid, load.sinkingLidM, intactTe, activePull, load.sinking};
                    if (!openedCells.empty() && openedCells[size_t(i)]) hasOpen = 1;
                } else {
                    columns[size_t(i)] = {lid, 0.0, 0.0, 0.0, {}};
                    hasOpen = 1;
                }
            }
            sc.blockHasOpen[size_t(b)] = hasOpen;
            sc.blockMaficHost[size_t(b)] = localMafic;
        }
    };
    if (workers && n >= 4096 && colBlocks > 1) workers->parallelFor(colBlocks, prepareColumns);
    else prepareColumns(0, colBlocks);
    bool anyDisconnectedCell = false;
    double maficHost = 0.0;
    for (int b = 0; b < colBlocks; ++b) {
        anyDisconnectedCell |= (sc.blockHasOpen[size_t(b)] != 0);
        maficHost += sc.blockMaficHost[size_t(b)];
    }
    const double drained = -core::exact::expm1(-dtYears / DeepSlabResidenceYears);
    double sinkingFelsic = 0.0, recycledBasalt = 0.0, sinkingWater = 0.0;
    double remainingWater = 0.0, returnedWater = 0.0, retainedWater = 0.0, reattachedWater = 0.0, magmaticSedimentWater = 0.0;
    double remainingLid = 0.0, surfaceArea = 0.0;
    double sunkMaficHost = 0.0;
    const double carbonatePerMafic = maficHost > 0.0 ? planet.carbon.carbonateMol / maficHost : 0.0;
    double shallowCarbon = 0.0, arrivingCarbon = 0.0, arcDissolvedCarbon = 0.0, detachedCarbon = 0.0, reattachedCarbon = 0.0;
    auto& pathSlot = sc.pathSlot;
    const size_t pathSlotSize = (!compression.empty() || !paths.empty()) ? grid.edges.size() : 0;
    pathSlot.resize(pathSlotSize);
    if (pathSlotSize > 0) {
        const auto clearPathSlot = [&](int begin, int end) {
            std::fill(pathSlot.begin() + begin, pathSlot.begin() + end, -1);
        };
        if (workers && pathSlotSize >= 12288) workers->parallelFor(int(pathSlotSize), clearPathSlot, 4096);
        else clearPathSlot(0, int(pathSlotSize));
    }
    // Build deterministic read-only trench role & directional back-trench flexural shadow maps
    // directly from each donor plate's physical hinge resistance and elastic flexural half-wavelength
    // pi * alpha(T_e) (Watts 2001 Eq. 3.16; Lallemand et al. 2008; Stern 2002, credits/planet.md)
    // with zero hardcoded distance or sliver cutoffs. Actively pulling slabs span the 660 km
    // upper mantle (MantleUpperLayerDepthM / SlabDescent; Dziewonski & Anderson 1981).
    constexpr double PullingStrengthBaseM = mantle::MantleUpperLayerDepthM / petrology::SlabDescent;
    auto& activeDonor = sc.activeDonor;
    auto& overridingCell = sc.overridingCell;
    auto& donorDir = sc.donorDir;
    auto& shadowed = sc.shadowed;
    auto& establishedMask = sc.establishedMask;
    auto& hasDeepSlab = sc.hasDeepSlab;
    auto& donorStrength = sc.donorStrength;
    auto& overridingStrength = sc.overridingStrength;
    auto& shadowStrength = sc.shadowStrength;
    auto& shadowDir = sc.shadowDir;
    activeDonor.resize(size_t(n));
    overridingCell.resize(size_t(n));
    donorDir.resize(size_t(n));
    shadowed.resize(size_t(n));
    establishedMask.resize(size_t(n));
    hasDeepSlab.resize(size_t(n));
    donorStrength.resize(size_t(n));
    overridingStrength.resize(size_t(n));
    shadowStrength.resize(size_t(n));
    shadowDir.resize(size_t(n));

    constexpr int SubBlockSize = 2048;
    const int blockCount = (n + SubBlockSize - 1) / SubBlockSize;
    auto& blockOuts = sc.blockOuts;
    if (blockOuts.size() != size_t(blockCount)) blockOuts.resize(size_t(blockCount));
    for (auto& out : blockOuts) out.reset();

    // Snapshot pre-step established-trench bitmask and active deep slab-pull donors in parallel,
    // fused with clearing all per-cell shadow/trench scratch arrays.
    const bool hasCompressionInit = !compression.empty();
    const bool hasSlabPullInit = !slabPullMass.empty();
    const bool hasSlabWaterInit = !slabWater.empty();
    const auto buildTrenchState = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            auto& hits = blockOuts[size_t(b)].overridingHits;
            auto& donors = blockOuts[size_t(b)].activeDonors;
            const int first = b * SubBlockSize;
            const int last = std::min(first + SubBlockSize, n);
            for (int i = first; i < last; ++i) {
                overridingCell[size_t(i)] = 0;
                overridingStrength[size_t(i)] = 0.0;
                shadowed[size_t(i)] = 0;
                shadowStrength[size_t(i)] = 0.0;
                shadowDir[size_t(i)] = {};
                const uint8_t deg = grid.degree[size_t(i)];
                uint8_t mask = 0;
                uint8_t deepFlag = 0;
                geometry::Vec3 dirSum{};
                uint8_t donor = 0;
                for (uint8_t k = 0; k < deg; ++k) {
                    const double slabBas = planet.tectonics.slabBasalt[size_t(i)][k];
                    const double pullMass = hasSlabPullInit ? slabPullMass[size_t(i)][k] : 0.0;
                    if (slabBas > 0.0 || pullMass != 0.0
                        || (hasSlabWaterInit && (slabWater[size_t(i)][k].shallow != 0.0
                                                 || slabWater[size_t(i)][k].buried != 0.0))) {
                        deepFlag = 1;
                    }
                    const int over = grid.neighbors[size_t(i)][k];
                    const bool disconnected = columns[size_t(i)].lidM <= 0.0 || columns[size_t(over)].lidM <= 0.0
                        || (!openedCells.empty() && (openedCells[size_t(i)] || openedCells[size_t(over)]));
                    const bool pullActive = !disconnected && pullMass > 0.0
                        && pullMass > columns[size_t(i)].activePullKgPerM * grid.edges[size_t(grid.cellEdges[size_t(i)][k])].length;
                    const bool est = !disconnected && (hasCompressionInit
                        ? (pullActive && slabBas > 0.0)
                        : (slabBas > 0.0));
                    if (est) mask |= uint8_t(1u << k);
                    if (pullActive) {
                        donor = 1;
                        dirSum = dirSum + (grid.centre[size_t(over)] - grid.centre[size_t(i)]);
                        hits.push_back(over);
                    }
                }
                establishedMask[size_t(i)] = mask;
                hasDeepSlab[size_t(i)] = deepFlag;
                activeDonor[size_t(i)] = donor;
                if (donor) {
                    donorStrength[size_t(i)] = PullingStrengthBaseM;
                    donorDir[size_t(i)] = dirSum;
                    donors.push_back(i);
                } else {
                    donorStrength[size_t(i)] = 0.0;
                    donorDir[size_t(i)] = {};
                }
            }
        }
    };
    if (workers && n >= 4096 && blockCount > 1) workers->parallelFor(blockCount, buildTrenchState);
    else buildTrenchState(0, blockCount);

    auto& activeDonorList = sc.activeDonorList;
    activeDonorList.clear();
    for (const auto& out : blockOuts) {
        for (int32_t d : out.activeDonors) activeDonorList.push_back(d);
        for (int32_t over : out.overridingHits) {
            overridingCell[size_t(over)] = 1;
            overridingStrength[size_t(over)] = PullingStrengthBaseM;
        }
    }
    // Flexural outer-rise shadowing (Watts 2001 Eq. 3.16; Gurnis et al. 2004; Turcotte & Schubert
    // 2014 Eq. 3.128): every nucleating or pulling trench bends its outer rise over pi * alpha(T_e),
    // with physical strength equal to its down-dip burial length farM (or >= 2 * SlabArcPathM once
    // pulling), suppressing strictly shallower parallel ocean-ocean cracks inside that wavelength.
    if (!paths.empty()) {
        constexpr size_t ScanBlockSize = 1024;
        const int scanBlocks = int((paths.size() + ScanBlockSize - 1) / ScanBlockSize);
        auto& shadowBlocks = sc.pathShadowBlocks;
        if (shadowBlocks.size() != size_t(scanBlocks)) shadowBlocks.resize(size_t(scanBlocks));
        for (auto& v : shadowBlocks) v.clear();
        const auto scanPaths = [&](int bBegin, int bEnd) {
            for (int b = bBegin; b < bEnd; ++b) {
                auto& hits = shadowBlocks[size_t(b)];
                const size_t first = size_t(b) * ScanBlockSize;
                const size_t last = std::min(first + ScanBlockSize, paths.size());
                for (size_t slot = first; slot < last; ++slot) {
                    const auto& contact = paths[slot];
                    if (contact.path.pending.empty()) continue;
                    if (!anyDisconnectedCell) pathSlot[size_t(contact.edge)] = int(slot);
                    const double farM = contact.path.pending.front().farM;
                    const auto& e = grid.edges[size_t(contact.edge)];
                    const int donor = contact.donor;
                    const int over = e.left == donor ? e.right : e.left;
                    if (columns[size_t(donor)].lidM <= 0.0 || columns[size_t(over)].lidM <= 0.0
                        || (!openedCells.empty() && (openedCells[size_t(donor)] || openedCells[size_t(over)])))
                        continue;
                    const bool pulling = contact.path.signedAttachedKg > 0.0
                        && contact.path.signedAttachedKg > columns[size_t(donor)].activePullKgPerM * e.length;
                    const double strength = pulling ? PullingStrengthBaseM : farM;
                    if (!(strength > 0.0)) continue;
                    hits.push_back({donor, over, strength});
                }
            }
        };
        if (workers && paths.size() >= 1024 && scanBlocks > 1) workers->parallelFor(scanBlocks, scanPaths);
        else scanPaths(0, scanBlocks);
        for (const auto& hits : shadowBlocks) {
            for (const auto& h : hits) {
                if (!activeDonor[size_t(h.donor)]) {
                    activeDonor[size_t(h.donor)] = 1;
                    activeDonorList.push_back(h.donor);
                }
                overridingCell[size_t(h.over)] = 1;
                donorStrength[size_t(h.donor)] = std::max(donorStrength[size_t(h.donor)], h.strength);
                overridingStrength[size_t(h.over)] = std::max(overridingStrength[size_t(h.over)], h.strength);
                donorDir[size_t(h.donor)] = donorDir[size_t(h.donor)] + (grid.centre[size_t(h.over)] - grid.centre[size_t(h.donor)]);
            }
        }
    }
    // Propagate each trench's back-trench flexural outer-rise shadow strictly across its own
    // computed elastic half-wavelength pi * alpha(T_e) (Watts 2001 Eq. 3.16) over the geometric
    // back-trench half-space (dot(step, dir) < 0), with zero mesh-spacing floor or angle cutoff.
    auto& waveFrontier = sc.waveFrontier;
    auto& nextWaveFrontier = sc.nextWaveFrontier;
    waveFrontier.clear();
    nextWaveFrontier.clear();
    int maxShadowHops = 1;
    if (!activeDonorList.empty()) {
        std::sort(activeDonorList.begin(), activeDonorList.end());
        waveFrontier.reserve(activeDonorList.size() * 2);
        for (int32_t i : activeDonorList) {
            const double dLen = length(donorDir[size_t(i)]);
            if (dLen <= 0.0) continue;
            const double srcShadowM = outerRiseFlexuralHalfWaveM(columns[size_t(i)].intactTeM);
            if (!(srcShadowM > 0.0)) continue;
            const double srcMaxChord = srcShadowM / geometry::PlanetRadius;
            maxShadowHops = std::max(maxShadowHops,
                std::max(1, int(std::ceil(srcShadowM / std::max(1.0, grid.meanSpacing)))));
            const geometry::Vec3 dir = donorDir[size_t(i)] * (1.0 / dLen);
            const double srcStrength = donorStrength[size_t(i)];
            for (uint8_t k = 0; k < grid.degree[size_t(i)]; ++k) {
                const int nb = grid.neighbors[size_t(i)][k];
                const geometry::Vec3 step = grid.centre[size_t(nb)] - grid.centre[size_t(i)];
                const double sLen = length(step);
                if (sLen <= 0.0 || sLen > srcMaxChord) continue;
                if (dot(step, dir) < 0.0) {
                    if (!shadowed[size_t(nb)] || srcStrength > shadowStrength[size_t(nb)]) {
                        shadowed[size_t(nb)] = 1;
                        shadowStrength[size_t(nb)] = std::max(shadowStrength[size_t(nb)], srcStrength);
                        waveFrontier.push_back({nb, i, srcStrength});
                    }
                    shadowDir[size_t(nb)] = shadowDir[size_t(nb)] + dir;
                }
            }
        }
    }
    for (int hop = 1; hop < maxShadowHops && !waveFrontier.empty(); ++hop) {
        nextWaveFrontier.clear();
        for (const auto& node : waveFrontier) {
            const int32_t src = node.src;
            const double dLen = length(donorDir[size_t(src)]);
            if (dLen <= 0.0) continue;
            const double srcMaxChord = outerRiseFlexuralHalfWaveM(columns[size_t(src)].intactTeM) / geometry::PlanetRadius;
            if (!(srcMaxChord > 0.0)) continue;
            const geometry::Vec3 dir = donorDir[size_t(src)] * (1.0 / dLen);
            const geometry::Vec3 srcPos = grid.centre[size_t(src)];
            const int32_t cur = node.cell;
            for (uint8_t k = 0; k < grid.degree[size_t(cur)]; ++k) {
                const int nb = grid.neighbors[size_t(cur)][k];
                const geometry::Vec3 fromSrc = grid.centre[size_t(nb)] - srcPos;
                const double distChord = length(fromSrc);
                if (distChord <= 0.0 || distChord > srcMaxChord) continue;
                if (dot(fromSrc, dir) >= 0.0) continue;
                if (!shadowed[size_t(nb)] || node.strength > shadowStrength[size_t(nb)]) {
                    shadowed[size_t(nb)] = 1;
                    shadowStrength[size_t(nb)] = std::max(shadowStrength[size_t(nb)], node.strength);
                    nextWaveFrontier.push_back({nb, src, node.strength});
                }
                shadowDir[size_t(nb)] = shadowDir[size_t(nb)] + dir;
            }
        }
        waveFrontier.swap(nextWaveFrontier);
    }

    if (anyDisconnectedCell) {
        for (size_t slot = 0; slot < paths.size(); ++slot) {
            auto& contact = paths[slot];
            if (contact.path.pending.empty()) continue;
            const auto& edge = grid.edges[contact.edge];
            // Only thermal or magma disconnection of either host plate detaches a shallow
            // slab directly into the mantle; stalled slabs remain in place to conduct heat
            // or buoyantly exhume back to their donor plate (Gurnis et al. 2004; Stern 2002).
            const bool disconnected = columns[edge.left].lidM <= 0.0 || columns[edge.right].lidM <= 0.0 ||
                (!openedCells.empty() && (openedCells[edge.left] || openedCells[edge.right]));
            if (!disconnected) {
                pathSlot[contact.edge] = int(slot);
                continue;
            }
            const auto rock = slabPathInventory(contact.path);
            recycledBasalt += rock.basalt + rock.basaltSediment + rock.residue;
            sinkingFelsic += rock.felsicSediment;
            retainedWater += rock.shallowWater + rock.buriedWater + rock.shallowFluidWater + rock.buriedFluidWater;
            detachedCarbon += rock.carbonateMol;
            contact.path.pending.clear();
            contact.path.signedAttachedKg = 0.0;
            if (slot < sc.slotDeferredSteps.size()) {
                sc.slotDeferredSteps[slot] = 0;
                sc.slotCachedWater[slot] = -1.0;
            }
        }
    }

    const size_t initialPaths = paths.size();
    sc.stalledDeepPull.resize(initialPaths);
    sc.slotFed.assign(initialPaths, 0);
    sc.slotDipChanged.assign(initialPaths, 0);
    if (isFirstSubstep) {
        sc.slotDeferredSteps.assign(initialPaths, 0);
        sc.slotCachedWater.assign(initialPaths, -1.0);
    } else if (sc.slotDeferredSteps.size() < initialPaths) {
        sc.slotDeferredSteps.resize(initialPaths, 0);
        sc.slotCachedWater.resize(initialPaths, -1.0);
    }

    const bool hasMantleSamples = planet.mantleCellSamples
        && planet.mantleCellSamples->size() == size_t(n)
        && planet.mantle.basis != nullptr;
    const mantle::MantleSampleCache mantleCache = hasMantleSamples
        ? mantle::prepareMantleSampleCache(planet.mantle) : mantle::MantleSampleCache{};
    const bool hasVel = planet.lid.velocity.size() == size_t(n);
    const bool hasMantleTemp = planet.mantleTemp.size() == size_t(n);
    const auto mantleVelAt = [&](int cell) -> geometry::Vec3 {
        if (!hasMantleSamples) return {};
        return mantle::sampleMantleAt(planet.mantle, grid.centre[size_t(cell)],
                                      (*planet.mantleCellSamples)[size_t(cell)], mantleCache).velocity;
    };
    const auto slabDynamicsForEdge = [&](int donor, int overriding, const grid::IcoEdge& edge) -> SlabDynamics {
        const Column& col = columns[size_t(donor)];
        if (!(col.lidM > 0.0)) return {};
        const geometry::Vec3 towardOver = edge.normal * (edge.left == donor ? 1.0 : -1.0);
        const geometry::Vec3 trenchMid = normalized(grid.centre[size_t(edge.left)] + grid.centre[size_t(edge.right)]);
        double overTrenchwardSum = 0.0;
        int overInteriorCount = 0;
        if (hasVel) {
            const geometry::Vec3 overPos = grid.centre[size_t(overriding)];
            const uint8_t deg = grid.degree[size_t(overriding)];
            for (uint8_t k = 0; k < deg; ++k) {
                const int nb = grid.neighbors[size_t(overriding)][k];
                if (nb == donor || columns[size_t(nb)].lidM <= 0.0) continue;
                if (dot(grid.centre[size_t(nb)] - overPos, towardOver) <= 0.0) continue;
                const geometry::Vec3 rel = parallelTransport(planet.lid.velocity[size_t(nb)] - mantleVelAt(nb),
                                                   grid.centre[size_t(nb)], trenchMid);
                overTrenchwardSum += dot(rel, towardOver * -1.0);
                ++overInteriorCount;
            }
            if (overInteriorCount == 0 && columns[size_t(overriding)].lidM > 0.0) {
                const geometry::Vec3 rel = parallelTransport(planet.lid.velocity[size_t(overriding)] - mantleVelAt(overriding),
                                                   overPos, trenchMid);
                overTrenchwardSum = dot(rel, towardOver * -1.0);
                overInteriorCount = 1;
            }
        }
        const double overTrenchwardMPerYr = overInteriorCount > 0 ? (overTrenchwardSum / double(overInteriorCount)) : 0.0;
        double convMPerYr = 0.0;
        if (hasVel) {
            const geometry::Vec3 vDonor = parallelTransport(planet.lid.velocity[size_t(donor)], grid.centre[size_t(donor)], trenchMid);
            const geometry::Vec3 vOver = parallelTransport(planet.lid.velocity[size_t(overriding)], grid.centre[size_t(overriding)], trenchMid);
            convMPerYr = std::max(0.0, dot(vDonor - vOver, towardOver));
        }
        const double ambientK = planet.state.mantlePotentialKelvin
            + (hasMantleTemp ? double(planet.mantleTemp[size_t(donor)]) : 0.0);
        const double viscRatio = std::max(1.0e-6, mantle::mantleSolidViscosityRatio(ambientK));
        return computeSlabDynamics({col.lidM, col.intactTeM, col.sinking.excessKgM2,
                                    overTrenchwardMPerYr, convMPerYr, viscRatio});
    };

    // Refresh per-slab dynamic dip & rollback state deterministically from current serialized
    // planet state on every live contact (guarantees bit-identical checkpoint resumption).
    if (initialPaths > 0) {
        const auto refreshDip = [&](int begin, int end) {
            for (int slot = begin; slot < end; ++slot) {
                auto& contact = paths[size_t(slot)];
                if (contact.path.pending.empty()) continue;
                const auto& edge = grid.edges[size_t(contact.edge)];
                const int other = edge.left == contact.donor ? edge.right : edge.left;
                const SlabDynamics dyn = slabDynamicsForEdge(contact.donor, other, edge);
                if (contact.path.dipRad != dyn.dipRad) sc.slotDipChanged[size_t(slot)] = 1;
                contact.path.dipRad = dyn.dipRad;
                contact.path.rollbackPropensity = dyn.rollbackPropensity;
                contact.path.rollbackSpeedMPerYr = dyn.rollbackSpeedMPerYr;
            }
        };
        if (workers && initialPaths >= 256) workers->parallelFor(int(initialPaths), refreshDip, 64);
        else refreshDip(0, int(initialPaths));
    }
    markSub(prof ? &prof->subPrepUs : nullptr);

    const bool hasSlabPull = !slabPullMass.empty();
    const bool hasSlabWater = !slabWater.empty();
    const bool hasAltered = !planet.crust.alteredCrust.empty();
    const bool hasCompression = !compression.empty();
    const bool hasEdgeFlux = !edgeFlux.empty();
    const bool hasEdgeClosing = !precomputedEdgeClosing.empty();
    const bool hasFaultSlip = planet.tectonics.faultPlasticSlipM.size() == size_t(n);

    const auto phase1 = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            auto& out = blockOuts[size_t(b)];
            const int first = b * SubBlockSize;
            const int last = std::min(first + SubBlockSize, n);
            for (int i = first; i < last; ++i) {
                std::array<double, 6> swept{};
                std::array<bool, 6> staged{};
                std::array<SlabDynamics, 6> candidateDyn{};
                bool anyStaged = false;
                double closingArea = 0.0;
                const Column& column = columns[size_t(i)];
                const auto& rock = column.sinking;
                const double solid = 1.0 - planet.crust.magmaShare[size_t(i)];
                const double cellArea = grid.area[size_t(i)];
                // Solid trench sediment thickness (Lallemand et al. 2024, credits/planet.md):
                // sediment above 625 m scrapes off onto the overriding plate and does not oppose entry.
                const double cellBasaltSed = planet.crust.basaltSediment.empty() ? 0.0 : planet.crust.basaltSediment[size_t(i)];
                const double solidSedM = (planet.crust.sediment[size_t(i)] + cellBasaltSed)
                    * rock.sedimentShare / cellArea;
                const double entryScrapedShare = (hasEdgeFlux && solidSedM > petrology::TrenchSedimentCapacityM)
                    ? (1.0 - petrology::TrenchSedimentCapacityM / solidSedM) : 0.0;
                const double scrapedSedExcessKgM2 = entryScrapedShare
                    * (isostasy::sedimentVolume(planet, size_t(i)) * rock.sedimentShare / cellArea)
                    * (petrology::SedimentDensity - mantle::MantleDensity);
                const double entryExcessKgM2 = rock.excessKgM2 - scrapedSedExcessKgM2;
                const double entryEclogiteExcessKgM2 = rock.eclogiteExcessKgM2 - scrapedSedExcessKgM2;
                // Dimensionless Archimedes negative density contrast ratio (Cloos 1993; Stern 2002).
                const double buoyancy = (column.lidM > 0.0 && entryExcessKgM2 > 0.0)
                    ? std::clamp(solid * entryExcessKgM2 / (mantle::MantleDensity * column.lidM), 0.0, 1.0)
                    : 0.0;
                // Mature oceanic lithosphere becomes spontaneously coherent for deep subduction
                // once thermal contraction of its sub-Moho mantle root exceeds crustal buoyancy
                // (rock.excessKgM2 > 0; Archimedes criterion, Cloos 1993; Stern 2002, credits/planet.md);
                // younger buoyant plates only enter forced subduction against more buoyant neighbors.
                const bool coherentSlab = !rock.continental && rock.excessKgM2 > 0.0;
                const bool deepNegBuoyant = coherentSlab && solid > 0.0 && entryEclogiteExcessKgM2 > 0.0;
                const uint8_t deg = grid.degree[size_t(i)];
                if (column.lidM > 0.0 && (openedCells.empty() || !openedCells[size_t(i)])) {
                    int bestEdge = -1;
                    int secondEdge = -1;
                    double bestSlide = 0.0;
                    double secondSlide = 0.0;
                    std::array<double, 6> candidateSlide{};
                    std::array<bool, 6> candidateStaged{};
                    for (uint8_t k = 0; k < deg; ++k) {
                        const int edgeIndex = grid.cellEdges[size_t(i)][k];
                        const int slot = pathSlot.empty() ? -1 : pathSlot[size_t(edgeIndex)];
                        const double preClosing = hasEdgeClosing ? precomputedEdgeClosing[size_t(edgeIndex)] : 1.0;
                        // Fast early-exit for unclaimed diverging/neutral edges before touching columns[other].
                        if (slot < 0 && hasEdgeClosing && preClosing <= 0.0) continue;
                        const int other = grid.neighbors[size_t(i)][k];
                        if (columns[size_t(other)].lidM <= 0.0 || (!openedCells.empty() && openedCells[size_t(other)])) continue;
                        const bool established = (establishedMask[size_t(i)] & uint8_t(1u << k)) != 0;
                        bool canOpenNewSlot = false;
                        if (slot >= 0) {
                            if (paths[size_t(slot)].donor != i) continue;
                            staged[k] = true;
                            anyStaged = true;
                            if (hasEdgeClosing && preClosing <= 0.0) continue;
                            // Close continental-subduction leak (W3-C2): once buoyant continental
                            // crust arrives at an existing trench slot, stop feeding new rock
                            // into the slab so the stalled slab delivers or rebounds cleanly.
                            if (rock.continental) continue;
                            const auto& existing = paths[size_t(slot)].path;
                            // Stop feeding non-pulling cracks superseded by a strictly deeper or
                            // actively pulling trench within its flexural outer-rise half-wavelength
                            // pi * alpha(T_e) (Watts 2001 Eq. 3.16), focusing convergence onto the
                            // dominant trench without arbitrary distance cutoffs.
                            const double ownFarM = existing.pending.empty() ? 0.0 : existing.pending.front().farM;
                            const bool ownPulling = existing.signedAttachedKg > 0.0
                                && existing.signedAttachedKg > column.activePullKgPerM * grid.edges[size_t(edgeIndex)].length;
                            if (!established && !ownPulling
                                && (overridingStrength[size_t(i)] > ownFarM
                                    || (!columns[size_t(other)].sinking.continental
                                        && shadowStrength[size_t(i)] > ownFarM
                                        && overridingStrength[size_t(other)] <= ownFarM))) {
                                continue;
                            }
                        } else {
                            if (hasCompression && rock.continental) continue;
                            if (!established) {
                                if (rock.continental) continue;
                                // Preserve one-sided trench polarity and block parallel back-trench
                                // ocean-ocean checkerboard rows behind an active pulling slab.
                                if (overridingCell[size_t(i)]) continue;
                                if (!columns[size_t(other)].sinking.continental) {
                                    if (rock.wholeColumnExcessKgM2 <= columns[size_t(other)].sinking.wholeColumnExcessKgM2) continue;
                                    if (shadowed[size_t(i)] && !overridingCell[size_t(other)]) continue;
                                }
                            }
                            bool otherEst = false;
                            for (uint8_t ok = 0; ok < grid.degree[size_t(other)]; ++ok) {
                                if (grid.cellEdges[size_t(other)][ok] == edgeIndex) {
                                    otherEst = (establishedMask[size_t(other)] & uint8_t(1u << ok)) != 0;
                                    break;
                                }
                            }
                            // Strictly antisymmetric ownership so at most one endpoint can open a
                            // new staged path on an unclaimed edge across parallel blocks.
                            const bool otherCont = columns[size_t(other)].sinking.continental;
                            const double otherEx = columns[size_t(other)].sinking.wholeColumnExcessKgM2;
                            canOpenNewSlot = (established != otherEst) ? established
                                : (rock.continental != otherCont) ? !rock.continental
                                : (rock.wholeColumnExcessKgM2 != otherEx) ? (rock.wholeColumnExcessKgM2 > otherEx)
                                : (i < other);
                            if (hasCompression && !canOpenNewSlot) continue;
                        }
                        const auto& edge = grid.edges[size_t(edgeIndex)];
                        const double closing = hasEdgeClosing
                            ? preClosing
                            : dot(planet.lid.velocity[size_t(edge.left)] - planet.lid.velocity[size_t(edge.right)], edge.normal);
                        if (closing <= 0.0) continue;
                        const bool hasLocalized = !localizedClosing.empty();
                        const double localClosing = hasLocalized ? localizedClosing[size_t(edgeIndex)] : closing;
                        const bool localizedFault = !hasLocalized || localClosing > 0.0;
                        const double deepPull = hasSlabPull ? slabPullMass[size_t(i)][k] : 0.0;
                        if (!hasCompression && !staged[k] && established && buoyancy > 0.0) {
                            swept[k] = closing * edge.length * buoyancy;
                        } else if (hasCompression && (staged[k] || (column.sinkingLidM > 0.0 && (deepNegBuoyant || entryExcessKgM2 > columns[size_t(other)].sinking.excessKgM2)))) {
                            const double damage = std::max(planet.tectonics.damage[size_t(i)], planet.tectonics.damage[size_t(other)]);
                            const double faultSlip = hasFaultSlip
                                ? std::max(double(planet.tectonics.faultPlasticSlipM[size_t(i)]),
                                           double(planet.tectonics.faultPlasticSlipM[size_t(other)]))
                                : 0.0;
                            const double attached = deepPull + (slot >= 0 ? paths[size_t(slot)].path.signedAttachedKg : 0.0);
                            double slide = 0.0;
                            // Unified physical slab transit (W3-C2): all subducting lithosphere
                            // overcomes the actual bending/buoyancy barrier in forcedSlideM using
                            // the sinking package's true excessKgM2 (felsic cover is scraped off
                            // onto the overriding plate, while rock.continental blocks buoyant
                            // continents) and true attached buoyancy, transiting SlabPath without bypasses.
                            if ((staged[k] || canOpenNewSlot) &&
                                (staged[k] || established || (localizedFault && (coherentSlab || rock.wholeColumnExcessKgM2 > columns[size_t(other)].sinking.wholeColumnExcessKgM2)))) {
                                const SlabDynamics dyn = slabDynamicsForEdge(i, other, edge);
                                candidateDyn[k] = dyn;
                                slide = forcedSlideM(edge, compression[size_t(edgeIndex)], column.lidM, column.intactTeM,
                                                     damage, faultSlip, entryExcessKgM2, attached,
                                                     closing * dtYears * solid, dyn.dipRad);
                                candidateSlide[k] = slide;
                                candidateStaged[k] = staged[k] || (canOpenNewSlot && slide > 0.0);
                            }
                            if (slide > bestSlide) {
                                const bool bestWasEligible = bestEdge >= 0
                                    && (staged[size_t(bestEdge)] || (establishedMask[size_t(i)] & uint8_t(1u << bestEdge)) != 0);
                                if (bestWasEligible && bestSlide > secondSlide) {
                                    secondSlide = bestSlide;
                                    secondEdge = bestEdge;
                                }
                                bestSlide = slide;
                                bestEdge = k;
                            } else if (slide > secondSlide && (staged[k] || established)) {
                                secondSlide = slide;
                                secondEdge = k;
                            }
                        }
                    }
                    for (uint8_t k = 0; k < deg; ++k) {
                        // Sustain up to 2 faces on curved trenches (bestEdge + established/staged secondEdge),
                        // plus already-staged paths that have not been superseded above.
                        if (candidateSlide[k] > 0.0 && (int(k) == bestEdge || int(k) == secondEdge || staged[k])) {
                            const int edgeIndex = grid.cellEdges[size_t(i)][k];
                            const auto& edge = grid.edges[size_t(edgeIndex)];
                            swept[k] = candidateSlide[k] * edge.length / dtYears;
                            staged[k] = candidateStaged[k];
                            if (staged[k]) anyStaged = true;
                        }
                        if (swept[k] > 0.0 && hasEdgeFlux) {
                            const int edgeIndex = grid.cellEdges[size_t(i)][k];
                            out.fluxDeducts.push_back({edgeIndex, swept[k]});
                        }
                        closingArea += swept[k];
                    }
                }

                const double area = grid.area[size_t(i)];
                double sinking = 0.0;
                double enteredMass = 0.0;
                double fullBasaltM = 0.0;
                double attachedBasalt = 0.0;
                double basalt = 0.0;
                double basaltSediment = 0.0;
                double felsicSediment = 0.0;
                double scrapedFelsic = 0.0;
                double scrapedBasaltSed = 0.0;
                double residue = 0.0;
                double preFelsicM = 0.0;
                double preSedM = 0.0;
                tectonics::SlabWater withdrawn;
                if (closingArea > 0.0) {
                    sinking = -core::approx::expm1(-dtYears * closingArea / area);
                    const double activeExcess = !hasCompression ? std::max(0.0, rock.excessKgM2)
                        : std::max(0.0, std::max(entryExcessKgM2, rock.eclogiteExcessKgM2 - scrapedSedExcessKgM2));
                    enteredMass = sinking * area * activeExcess;
                    if (hasLid) {
                        planet.lid.solidLid[size_t(i)] = float(column.lidM - column.sinkingLidM * sinking);
                        out.remainingLid += area * planet.lid.solidLid[size_t(i)];
                        out.surfaceArea += area;
                    }
                    preFelsicM = planet.crust.felsic[size_t(i)] / area;
                    preSedM = isostasy::sedimentVolume(planet, size_t(i)) / area;
                    fullBasaltM = planet.crust.basalt[size_t(i)] / area;
                    attachedBasalt = planet.crust.basalt[size_t(i)] * rock.basaltShare;
                    basalt = attachedBasalt * sinking;
                    const double sedimentShare = sinking * rock.sedimentShare;
                    // Partition trench sediment by subduction channel capacity (625 m median solid
                    // thickness, Lallemand et al. 2024; Clift & Vannucchi 2004, credits/planet.md):
                    // both felsic and basaltic sediment scrape off proportionally above capacity.
                    const double totalBasaltSediment = planet.crust.basaltSediment[size_t(i)] * sedimentShare;
                    const double totalFelsicSediment = planet.crust.sediment[size_t(i)] * sedimentShare;
                    scrapedBasaltSed = hasEdgeFlux ? entryScrapedShare * totalBasaltSediment : 0.0;
                    const double scrapedFelsicSediment = hasEdgeFlux ? entryScrapedShare * totalFelsicSediment : 0.0;
                    basaltSediment = totalBasaltSediment - scrapedBasaltSed;
                    felsicSediment = totalFelsicSediment - scrapedFelsicSediment;
                    scrapedFelsic = hasEdgeFlux ? planet.crust.felsic[size_t(i)] * sinking + scrapedFelsicSediment : 0.0;
                    if (hasEdgeFlux) planet.crust.felsic[size_t(i)] -= planet.crust.felsic[size_t(i)] * sinking;
                    if (hasAltered && sinking > 0.0) {
                        auto& altered = planet.crust.alteredCrust[size_t(i)];
                        residue = altered.residue * (sinking * rock.residueShare);
                        altered.residue -= residue;
                        withdrawn = withdrawSlabHydration(altered, area, planet.crust.basalt[size_t(i)], attachedBasalt, sinking);
                        out.sinkingWater += withdrawn.shallow + withdrawn.buried;
                    }
                    planet.crust.basalt[size_t(i)] -= basalt;
                    planet.crust.basaltSediment[size_t(i)] -= totalBasaltSediment;
                    planet.crust.sediment[size_t(i)] -= totalFelsicSediment;
                } else {
                    if (hasLid) {
                        out.remainingLid += area * planet.lid.solidLid[size_t(i)];
                        out.surfaceArea += area;
                    }
                    if (!anyStaged && !hasDeepSlab[size_t(i)]) continue;
                }

                for (uint8_t k = 0; k < deg; ++k) {
                    double& slab = planet.tectonics.slabBasalt[size_t(i)][k];
                    const double share = closingArea > 0.0 ? swept[k] / closingArea : 0.0;
                    if (staged[k]) {
                        const double recycled = slab * drained;
                        out.recycledBasalt += recycled;
                        if (scrapedFelsic > 0.0 && share > 0.0)
                            out.accreted.emplace_back(grid.neighbors[size_t(i)][k], scrapedFelsic * share);
                        if (scrapedBasaltSed > 0.0 && share > 0.0)
                            out.accretedBasaltSed.emplace_back(grid.neighbors[size_t(i)][k], scrapedBasaltSed * share);
                        const int edgeIndex = grid.cellEdges[size_t(i)][k];
                        const double depth = share > 0.0
                            ? sinking * area * share / grid.edges[size_t(edgeIndex)].length
                            : 0.0;
                        if (depth > 0.0) {
                            const double localMantleK = planet.state.mantlePotentialKelvin + planet.mantleTemp[size_t(i)];
                            const double compVal = hasCompression ? compression[size_t(edgeIndex)] : 0.0;
                            const double deepPullVal = hasSlabPull ? slabPullMass[size_t(i)][k] : 0.0;
                            const double localSurface = planet.climate.surfaceKelvin + planet.state.surfaceThermalResponse * planet.mantleTemp[size_t(i)];
                            const double lavaM = planet.crust.magmaticCrust.empty() ? 0.0 : (planet.crust.magmaticCrust[size_t(i)].lava.volume / area);
                            const double basaltTop = lavaM + preSedM + preFelsicM;
                            const double solidBasaltM = attachedBasalt / area;
                            const double overburdenMass = lavaM * (petrology::BasaltDensity * 0.90) + preSedM * petrology::SedimentDensity + preFelsicM * petrology::FelsicDensity;
                            const double topPressure = ocean::surfaceOverburden(planet, size_t(i)) + physics::Gravity * overburdenMass;
                            const double lidBaseK = std::min(mantle::PrimordialSolidusK, std::max(localSurface, localMantleK));
                            const double topShare = column.lidM > 0.0 ? std::clamp(basaltTop / column.lidM, 0.0, 1.0) : 0.0;
                            const double baseShare = column.lidM > 0.0 ? std::clamp((basaltTop + solidBasaltM) / column.lidM, 0.0, 1.0) : 0.0;
                            const double basaltTopK = std::fma(topShare, lidBaseK - localSurface, localSurface);
                            const double basaltBaseK = std::fma(baseShare, lidBaseK - localSurface, localSurface);
                            const double basaltKelvin = 0.5 * (basaltTopK + basaltBaseK);
                            const double basaltSpanK = std::max(0.0, basaltBaseK - basaltTopK);
                            const double upperBasaltM = std::min(fullBasaltM, petrology::CrustHydrationDepthM);
                            const double shallowBasaltShare = solidBasaltM > 0.0
                                ? std::clamp(upperBasaltM / solidBasaltM, 0.0, 1.0) : -1.0;
                            const double carbonate = (basalt + basaltSediment) * share * carbonatePerMafic;
                            out.shallowCarbon += carbonate;
                            out.staged.push_back({
                                i, k, edgeIndex, pathSlot[size_t(edgeIndex)], depth,
                                localMantleK, recycled, compVal, deepPullVal,
                                candidateDyn[k].dipRad, candidateDyn[k].rollbackPropensity,
                                candidateDyn[k].rollbackSpeedMPerYr,
                                {{basalt * share, basaltSediment * share, felsicSediment * share, residue * share,
                                  withdrawn.shallow * share, withdrawn.buried * share, 0.0, 0.0, carbonate},
                                 topPressure, topPressure + physics::Gravity * petrology::BasaltDensity * solidBasaltM,
                                 basaltKelvin, basaltSpanK, shallowBasaltShare,
                                 sinking * area * share * rock.thermalExcessKgM2, column.sinkingLidM}
                            });
                        } else {
                            // Stalled existing slot (depth == 0): advanceSlabPath/retreatSlabPath never
                            // delivers to deep slab, so decay deep slab stocks directly in parallel here
                            // and record pre-drain deep pull for Phase 2B buoyancy/retraction check.
                            const int slot = pathSlot[size_t(edgeIndex)];
                            if (slot >= 0) sc.stalledDeepPull[size_t(slot)] = hasSlabPull ? slabPullMass[size_t(i)][k] : 0.0;
                            if (recycled > 0.0) slab -= recycled;
                            if (hasSlabPull) {
                                double& mass = slabPullMass[size_t(i)][k];
                                if (mass != 0.0) {
                                    const int other = grid.neighbors[size_t(i)][k];
                                    const bool connected = column.lidM > 0.0 && columns[size_t(other)].lidM > 0.0
                                        && (openedCells.empty() || (!openedCells[size_t(i)] && !openedCells[size_t(other)]));
                                    mass = connected ? std::max(0.0, mass * (1.0 - drained)) : 0.0;
                                }
                            }
                            double released = 0.0;
                            if (hasSlabWater) {
                                auto& water = slabWater[size_t(i)][k];
                                if (water.shallow != 0.0 || water.buried != 0.0) {
                                    const double bShallow = water.shallow * drained;
                                    const double bBuried = water.buried * drained;
                                    water.shallow -= bShallow;
                                    water.buried -= bBuried;
                                    out.remainingWater += water.shallow + water.buried;
                                    const double legacyReturned = hasCompression
                                        ? 0.0 : (bShallow * shallowReturn + bBuried * buriedReturn);
                                    released = legacyReturned;
                                    out.returnedWater += released;
                                    out.retainedWater += (bShallow + bBuried) - legacyReturned;
                                }
                            }
                            if (recycled > 0.0 || released > 0.0) {
                                const int side = grid.edges[size_t(edgeIndex)].left == i ? 0 : 1;
                                const double evDip = slot >= 0 ? paths[size_t(slot)].path.dipRad : petrology::SlabDefaultDipRad;
                                out.arcEvents.push_back({edgeIndex, side, recycled, released, evDip});
                            }
                        }
                    } else {
                        if (share == 0.0 && slab == 0.0
                            && (!hasSlabPull || slabPullMass[size_t(i)][k] == 0.0)
                            && (!hasSlabWater || (slabWater[size_t(i)][k].shallow == 0.0
                                                  && slabWater[size_t(i)][k].buried == 0.0))) {
                            continue;
                        }
                        const double recycled = slab * drained;
                        out.recycledBasalt += recycled;
                        if (scrapedFelsic > 0.0 && share > 0.0)
                            out.accreted.emplace_back(grid.neighbors[size_t(i)][k], scrapedFelsic * share);
                        if (scrapedBasaltSed > 0.0 && share > 0.0)
                            out.accretedBasaltSed.emplace_back(grid.neighbors[size_t(i)][k], scrapedBasaltSed * share);
                        const tectonics::SlabPathMaterial material{basalt * share, basaltSediment * share, felsicSediment * share,
                                                        residue * share, withdrawn.shallow * share, withdrawn.buried * share};
                        const double deliveredExcessKg = enteredMass * share;
                        out.sunkMaficHost += (basalt + basaltSediment) * share;
                        slab += material.basalt + material.basaltSediment + material.residue - recycled;
                        out.sinkingFelsic += material.felsicSediment;
                        if (hasSlabPull) {
                            double& mass = slabPullMass[size_t(i)][k];
                            const int other = grid.neighbors[size_t(i)][k];
                            const bool connected = column.lidM > 0.0 && columns[size_t(other)].lidM > 0.0
                                && (openedCells.empty() || (!openedCells[size_t(i)] && !openedCells[size_t(other)]));
                            mass = connected ? std::max(0.0, mass * (1.0 - drained) + deliveredExcessKg) : 0.0;
                        } else if (deliveredExcessKg != 0.0 && column.lidM > 0.0) {
                            out.pullInits.push_back({i, k, deliveredExcessKg});
                        }
                        double released = 0.0;
                        if (hasSlabWater) {
                            auto& water = slabWater[size_t(i)][k];
                            const double bShallow = water.shallow * drained;
                            const double bBuried = water.buried * drained;
                            water.shallow += material.shallowWater - bShallow;
                            water.buried += material.buriedWater - bBuried;
                            out.remainingWater += water.shallow + water.buried;
                            // When hasCompression is true, slabWater holds residual mineral-bound water
                            // that survived Hacker (2008) dehydration and subducts to the deep mantle.
                            const double legacyReturned = hasCompression
                                ? 0.0 : (bShallow * shallowReturn + bBuried * buriedReturn);
                            released = legacyReturned;
                            out.returnedWater += released;
                            out.retainedWater += (bShallow + bBuried) - legacyReturned;
                        }
                        if (recycled > 0.0 || released > 0.0) {
                            const int32_t edge = grid.cellEdges[size_t(i)][k];
                            const int side = grid.edges[size_t(edge)].left == i ? 0 : 1;
                            const double evDip = (hasCompression && column.lidM > 0.0)
                                ? slabDynamicsForEdge(i, grid.neighbors[size_t(i)][k], grid.edges[size_t(edge)]).dipRad
                                : petrology::SlabDefaultDipRad;
                            out.arcEvents.push_back({edge, side, recycled, released, evDip});
                        }
                    }
                }
            }
        }
    };
    if (workers && n >= 4096 && blockCount > 1) workers->parallelFor(blockCount, phase1);
    else phase1(0, blockCount);
    markSub(prof ? &prof->subPhase1Us : nullptr);

    // Collect sparse active feeding jobs, apply flux deductions / accreted felsic / block totals in fixed order.
    auto& allStaged = sc.allStaged;
    allStaged.clear();
    size_t stagedCount = 0;
    for (const auto& out : blockOuts) stagedCount += out.staged.size();
    allStaged.reserve(stagedCount);
    bool anyArcEvents = false;
    for (auto& out : blockOuts) {
        sinkingFelsic += out.sinkingFelsic;
        recycledBasalt += out.recycledBasalt;
        sinkingWater += out.sinkingWater;
        remainingWater += out.remainingWater;
        returnedWater += out.returnedWater;
        retainedWater += out.retainedWater;
        remainingLid += out.remainingLid;
        surfaceArea += out.surfaceArea;
        sunkMaficHost += out.sunkMaficHost;
        shallowCarbon += out.shallowCarbon;
        // Frame-invariant trench edge-flux deduction (W3-C2): cancel cross-trench advection
        // up to the subducted convergence rate regardless of whether the subducting plate
        // moves into the trench or the overriding plate advances over a stationary slab.
        for (const auto& fd : out.fluxDeducts) {
            const double ef = edgeFlux[size_t(fd.edgeIndex)];
            if (ef != 0.0) {
                const double efSign = ef > 0.0 ? 1.0 : -1.0;
                edgeFlux[size_t(fd.edgeIndex)] = ef - efSign * std::min(std::abs(ef), fd.swept);
            }
        }
        for (const auto& [cell, f] : out.accreted) planet.crust.felsic[size_t(cell)] += f;
        for (const auto& [cell, bs] : out.accretedBasaltSed) planet.crust.basaltSediment[size_t(cell)] += bs;
        for (const auto& pi : out.pullInits) {
            if (slabPullMass.empty()) slabPullMass.resize(size_t(n));
            slabPullMass[size_t(pi.cell)][pi.side] += pi.mass;
        }
        if (!out.arcEvents.empty()) anyArcEvents = true;
        for (auto& job : out.staged) {
            int& slot = pathSlot[size_t(job.edgeIndex)];
            if (slot < 0) {
                slot = int(paths.size());
                paths.push_back({job.cell, job.edgeIndex, {}});
            } else if (paths[size_t(slot)].donor != job.cell) {
                throw std::logic_error("duplicate staged subduction donor on one edge");
            }
            paths[size_t(slot)].path.dipRad = job.dipRad;
            paths[size_t(slot)].path.rollbackPropensity = job.rollbackPropensity;
            paths[size_t(slot)].path.rollbackSpeedMPerYr = job.rollbackSpeedMPerYr;
            if (size_t(slot) < initialPaths) sc.slotFed[size_t(slot)] = 1;
            job.slot = slot;
            allStaged.push_back(job);
        }
    }
    // Commit Phase 1 bound-water withdrawals before Phase 2 reattaches exhumed slab
    // water to planet.alteredCrust, so exhaustion rounding never inspects post-return stock.
    releaseBoundWater(planet, sinkingWater, CrustWaterDestination::Slab);

    // Explicitly bound shallow-slab carbonate against available surface carbonateMol before
    // Phase 2 stages parcels into underthrust paths, eliminating any silent conservation clamp.
    const double initialCarbonate = planet.carbon.carbonateMol;
    if (shallowCarbon > initialCarbonate && shallowCarbon > 0.0) {
        const double scale = initialCarbonate / shallowCarbon;
        shallowCarbon = 0.0;
        for (auto& job : allStaged) {
            job.intake.material.carbonateMol *= scale;
            shallowCarbon += job.intake.material.carbonateMol;
        }
        if (shallowCarbon > initialCarbonate) shallowCarbon = initialCarbonate;
    }

    // Phase 2A: advance active feeding slab paths in parallel (each job owns a unique slot).
    auto& deliveries = sc.deliveries;
    deliveries.assign(allStaged.size(), SlabPathAdvance{});
    const auto phase2Active = [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const auto& job = allStaged[size_t(idx)];
            const size_t slotIdx = size_t(job.slot);
            if (slotIdx < sc.slotDeferredSteps.size() && sc.slotDeferredSteps[slotIdx] > 0) {
                advanceSlabPathStalled(paths[slotIdx].path, dtYears * double(sc.slotDeferredSteps[slotIdx]), job.ambientK);
                sc.slotDeferredSteps[slotIdx] = 0;
                sc.slotCachedWater[slotIdx] = -1.0;
            }
            deliveries[size_t(idx)] = advanceSlabPath(paths[slotIdx].path, job.depth, job.intake,
                                                      dtYears, job.ambientK);
        }
    };
    if (workers && allStaged.size() >= 64) workers->parallelFor(int(allStaged.size()), phase2Active, 32);
    else phase2Active(0, int(allStaged.size()));

    // Phase 2B: conductively hold or buoyantly exhume stalled existing paths directly in
    // cache-linear slot order, while summing remaining water of [0, initialPaths) in parallel.
    // Stalled non-retracting slots are deferred across intermediate substeps and advanced once
    // on finalizePaths (or caught up in phase2Active if they resume feeding on a later substep).
    constexpr size_t PathBlockSize = 64;
    const int pathBlocks = int((initialPaths + PathBlockSize - 1) / PathBlockSize);
    auto& stalledBlocks = sc.stalledBlocks;
    if (stalledBlocks.size() != size_t(pathBlocks)) stalledBlocks.resize(size_t(pathBlocks));
    for (auto& sb : stalledBlocks) sb.reset();
    const auto phase2Stalled = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            auto& bOut = stalledBlocks[size_t(b)];
            const size_t first = size_t(b) * PathBlockSize;
            const size_t last = std::min(first + PathBlockSize, initialPaths);
            for (size_t slot = first; slot < last; ++slot) {
                auto& contact = paths[slot];
                auto& path = contact.path;
                if (path.pending.empty()) {
                    sc.slotDeferredSteps[slot] = 0;
                    sc.slotCachedWater[slot] = -1.0;
                    continue;
                }
                if (!sc.slotFed[slot]) {
                    bool canQuickDefer = false;
                    if (!finalizePaths && !sc.slotDipChanged[slot] && path.signedAttachedKg >= 0.0) {
                        double sumThermal = 0.0;
                        for (const auto& parcel : path.pending)
                            sumThermal += std::max(0.0, parcel.intake.thermalExcessKg);
                        canQuickDefer = (path.signedAttachedKg - sumThermal) >= 0.0;
                    }
                    if (canQuickDefer) {
                        if (sc.slotCachedWater[slot] < 0.0) {
                            double w = 0.0;
                            for (const auto& parcel : path.pending) {
                                const auto& pm = parcel.intake.material;
                                w += pm.shallowWater + pm.buriedWater + pm.shallowFluidWater + pm.buriedFluidWater;
                            }
                            sc.slotCachedWater[slot] = w;
                        }
                        ++sc.slotDeferredSteps[slot];
                        bOut.pathWater += sc.slotCachedWater[slot];
                        continue;
                    }
                    const int i = contact.donor;
                    const double ambientK = planet.state.mantlePotentialKelvin + planet.mantleTemp[size_t(i)];
                    if (sc.slotDeferredSteps[slot] > 0) {
                        advanceSlabPathStalled(path, dtYears * double(sc.slotDeferredSteps[slot]), ambientK);
                        sc.slotDeferredSteps[slot] = 0;
                    }
                    sc.slotCachedWater[slot] = -1.0;
                    double retractM = 0.0;
                    double edgeLen = 0.0;
                    if (hasCompression && path.signedAttachedKg < 0.0) {
                        const auto& edge = grid.edges[size_t(contact.edge)];
                        edgeLen = edge.length;
                        const double rawComp = compression[size_t(contact.edge)];
                        const double deepExcessKg = sc.stalledDeepPull[slot];
                        double effComp = 0.0;
                        if (rawComp > 0.0) {
                            const int other = edge.left == i ? edge.right : edge.left;
                            const double ownFarM = path.pending.front().farM;
                            // Shallow stalled basaltic slabs (< slabArcPathM(dip)) that warm past the
                            // ~800 C (1073.15 K) amphibolite/ductile-softening threshold (Rapp &
                            // Watson 1995; Mackwell et al. 1998) or are superseded by a deeper or
                            // pulling trench within pi * alpha(T_e) unbend back to their donor plate.
                            const bool thermallySoftened = ownFarM < slabArcPathM(path.dipRad)
                                && path.pending.front().intake.basaltKelvin >= 1073.15;
                            const bool superseded = deepExcessKg <= 0.0
                                && (thermallySoftened
                                    || overridingStrength[size_t(i)] > ownFarM
                                    || (!columns[size_t(other)].sinking.continental
                                        && shadowStrength[size_t(i)] > ownFarM
                                        && overridingStrength[size_t(other)] <= ownFarM));
                            if (!superseded) effComp = rawComp;
                        }
                        retractM = retractingSlideM(edge, effComp, deepExcessKg, path, dtYears);
                    }
                    if (retractM > 0.0) {
                        auto ret = retreatSlabPath(path, retractM, edgeLen, dtYears, ambientK);
                        bOut.pathWater += ret.remainingWaterM3;
                        bOut.retracts.push_back({i, ret});
                    } else {
                        bOut.pathWater += advanceSlabPathStalled(path, dtYears, ambientK);
                    }
                } else {
                    for (const auto& parcel : path.pending) {
                        const auto& pm = parcel.intake.material;
                        bOut.pathWater += pm.shallowWater + pm.buriedWater + pm.shallowFluidWater + pm.buriedFluidWater;
                    }
                }
            }
        }
    };
    if (workers && initialPaths >= 64 && pathBlocks > 1) workers->parallelFor(pathBlocks, phase2Stalled);
    else phase2Stalled(0, pathBlocks);
    markSub(prof ? &prof->subPhase2Us : nullptr);

    // Apply sparse stalled retractions and block-reduced path water in fixed slot order.
    for (const auto& sb : stalledBlocks) {
        remainingWater += sb.pathWater;
        for (const auto& item : sb.retracts) {
            const int i = item.cell;
            const auto& ret = item.ret;
            const auto& rm = ret.material;
            const double retBoundWater = rm.shallowWater + rm.buriedWater;
            const double retFluidWater = rm.shallowFluidWater + rm.buriedFluidWater;
            if (rm != tectonics::SlabPathMaterial{} || ret.lidVolumeM3 > 0.0) {
                planet.crust.basalt[size_t(i)] += rm.basalt;
                planet.crust.basaltSediment[size_t(i)] += rm.basaltSediment;
                planet.crust.sediment[size_t(i)] += rm.felsicSediment;
                if (rm.residue > 0.0 || retBoundWater > 0.0) {
                    if (planet.crust.alteredCrust.empty()) planet.crust.alteredCrust.resize(size_t(n));
                    auto& altered = planet.crust.alteredCrust[size_t(i)];
                    altered.residue += rm.residue;
                    altered.shallowWater += rm.shallowWater;
                    altered.buriedWater += rm.buriedWater;
                }
                reattachedWater += retBoundWater;
                if (retFluidWater > 0.0) {
                    returnedWater += retFluidWater;
                    if (!planet.ocean.marineCellM3.empty()) ocean::placeSurfaceWater(planet, size_t(i), retFluidWater);
                }
                reattachedCarbon += rm.carbonateMol;
                if (hasLid && ret.lidVolumeM3 > 0.0) {
                    const double area = grid.area[size_t(i)];
                    const double prevLid = planet.lid.solidLid[size_t(i)];
                    planet.lid.solidLid[size_t(i)] = float(prevLid + ret.lidVolumeM3 / area);
                    remainingLid += (double(planet.lid.solidLid[size_t(i)]) - prevLid) * area;
                }
            }
        }
    }
    for (size_t slot = initialPaths; slot < paths.size(); ++slot) {
        for (const auto& parcel : paths[slot].path.pending) {
            const auto& pm = parcel.intake.material;
            remainingWater += pm.shallowWater + pm.buriedWater + pm.shallowFluidWater + pm.buriedFluidWater;
        }
    }

    const bool placeMarineArcWater = !planet.ocean.marineCellM3.empty();
    if (placeMarineArcWater && sc.stepArcWater.size() != size_t(n)) sc.stepArcWater.assign(size_t(n), 0.0);
    sc.touchedArcCells.clear();
    std::vector<int32_t>* touchedPtr = placeMarineArcWater ? &sc.touchedArcCells : nullptr;
    std::vector<double>* stepWaterPtr = placeMarineArcWater ? &sc.stepArcWater : nullptr;

    const auto arcWedgeFor = [&](int32_t edgeIndex, int side, double dipRad) -> grid::TriangleSample {
        if (dipRad == petrology::SlabDefaultDipRad) {
            if (!arcGeometry || arcGeometry->grid != planet.grid)
                arcGeometry = buildArcGeometry(planet.grid, workers);
            return arcGeometry->wedge[size_t(edgeIndex)][side];
        }
        return projectArcWedge(grid, edgeIndex, side, slabArcOffsetM(dipRad));
    };

    for (size_t idx = 0; idx < allStaged.size(); ++idx) {
        const auto& job = allStaged[idx];
        const int i = job.cell;
        const uint8_t k = job.side;
        const auto& delivery = deliveries[idx];
        const auto& material = delivery.delivered;
        arrivingCarbon += material.carbonateMol;
        arcDissolvedCarbon += delivery.dissolvedCarbonateMol;
        planet.tectonics.slabBasalt[size_t(i)][k] += material.basalt + material.basaltSediment + material.residue - job.recycled;
        if (delivery.deliveredExcessKg != 0.0 && slabPullMass.empty()) slabPullMass.resize(size_t(n));
        if (!slabPullMass.empty()) {
            double& mass = slabPullMass[size_t(i)][k];
            mass = columns[size_t(i)].lidM > 0.0 ? std::max(0.0, mass * (1.0 - drained) + delivery.deliveredExcessKg) : 0.0;
        }
        // Hacker (2008), credits/planet.md: pore fluid liberated during 0-100 km descent
        // arrives directly at the arc base (available immediately for sediment melting and
        // wedge fluxing), while surviving mineral-bound water drains into the deep mantle.
        double released = material.shallowFluidWater + material.buriedFluidWater;
        if (hasSlabWater) {
            auto& water = slabWater[size_t(i)][k];
            const double bShallow = water.shallow * drained;
            const double bBuried = water.buried * drained;
            water.shallow += material.shallowWater - bShallow;
            water.buried += material.buriedWater - bBuried;
            remainingWater += water.shallow + water.buried;
            const double legacyReturned = hasCompression
                ? 0.0 : (bShallow * shallowReturn + bBuried * buriedReturn);
            released += legacyReturned;
            retainedWater += (bShallow + bBuried) - legacyReturned;
        } else if (material.shallowWater > 0.0 || material.buriedWater > 0.0) {
            retainedWater += material.shallowWater + material.buriedWater;
        }
        // Wet pelitic sediment melting at sub-arc depths (Hermann & Spandler 2008, credits/planet.md):
        // melted felsic sediment and its absorbed water enter overriding arc magmaticCrust.felsic.
        // As partial melting weakens the buoyant pelitic metasediment smoothly across the melt-
        // connectivity to solid-to-liquid transition (0 -> 25%; Rosenberg & Handy 2005), the
        // remaining buoyant metasedimentary restite detaches diapirically and relaminates to the
        // base of overriding arc crust (Hacker, Kelemen & Behn 2011; Behn et al. 2011,
        // credits/planet.md); cold/unmelted sediment still recycles into deep mantle interiorFelsic.
        double meltedSediment = 0.0;
        double relaminatedSediment = 0.0;
        const double activeDipRad = paths[size_t(job.slot)].path.dipRad;
        if (material.felsicSediment > 0.0 && released > 0.0 && delivery.arcTopPressurePa >= 2.5e9) {
            const double meltPa = std::min(delivery.arcTopPressurePa, petrology::WetPeliteMaximumPressurePa);
            const petrology::SedimentMelt sm = petrology::sedimentMelt(meltPa, delivery.arcTopKelvin,
                                                 material.felsicSediment, released);
            if (sm.volumeM3 > 0.0) {
                meltedSediment = sm.volumeM3;
                released -= sm.waterM3;
                magmaticSedimentWater += sm.waterM3;
                if (planet.crust.magmaticCrust.empty()) planet.crust.magmaticCrust.resize(size_t(n));
                const int side = grid.edges[size_t(job.edgeIndex)].left == i ? 0 : 1;
                const grid::TriangleSample wedge = arcWedgeFor(job.edgeIndex, side, activeDipRad);
                const double meltEnthalpy = sm.volumeM3 * petrology::FelsicDensity
                    * (mantle::SilicateFusionJkg + mantle::SilicateHeatCapacity * std::max(0.0, sm.kelvin - planet.climate.surfaceKelvin));
                supplySedimentMelt(planet.crust.magmaticCrust, wedge, {sm.volumeM3, meltEnthalpy, sm.waterM3});
                const double meltFrac = meltedSediment / material.felsicSediment;
                const double residualSed = std::max(0.0, material.felsicSediment - meltedSediment);
                // Behn et al. (2011) Fig. 3; Hacker, Kelemen & Behn (2011) §3.3 & Fig. 6: warm,
                // partially molten buoyant metasediment detaches diapirically (~75-85% above melt
                // connectivity) to relaminate the overriding arc while cold/unmelted sediment
                // recycles into the deep mantle.
                constexpr double RelaminationMeltThreshold = 0.25;
                constexpr double MaxDiapirDetachmentShare = 0.80;
                const double relamShare = MaxDiapirDetachmentShare
                    * std::clamp(meltFrac / RelaminationMeltThreshold, 0.0, 1.0);
                if (relamShare > 0.0 && residualSed > 0.0) {
                    if (planet.crust.felsic.empty()) planet.crust.felsic.resize(size_t(n), 0.0);
                    relaminatedSediment = residualSed * relamShare;
                    relaminateFelsic(planet.crust.felsic, wedge, relaminatedSediment);
                }
            }
        }
        sinkingFelsic += material.felsicSediment - meltedSediment - relaminatedSediment;
        returnedWater += released;
        // Cagnioncle et al. (2007); Wada & Wang (2009); McKenzie (1969); England & Wilkins (2004),
        // credits/planet.md: only connected slabs reaching arc depth (H_arc / sin(dip)) drive
        // sub-arc corner flow in proportion to swept slab area and convergence rate beneath a solid plate.
        const auto& edge = grid.edges[size_t(job.edgeIndex)];
        const int other = edge.left == i ? edge.right : edge.left;
        const auto& pathPending = paths[size_t(job.slot)].path.pending;
        const double arcPathM = slabArcPathM(activeDipRad);
        const bool reachesArc = (material != tectonics::SlabPathMaterial{})
            || (!pathPending.empty() && pathPending.front().farM >= arcPathM - 1.0);
        const bool drivesWedge = job.depth > 0.0 && dtYears > 0.0 && reachesArc && columns[size_t(other)].lidM > 0.0;
        if (job.recycled > 0.0 || released > 0.0 || drivesWedge) {
            anyArcEvents = true;
            const int side = edge.left == i ? 0 : 1;
            const grid::TriangleSample wedge = arcWedgeFor(job.edgeIndex, side, activeDipRad);
            supplyWedge(arcSupply, wedge,
                        {job.recycled, released,
                         drivesWedge ? job.depth * edge.length : 0.0,
                         drivesWedge ? dtYears * edge.length : 0.0},
                        touchedPtr, stepWaterPtr);
        }
    }
    if (anyArcEvents) {
        for (const auto& out : blockOuts) {
            for (const auto& ev : out.arcEvents) {
                const grid::TriangleSample wedge = arcWedgeFor(ev.edge, ev.side, ev.dipRad);
                supplyWedge(arcSupply, wedge, {ev.recycled, ev.released},
                            touchedPtr, stepWaterPtr);
            }
        }
    }
    // Compact and restore canonical (donor, edge) order on the final substep (or standalone call);
    // intermediate substeps inside stepSphereTectonics address paths purely via pathSlot[edge]
    // and skip empty pending slots directly, avoiding redundant 5+ MB moves per substep.
    if (finalizePaths) {
        const auto pathOrder = [](const tectonics::SlabPathContact& a, const tectonics::SlabPathContact& b) {
            return a.donor < b.donor || (a.donor == b.donor && a.edge < b.edge);
        };
        size_t write = 0;
        for (size_t read = 0; read < paths.size(); ++read) {
            if (!paths[read].path.pending.empty()) {
                if (write != read) paths[write] = std::move(paths[read]);
                ++write;
            }
        }
        paths.resize(write);
        const auto splitIt = std::is_sorted_until(paths.begin(), paths.end(), pathOrder);
        if (splitIt != paths.end()) {
            std::sort(splitIt, paths.end(), pathOrder);
            if (splitIt != paths.begin()) {
                sc.mergeBuf.clear();
                sc.mergeBuf.reserve(paths.size());
                std::merge(std::make_move_iterator(paths.begin()), std::make_move_iterator(splitIt),
                           std::make_move_iterator(splitIt), std::make_move_iterator(paths.end()),
                           std::back_inserter(sc.mergeBuf), pathOrder);
                paths.swap(sc.mergeBuf);
            }
        }
    }
    planet.ledger.interiorFelsic += sinkingFelsic;
    planet.ledger.interiorBasalt += recycledBasalt;
    releaseSlabWater(planet, remainingWater, returnedWater, retainedWater, reattachedWater, magmaticSedimentWater);
    if (placeMarineArcWater && !sc.touchedArcCells.empty()) {
        for (int32_t cell : sc.touchedArcCells) {
            const double w = sc.stepArcWater[size_t(cell)];
            sc.stepArcWater[size_t(cell)] = 0.0;
            ocean::placeSurfaceWater(planet, size_t(cell), w);
        }
    }
    // Bulk marine carbonate follows the turnover of its mafic substrate without any silent clamp:
    // debit bounded shallow-slab intake first, then subduct direct turnover from remaining stock.
    planet.carbon.carbonateMol -= shallowCarbon;
    const double directCarbon = maficHost > 0.0 ? std::min(planet.carbon.carbonateMol, initialCarbonate * (sunkMaficHost / maficHost)) : 0.0;
    const double carbonateSinking = planet.carbon.carbonateMol > 0.0 ? directCarbon / planet.carbon.carbonateMol : 0.0;
    carbon::stepSlabCarbon(planet, carbonateSinking, drained, arcDissolvedCarbon, !hasCompression);
    planet.carbon.carbonateMol += reattachedCarbon;
    planet.carbon.slabMol += arrivingCarbon;
    planet.carbon.mantleMol += detachedCarbon;
    planet.carbon.silicateCalciumMol += detachedCarbon;
    if (hasLid) planet.state.lithosphereM = remainingLid / surfaceArea;
    if (edgeSlipAccumM && edgeSlipAccumM->size() == grid.edges.size()) {
        for (const auto& job : allStaged) {
            if (job.depth > 0.0) (*edgeSlipAccumM)[size_t(job.edgeIndex)] += job.depth;
        }
    } else if (planet.state.magmaOceanClosed && !allStaged.empty()) {
        std::vector<double> singleSlip(grid.edges.size(), 0.0);
        for (const auto& job : allStaged) {
            if (job.depth > 0.0) singleSlip[size_t(job.edgeIndex)] += job.depth;
        }
        recordStepMegathrustQuake(planet, singleSlip);
    }
    markSub(prof ? &prof->subFinishUs : nullptr);
}

std::vector<tectonics::ArcSupply> subductSphereCrust(planet::Planet& planet, double dtYears, core::Workers* workers,
                                        std::span<const double> compression, std::span<const uint8_t> openedCells,
                                        std::span<double> edgeFlux, std::span<const double> localizedClosing,
                                        std::vector<double>* edgeSlipAccumM) {
    std::vector<tectonics::ArcSupply> arcSupply;
    subductSphereCrustInto(planet, dtYears, arcSupply, workers, compression, openedCells, edgeFlux, localizedClosing, edgeSlipAccumM);
    return arcSupply;
}

void recordStepMegathrustQuake(planet::Planet& planet, std::span<const double> edgeSlipM, core::Workers* workers) {
    if (!planet.state.magmaOceanClosed || !planet.grid || edgeSlipM.size() != planet.grid->edges.size()) return;
    const grid::IcoGrid& grid = *planet.grid;
    const int edgeCount = int(edgeSlipM.size());
    // Crustal/megathrust shear rigidity (40 GPa; Hanks & Kanamori 1979; Heuret et al. 2011),
    // characteristic great-megathrust rupture length (200 km; Heuret et al. 2011; Wells & Coppersmith
    // 1994 Table 2B), interseismic recurrence interval (100 yr; Ruff & Kanamori 1980; Heuret et al.
    // 2011), and radiated seismic energy ratio E_s / M_0 = 5e-5 (Kanamori 1977).
    constexpr double RigidityPa = 4.0e10;
    constexpr double RefRuptureLengthM = 200'000.0;
    constexpr double InterseismicRecurrenceYears = 100.0;
    constexpr double RadiatedEnergyToMomentRatio = 5.0e-5;
    // Wells & Coppersmith (1994) Table 2B maximum displacement ceiling for rupture length L_km:
    //   log10(MD) = -1.38 + 1.02 * log10(L_km).
    static const double MaxWellsCoppersmithSlipM = core::exact::exp10(
        -1.38 + 1.02 * core::exact::log10(RefRuptureLengthM * 1.0e-3));
    const bool hasVel = planet.lid.velocity.size() == size_t(grid.cells);
    constexpr int EdgeBlock = 4096;
    const int blocks = (edgeCount + EdgeBlock - 1) / EdgeBlock;
    std::vector<MegathrustPeak> blockBest(static_cast<size_t>(blocks));
    const auto scan = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            MegathrustPeak best{};
            const int first = b * EdgeBlock;
            const int last = std::min(first + EdgeBlock, edgeCount);
            for (int e = first; e < last; ++e) {
                const double totalDepth = edgeSlipM[size_t(e)];
                if (!(totalDepth > 0.0)) continue;
                const auto& edge = grid.edges[size_t(e)];
                const int32_t cell = edge.left;
                const double lidM = lithosphereDepthAt(planet, size_t(cell));
                // Down-dip seismogenic megathrust width spans the upper half of Wada & Wang (2009)
                // §4.1 coupling depth (ArcDecouplingDepthM = 70 km) projected along SlabDescent
                // (~87 km for mature lithosphere, matching Heuret et al. 2011 global median ~90 km).
                const double lockWidth = 0.5 * std::min(std::max(0.0, lidM), petrology::ArcDecouplingDepthM) / petrology::SlabDescent;
                if (!(lockWidth > 0.0)) continue;
                const double closingMYr = hasVel
                    ? std::abs(dot(planet.lid.velocity[size_t(edge.left)] - planet.lid.velocity[size_t(edge.right)], edge.normal))
                    : 0.0;
                const double slipM = std::min(MaxWellsCoppersmithSlipM,
                                              closingMYr * InterseismicRecurrenceYears);
                const double moment = RigidityPa * RefRuptureLengthM * lockWidth * slipM;
                if (moment > best.moment) {
                    best.moment = moment;
                    best.cell = cell;
                    best.massKg = RefRuptureLengthM * lockWidth * slipM * petrology::BasaltDensity;
                }
            }
            blockBest[size_t(b)] = best;
        }
    };
    if (workers && edgeCount >= 12288 && blocks > 1) workers->parallelFor(blocks, scan);
    else scan(0, blocks);
    double bestMoment = 0.0;
    int32_t bestCell = -1;
    double bestMass = 0.0;
    for (const auto& peak : blockBest) {
        if (peak.moment > bestMoment) {
            bestMoment = peak.moment;
            bestCell = peak.cell;
            bestMass = peak.massKg;
        }
    }
    if (bestCell >= 0 && bestMoment > 0.0) {
        // Hanks & Kanamori (1979) moment magnitude Mw = (2/3) log10(M0) - 6.07.
        const double mw = (2.0 / 3.0) * core::exact::log10(bestMoment) - 6.07;
        if (mw >= 8.3) {
            double lastQuakeAge = -1e30;
            for (auto it = planet.events.events.rbegin(); it != planet.events.events.rend(); ++it) {
                if (it->kind == planet::PlanetaryEventKind::MegathrustQuake) {
                    lastQuakeAge = it->ageYears;
                    break;
                }
            }
            // Record at most one great megathrust event per upper-mantle slab residence cycle
            // (DeepSlabResidenceYears = 24 Myr; Syracuse et al. 2010; Stein & Stein 1996).
            if (planet.time - lastQuakeAge >= DeepSlabResidenceYears) {
                planet.events.record(planet::PlanetaryEventKind::MegathrustQuake, planet.time,
                                          grid.centre[size_t(bestCell)],
                                          RadiatedEnergyToMomentRatio * bestMoment,
                                          bestMass, mw);
            }
        }
    }
}

} // namespace derivean::sim
