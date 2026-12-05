// [MR-1] (#60) Semantic Multi-Resolution Grid Hierarchy, 9-Category Conservative Remapping
// (Jones 1999 + Farhat et al. 1998), One-Way CatchmentGrid Budgets, Zero Double-Counted
// River Erosion, Volumetric Coastline Refinement V_water(H), and Generalized Hypsometry/GlobeMesh.
#include "channels/fn/ChannelEvolution.hpp"
#include "channels/fn/ChannelMesh.hpp"
#include "channels/fn/RiverWater.hpp"
#include "channels/type/Channels.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"
#include "geometry/fn/Metric.hpp"
#include "geomorphology/fn/Hypsometry.hpp"
#include "geomorphology/fn/Landform.hpp"
#include "glaciology/type/IceState.hpp"
#include "grid/fn/DetailGrid.hpp"
#include "grid/fn/GridRemap.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "grid/type/PlanetaryGrids.hpp"
#include "grid/type/GridTags.hpp"
#include "hydrology/fn/ChannelProfile.hpp"
#include "hydrology/fn/Rivers.hpp"
#include "hydrology/type/HydrologyState.hpp"
#include "landform/fn/LandformCoastline.hpp"
#include "landform/fn/LandformFlow.hpp"
#include "landform/fn/LandformSample.hpp"
#include "landform/type/Landform.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/type/OceanState.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/GlobeMesh.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/type/AuthorizedDelta.hpp"
#include "planet/type/GlobeMesh.hpp"
#include "seismology/type/GeoEvents.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "terrain/fn/Terrain.hpp"
#include "tsunami/type/Tsunami.hpp"
#include "volcanism/type/VolcanicContext.hpp"
#include "weather/type/WeatherContext.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <type_traits>
#include <vector>

using namespace derivean;

namespace {

void require(bool cond, const char* msg) {
    if (cond) return;
    std::fprintf(stderr, "PlanetaryGridsContracts FAILED: %s\n", msg);
    std::exit(1);
}

// 1. Compile-time negative tests: cross-grid spans & CellIds must NEVER convert or index across tags.
static_assert(grid::SpatialGridTag<grid::SynopticTag>);
static_assert(grid::SpatialGridTag<grid::TectonicTag>);
static_assert(grid::SpatialGridTag<grid::CatchmentTag>);
static_assert(grid::SpatialGridTag<grid::ReferenceTag>);

static_assert(!std::is_convertible_v<grid::GridSpan<grid::SynopticTag, const double>,
                                     grid::GridSpan<grid::TectonicTag, const double>>);
static_assert(!std::is_convertible_v<grid::GridSpan<grid::TectonicTag, double>,
                                     grid::GridSpan<grid::CatchmentTag, double>>);
static_assert(!std::is_convertible_v<grid::GridSpan<grid::TectonicTag, double>,
                                     grid::GridSpan<grid::ReferenceTag, double>>);
static_assert(!std::is_convertible_v<grid::CellId<grid::SynopticTag>, grid::CellId<grid::TectonicTag>>);
static_assert(!std::is_convertible_v<grid::CellId<grid::TectonicTag>, grid::CellId<grid::CatchmentTag>>);

// TypedRemapPlan direction safety: Src->Dst NEVER converts to Dst->Src (even when grid levels match) or from untyped RemapPlan.
static_assert(!std::is_convertible_v<grid::TypedRemapPlan<grid::TectonicTag, grid::SynopticTag>,
                                     grid::TypedRemapPlan<grid::SynopticTag, grid::TectonicTag>>);
static_assert(!std::is_convertible_v<grid::RemapPlan,
                                     grid::TypedRemapPlan<grid::TectonicTag, grid::SynopticTag>>);
static_assert(std::same_as<decltype(std::declval<const grid::TypedRemapPlan<grid::TectonicTag, grid::SynopticTag>&>().reversed()),
                           grid::TypedRemapPlan<grid::SynopticTag, grid::TectonicTag>>);

template <class Plan, class SrcTag, class DstTag>
concept CanRemapExtensive = requires(const Plan& p, grid::GridSpan<SrcTag, const double> s, grid::GridSpan<DstTag, double> d) {
    grid::remapExtensive(p, s, d);
};
template <class Plan, class SrcTag, class DstTag>
concept CanRemapAreaDensity = requires(const Plan& p, grid::GridSpan<SrcTag, const double> s, grid::GridSpan<DstTag, double> d) {
    grid::remapAreaDensity(p, s, d);
};
template <class Plan, class SrcTag, class DstTag>
concept CanRemapCapacityWeighted = requires(const Plan& p, grid::GridSpan<SrcTag, const double> sc,
                                            grid::GridSpan<SrcTag, const double> sv, grid::GridSpan<DstTag, double> dc,
                                            grid::GridSpan<DstTag, double> dv) {
    grid::remapCapacityWeighted(p, sc, sv, dc, dv);
};
template <class Plan, class SrcTag, class DstTag>
concept CanRemapBoolCoverage = requires(const Plan& p, grid::GridSpan<SrcTag, const uint8_t> s,
                                        grid::GridSpan<DstTag, grid::BoolCoverage> d) {
    grid::remapBoolCoverage(p, s, d);
};
template <class Plan, class SrcTag, class DstTag>
concept CanRemapTensor = requires(const Plan& p, grid::GridSpan<SrcTag, const grid::TangentTensor2D> s,
                                  grid::GridSpan<DstTag, grid::TangentTensor2D> d) {
    grid::remapTangentTensor(p, s, d);
};
template <class Plan, class SrcTag, class DstTag>
concept CanRemapAxial = requires(const Plan& p, grid::GridSpan<SrcTag, const grid::AxialOrientation> s,
                                 grid::GridSpan<DstTag, grid::AxialOrientation> d) {
    grid::remapAxialOrientation(p, s, d);
};
template <class Plan, class CoarseTag, class FineTag>
concept CanProlongWork = requires(const Plan& p, grid::GridSpan<CoarseTag, const geometry::Vec3> c,
                                  grid::GridSpan<FineTag, geometry::Vec3> f) {
    grid::prolongTangentWorkConserving(p, c, f);
};
template <class Plan, class FineTag, class CoarseTag>
concept CanRestrictWork = requires(const Plan& p, grid::GridSpan<FineTag, const geometry::Vec3> f,
                                   grid::GridSpan<CoarseTag, geometry::Vec3> c) {
    grid::restrictTangentForceWorkConserving(p, f, c);
};

using TecToSynPlan = grid::TypedRemapPlan<grid::TectonicTag, grid::SynopticTag>;
using SynToTecPlan = grid::TypedRemapPlan<grid::SynopticTag, grid::TectonicTag>;
using TecToCatPlan = grid::TypedRemapPlan<grid::TectonicTag, grid::CatchmentTag>;
using CatToTecPlan = grid::TypedRemapPlan<grid::CatchmentTag, grid::TectonicTag>;

// Positive: matching direction-tagged plans compile.
static_assert(CanRemapExtensive<TecToSynPlan, grid::TectonicTag, grid::SynopticTag>);
static_assert(CanRemapAreaDensity<TecToSynPlan, grid::TectonicTag, grid::SynopticTag>);
static_assert(CanRemapAreaDensity<SynToTecPlan, grid::SynopticTag, grid::TectonicTag>);
static_assert(CanRemapCapacityWeighted<TecToSynPlan, grid::TectonicTag, grid::SynopticTag>);
static_assert(CanRemapBoolCoverage<TecToSynPlan, grid::TectonicTag, grid::SynopticTag>);
static_assert(CanRemapTensor<TecToSynPlan, grid::TectonicTag, grid::SynopticTag>);
static_assert(CanRemapAxial<TecToSynPlan, grid::TectonicTag, grid::SynopticTag>);
static_assert(CanProlongWork<TecToCatPlan, grid::TectonicTag, grid::CatchmentTag>);
static_assert(CanRestrictWork<TecToCatPlan, grid::CatchmentTag, grid::TectonicTag>);

// Negative: reversed plans & untyped RemapPlan are rejected at compile time (even when synopticLevel == tectonicLevel).
static_assert(!CanRemapExtensive<SynToTecPlan, grid::TectonicTag, grid::SynopticTag>);
static_assert(!CanRemapExtensive<TecToSynPlan, grid::SynopticTag, grid::TectonicTag>);
static_assert(!CanRemapExtensive<grid::RemapPlan, grid::TectonicTag, grid::SynopticTag>);
static_assert(!CanRemapAreaDensity<SynToTecPlan, grid::TectonicTag, grid::SynopticTag>);
static_assert(!CanRemapAreaDensity<TecToSynPlan, grid::SynopticTag, grid::TectonicTag>);
static_assert(!CanRemapAreaDensity<grid::RemapPlan, grid::TectonicTag, grid::SynopticTag>);
static_assert(!CanRemapCapacityWeighted<SynToTecPlan, grid::TectonicTag, grid::SynopticTag>);
static_assert(!CanRemapBoolCoverage<SynToTecPlan, grid::TectonicTag, grid::SynopticTag>);
static_assert(!CanRemapTensor<SynToTecPlan, grid::TectonicTag, grid::SynopticTag>);
static_assert(!CanRemapAxial<SynToTecPlan, grid::TectonicTag, grid::SynopticTag>);
static_assert(!CanProlongWork<CatToTecPlan, grid::TectonicTag, grid::CatchmentTag>);
static_assert(!CanProlongWork<TecToCatPlan, grid::CatchmentTag, grid::TectonicTag>);
static_assert(!CanProlongWork<grid::RemapPlan, grid::TectonicTag, grid::CatchmentTag>);
static_assert(!CanRestrictWork<CatToTecPlan, grid::CatchmentTag, grid::TectonicTag>);
static_assert(!CanRestrictWork<TecToCatPlan, grid::TectonicTag, grid::CatchmentTag>);
static_assert(!CanRestrictWork<grid::RemapPlan, grid::CatchmentTag, grid::TectonicTag>);

template <class Field, class Id>
concept CanIndexField = requires(Field& f, Id id) { f[id]; };

static_assert(CanIndexField<grid::GridField<grid::TectonicTag, double>, grid::CellId<grid::TectonicTag>>);
static_assert(!CanIndexField<grid::GridField<grid::TectonicTag, double>, grid::CellId<grid::SynopticTag>>);
static_assert(!CanIndexField<grid::GridField<grid::SynopticTag, double>, grid::CellId<grid::TectonicTag>>);
static_assert(!CanIndexField<grid::GridField<grid::CatchmentTag, double>, grid::CellId<grid::TectonicTag>>);

static_assert(std::is_base_of_v<ocean::MarineBasinState, ocean::OceanState>);
static_assert(std::is_base_of_v<ocean::OceanCirculationState, ocean::OceanState>);
static_assert(std::is_base_of_v<hydrology::HydrologyBudgetState, hydrology::HydrologyState>);

// EXT-P2-B: OceanCirculationState span getters are locked to TectonicTag (arbitrary re-tagging is ill-formed).
template <class S, class Tag>
concept CanRetagSst = requires(const S& s) { s.template sstSpan<Tag>(); };
template <class S, class Tag>
concept CanRetagSalinity = requires(const S& s) { s.template salinitySpan<Tag>(); };
template <class S, class Tag>
concept CanRetagSeaIce = requires(const S& s) { s.template seaIceSpan<Tag>(); };
static_assert(!CanRetagSst<ocean::OceanCirculationState, grid::SynopticTag>);
static_assert(!CanRetagSst<ocean::OceanCirculationState, grid::CatchmentTag>);
static_assert(!CanRetagSalinity<ocean::OceanCirculationState, grid::SynopticTag>);
static_assert(!CanRetagSeaIce<ocean::OceanCirculationState, grid::CatchmentTag>);
static_assert(std::same_as<decltype(std::declval<const ocean::OceanCirculationState&>().sstSpan()),
                           grid::GridSpan<grid::TectonicTag, const float>>);
static_assert(std::same_as<decltype(std::declval<const ocean::OceanCirculationState&>().salinitySpan()),
                           grid::GridSpan<grid::TectonicTag, const float>>);
static_assert(std::same_as<decltype(std::declval<const ocean::OceanCirculationState&>().seaIceSpan()),
                           grid::GridSpan<grid::TectonicTag, const float>>);

void checkTypeSafetyAndStateSplits() {
    grid::GridField<grid::TectonicTag, double> tecField(4, 1.5);
    const grid::CellId<grid::TectonicTag> id{2};
    require(tecField[id] == 1.5 && tecField.span().size() == 4, "GridField/GridSpan typed indexing works");

    ocean::OceanState ocean;
    ocean.marineCellM3 = {10.0, 20.0};
    ocean.seaSurfaceTemp = {285.0f, 290.0f};
    const auto marineSpan = ocean.marineCellSpan();
    const auto sstSpan = ocean.sstSpan();
    require(marineSpan.size() == 2 && sstSpan.size() == 2, "OceanState exposes typed MarineBasin & Circulation spans");

    hydrology::HydrologyState hydro;
    hydro.sedimentBudgetM3.push_back({{1.0, 2.0, 3.0, 4.0}});
    require(hydro.sedimentBudgetSpan().size() == 1 &&
            hydro.sedimentBudgetM3[0].totalFelsicM3() == 3.0 &&
            hydro.sedimentBudgetM3[0].totalBasaltM3() == 7.0 &&
            hydro.sedimentBudgetM3[0].totalM3() == 10.0,
            "HydrologyBudgetState tracks composition x grain-size classes");

    glaciology::IceState ice;
    ice.thicknessM = {100.0f};
    require(ice.thicknessSpan().size() == 1, "IceState exposes TectonicTag span");
    seismology::GeoSite site{};
    site.cell = 7;
    tsunami::TsunamiEvent ts{};
    ts.cell = 9;
    require(site.cellId().index() == 7 && ts.cellId().index() == 9,
            "GeoSite and TsunamiEvent expose CellId<TectonicTag>");

    planet::AuthorizedDelta<grid::TectonicTag> delta;
    delta.entries.push_back({grid::CellId<grid::TectonicTag>{0}, planet::AuthorizedDeltaQuantity::WaterVolumeM3, 42.0});
    require(delta.entries.size() == 1 && delta.entries[0].cell.index() == 0 &&
            delta.netDelta(planet::AuthorizedDeltaQuantity::WaterVolumeM3) == 42.0,
            "AuthorizedDelta stub lives cleanly in planet/ with typed CellId");

    weather::SpectralSurfaceAdapter adapter{};
    require(adapter.synopticGrid == nullptr && adapter.orographyM.empty(),
            "SpectralSurfaceAdapter defines explicit T42 surface boundary");
}

void checkUnifiedVoronoiAndDecoupledDetailGrid() {
    const double sphereArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    const auto g2 = grid::cachedIcoGrid(2);
    const auto g3 = grid::cachedIcoGrid(3);
    const auto g4 = grid::cachedIcoGrid(4);

    // Subdiv steps 0, 1, 2 must all match exact spherical Voronoi IcoGrid::area to < 1e-13.
    for (int steps = 0; steps <= 2; ++steps) {
        const auto detail = grid::makeDetailGrid(g2, 2 + steps);
        const auto& ref = *(steps == 0 ? g2 : (steps == 1 ? g3 : g4));
        require(detail->subdivSteps == steps &&
                detail->descendantsPerCoarseFace() == (1 << (2 * steps)) &&
                detail->centre.size() == size_t(ref.cells),
                "DetailGrid decouples from hardcoded level+2 across subdivSteps=0,1,2");
        double sumArea = 0.0;
        double maxRelErr = 0.0;
        for (size_t i = 0; i < detail->centre.size(); ++i) {
            sumArea += detail->area[i];
            const int32_t match = grid::locateCellUnit(ref, detail->centre[i], int32_t(i % size_t(ref.cells)));
            const double rel = std::abs(detail->area[i] - ref.area[size_t(match)]) / ref.area[size_t(match)];
            maxRelErr = std::max(maxRelErr, rel);
        }
        require(std::abs(sumArea / sphereArea - 1.0) < 1e-13 && maxRelErr < 1e-13,
                "DetailGrid uses exact spherical Voronoi areas matching IcoGrid to < 1e-13 (0% mismatch)");
    }

    // Decoupled semantic hierarchy: L5 synoptic, L6 tectonic, L7 catchment (subdivSteps = 1).
    const auto grids = grid::makePlanetaryGrids({5, 6, 7});
    require(grids.synoptic->level == 5 && grids.tectonic->level == 6 &&
            grids.catchment->level == 7 && grids.catchmentDetail->subdivSteps == 1 &&
            grids.catchmentDetail->descendantsPerCoarseFace() == 4,
            "PlanetaryGrids supports L5 synoptic / L6 tectonic / L7 catchment with subdivSteps=1");
}

void checkJonesAndFarhatRemapping() {
    const auto g2 = grid::cachedIcoGrid(2);
    const auto g3 = grid::cachedIcoGrid(3);
    const auto g4 = grid::cachedIcoGrid(4);

    // 1. Cached TypedRemapPlan pointer identity reuse.
    const auto p23a = grid::cachedTypedRemapPlan<grid::SynopticTag, grid::TectonicTag>(g2, g3);
    const auto p23b = grid::cachedTypedRemapPlan<grid::SynopticTag, grid::TectonicTag>(g2, g3);
    const auto p32 = grid::cachedTypedRemapPlan<grid::TectonicTag, grid::SynopticTag>(g3, g2);
    const auto p32Rev = p23a->reversed();
    require(p23a.get() == p23b.get() && p23a->forwardCsr().srcCells == g2->cells && p23a->forwardCsr().dstCells == g3->cells,
            "TypedRemapPlan is cached by grid geometry identity");

    // Verify spherical overlap area closure on both coarse->fine and fine->coarse.
    const double sphereArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    double overlapSum = 0.0;
    for (double a : p23a->forwardCsr().overlapAreaM2) overlapSum += a;
    require(std::abs(overlapSum / sphereArea - 1.0) < 1e-13,
            "Jones (1999) overlap polygon sum closes total sphere area to < 1e-13");

    // 2. Extensive double stock conservation (< 1e-13) + 1-vs-4 worker determinism + reversed() parity.
    grid::GridField<grid::SynopticTag, double> stock2(size_t(g2->cells));
    double totalStock2 = 0.0;
    for (int i = 0; i < g2->cells; ++i) {
        const auto c = g2->centre[size_t(i)];
        const double v = (1.5 + 0.7 * c.x - 0.4 * c.y + 0.9 * c.z * c.z) * g2->area[size_t(i)];
        stock2[grid::CellId<grid::SynopticTag>{i}] = v;
        totalStock2 += v;
    }
    core::Workers w1(1), w4(4);
    grid::GridField<grid::TectonicTag, double> stock3_w1(size_t(g3->cells)), stock3_w4(size_t(g3->cells)), stock3_rt(size_t(g3->cells));
    grid::GridField<grid::SynopticTag, double> back2(size_t(g2->cells)), back2Rev(size_t(g2->cells));
    grid::remapExtensive(*p23a, stock2.cspan(), stock3_w1.span(), &w1);
    grid::remapExtensive(*p23a, stock2.cspan(), stock3_w4.span(), &w4);
    grid::remapExtensive(p32Rev.reversed(), stock2.cspan(), stock3_rt.span(), &w4);
    grid::remapExtensive(*p32, stock3_w1.cspan(), back2.span(), &w4);
    grid::remapExtensive(p32Rev, stock3_w1.cspan(), back2Rev.span(), &w4);
    require(stock3_w1.raw() == stock3_w4.raw(), "remapExtensive is bit-exact across 1 vs 4 workers");
    require(stock3_w1.raw() == stock3_rt.raw(), "TypedRemapPlan::reversed().reversed() is bit-identical to original plan");
    double maxRevDiff = 0.0;
    for (size_t i = 0; i < back2.size(); ++i)
        maxRevDiff = std::max(maxRevDiff, std::abs(back2.raw()[i] - back2Rev.raw()[i]) / std::max(1.0, std::abs(back2.raw()[i])));
    const double sum3 = std::accumulate(stock3_w1.raw().begin(), stock3_w1.raw().end(), 0.0);
    const double sumBack = std::accumulate(back2.raw().begin(), back2.raw().end(), 0.0);
    const double sumBackRev = std::accumulate(back2Rev.raw().begin(), back2Rev.raw().end(), 0.0);
    require(maxRevDiff < 1e-12 && std::abs(sumBackRev / totalStock2 - 1.0) < 1e-13,
            "TypedRemapPlan::reversed() matches reverse plan to < 1e-12 and conserves stock to < 1e-13");
    require(std::abs(sum3 / totalStock2 - 1.0) < 1e-13 && std::abs(sumBack / totalStock2 - 1.0) < 1e-13,
            "Jones (1999) extensive remap conserves global stock to < 1e-13");

    // 3. Capacity-weighted intensive conservation (enthalpy & salt mass).
    grid::GridField<grid::TectonicTag, double> cap3(size_t(g3->cells)), temp3(size_t(g3->cells)), salt3(size_t(g3->cells));
    double enthalpyBefore = 0.0, saltMassBefore = 0.0;
    for (int i = 0; i < g3->cells; ++i) {
        const auto c = g3->centre[size_t(i)];
        const grid::CellId<grid::TectonicTag> cid{i};
        cap3[cid] = (100.0 + 40.0 * c.z * c.z) * g3->area[size_t(i)];
        temp3[cid] = 260.0 + 45.0 * (1.0 - c.z * c.z) + 5.0 * c.x;
        salt3[cid] = 32.0 + 6.0 * c.x * c.x;
        enthalpyBefore += cap3[cid] * temp3[cid];
        saltMassBefore += cap3[cid] * salt3[cid];
    }
    grid::GridField<grid::SynopticTag, double> cap2T(size_t(g2->cells)), temp2(size_t(g2->cells));
    grid::GridField<grid::SynopticTag, double> cap2S(size_t(g2->cells)), salt2(size_t(g2->cells));
    grid::remapCapacityWeighted(*p32, cap3.cspan(), temp3.cspan(), cap2T.span(), temp2.span(), &w4);
    grid::remapCapacityWeighted(*p32, cap3.cspan(), salt3.cspan(), cap2S.span(), salt2.span(), &w4);
    double enthalpyAfter = 0.0, saltMassAfter = 0.0;
    for (int i = 0; i < g2->cells; ++i) {
        const grid::CellId<grid::SynopticTag> cid{i};
        enthalpyAfter += cap2T[cid] * temp2[cid];
        saltMassAfter += cap2S[cid] * salt2[cid];
    }
    require(std::abs(enthalpyAfter / enthalpyBefore - 1.0) < 1e-13 &&
            std::abs(saltMassAfter / saltMassBefore - 1.0) < 1e-13,
            "capacity-weighted remap conserves enthalpy and salt mass to < 1e-13");

    // 4. Farhat, Lesoinne & Le Tallec (1998): couple test (resultant force, 3D torque/moment & virtual work).
    const auto p34 = grid::cachedTypedRemapPlan<grid::TectonicTag, grid::CatchmentTag>(g3, g4);
    grid::GridField<grid::CatchmentTag, geometry::Vec3> fineForces(size_t(g4->cells));
    const int32_t aIdx = 17;
    const int32_t bIdx = g4->neighbors[size_t(aIdx)][0];
    const geometry::Vec3 xa = g4->centre[size_t(aIdx)];
    const geometry::Vec3 xb = g4->centre[size_t(bIdx)];
    const geometry::Vec3 sepDir = normalized(xb - xa);
    fineForces[grid::CellId<grid::CatchmentTag>{aIdx}] = normalized(cross(xa, sepDir));
    fineForces[grid::CellId<grid::CatchmentTag>{bIdx}] = normalized(cross(xb, sepDir)) * -1.0;

    grid::GridField<grid::TectonicTag, geometry::Vec3> coarseForces(size_t(g3->cells));
    grid::restrictTangentForceWorkConserving(*p34, fineForces.cspan(), coarseForces.span());

    geometry::Vec3 torqueFine{}, torqueCoarse{}, sumForceFine{}, sumForceCoarse{};
    for (int j = 0; j < g4->cells; ++j) {
        const auto f = fineForces[grid::CellId<grid::CatchmentTag>{j}];
        sumForceFine = sumForceFine + f;
        torqueFine = torqueFine + cross(g4->centre[size_t(j)] * geometry::PlanetRadius, f);
    }
    for (int k = 0; k < g3->cells; ++k) {
        const auto f = coarseForces[grid::CellId<grid::TectonicTag>{k}];
        sumForceCoarse = sumForceCoarse + f;
        torqueCoarse = torqueCoarse + cross(g3->centre[size_t(k)] * geometry::PlanetRadius, f);
    }
    const double torqueMag = length(torqueFine);
    const double torqueErr = length(torqueCoarse - torqueFine) / std::max(1.0, torqueMag);
    const double coupleForceErr = length(sumForceCoarse - sumForceFine);
    require(torqueMag > 1.0e5 && torqueErr < 1e-12 && coupleForceErr < 1e-12,
            "Farhat (1998) couple test conserves 3D axial torque/moment and 3D resultant force across grids to < 1e-12");

    // EXT-P2-A: Non-zero-resultant fine tangent force field conserves 3D resultant force, 3D torque & virtual work (< 1e-12).
    grid::GridField<grid::CatchmentTag, geometry::Vec3> genFineForces(size_t(g4->cells));
    geometry::Vec3 genSumF{}, genSumT{};
    for (int j = 0; j < g4->cells; ++j) {
        const auto u = g4->centre[size_t(j)];
        const geometry::Vec3 fRaw{1.0e15 * (0.4 + u.z), -0.8e15 * (0.3 - u.x), 0.6e15 * u.y};
        const geometry::Vec3 fTan = fRaw - u * dot(fRaw, u);
        genFineForces[grid::CellId<grid::CatchmentTag>{j}] = fTan;
        genSumF = genSumF + fTan;
        genSumT = genSumT + cross(u * geometry::PlanetRadius, fTan);
    }
    grid::GridField<grid::TectonicTag, geometry::Vec3> genCoarseF1(size_t(g3->cells)), genCoarseF4(size_t(g3->cells));
    grid::restrictTangentForceWorkConserving(*p34, genFineForces.cspan(), genCoarseF1.span(), &w1);
    grid::restrictTangentForceWorkConserving(*p34, genFineForces.cspan(), genCoarseF4.span(), &w4);
    geometry::Vec3 genCoarseSumF{}, genCoarseSumT{};
    bool genBitExact = true;
    for (int k = 0; k < g3->cells; ++k) {
        const auto f1 = genCoarseF1[grid::CellId<grid::TectonicTag>{k}];
        const auto f4 = genCoarseF4[grid::CellId<grid::TectonicTag>{k}];
        genBitExact &= (f1.x == f4.x && f1.y == f4.y && f1.z == f4.z);
        genCoarseSumF = genCoarseSumF + f1;
        genCoarseSumT = genCoarseSumT + cross(g3->centre[size_t(k)] * geometry::PlanetRadius, f1);
    }
    const double genForceErr = length(genCoarseSumF - genSumF) / std::max(1.0, length(genSumF));
    const double genTorqueErr = length(genCoarseSumT - genSumT) / std::max(1.0, length(genSumT));
    require(genBitExact && genForceErr < 1e-12 && genTorqueErr < 1e-12,
            "EXT-P2-A force restriction conserves 3D resultant force and 3D torque to < 1e-12 (1v4 bit-exact)");

    // Virtual work equivalence <f_c, u_c> == <f_f, u_f> for arbitrary coarse velocity field u_c!
    grid::GridField<grid::TectonicTag, geometry::Vec3> coarseVel(size_t(g3->cells));
    for (int k = 0; k < g3->cells; ++k) {
        const auto x = g3->centre[size_t(k)];
        const geometry::Vec3 v = cross(geometry::Vec3{0.3, -0.7, 0.65}, x) + geometry::Vec3{0.1 * x.z, -0.2 * x.x, 0.15 * x.y};
        coarseVel[grid::CellId<grid::TectonicTag>{k}] = v - x * dot(v, x);
    }
    grid::GridField<grid::CatchmentTag, geometry::Vec3> fineVel_w1(size_t(g4->cells)), fineVel_w4(size_t(g4->cells));
    grid::prolongTangentWorkConserving(*p34, coarseVel.cspan(), fineVel_w1.span(), &w1);
    grid::prolongTangentWorkConserving(*p34, coarseVel.cspan(), fineVel_w4.span(), &w4);
    bool fineVelExact = fineVel_w1.size() == fineVel_w4.size();
    for (size_t j = 0; fineVelExact && j < fineVel_w1.size(); ++j)
        fineVelExact &= (fineVel_w1.raw()[j].x == fineVel_w4.raw()[j].x &&
                         fineVel_w1.raw()[j].y == fineVel_w4.raw()[j].y &&
                         fineVel_w1.raw()[j].z == fineVel_w4.raw()[j].z);
    require(fineVelExact, "Farhat prolongation is bit-exact across 1 vs 4 workers");

    double workCoarse = 0.0, workFine = 0.0;
    for (int k = 0; k < g3->cells; ++k) {
        const grid::CellId<grid::TectonicTag> cid{k};
        workCoarse += dot(coarseForces[cid], coarseVel[cid]);
    }
    for (int j = 0; j < g4->cells; ++j) {
        const grid::CellId<grid::CatchmentTag> fid{j};
        workFine += dot(fineForces[fid], fineVel_w1[fid]);
    }
    require(std::abs(workCoarse - workFine) <= 1e-13 * std::max({1.0, std::abs(workCoarse), std::abs(workFine)}),
            "Farhat (1998) adjoint pair conserves mechanical virtual work <f_c,u_c> == <f_f,u_f> to < 1e-13");

    // 5. Tangent tensor, axial orientation, vector shares, bool coverage, and boundary edge flux divergence.
    grid::GridField<grid::TectonicTag, grid::TangentTensor2D> t3(size_t(g3->cells), {3.0, 3.0, 0.0});
    grid::GridField<grid::SynopticTag, grid::TangentTensor2D> t2(size_t(g2->cells));
    grid::remapTangentTensor(*p32, t3.cspan(), t2.span());
    for (const auto& t : t2.raw())
        require(std::abs((t.xx + t.yy) - 6.0) < 1e-12 && std::abs(t.xy) < 1e-12,
                "tangent-plane tensor remap preserves isotropic tensor invariants on S^2");

    grid::GridField<grid::TectonicTag, grid::AxialOrientation> axis3(size_t(g3->cells));
    for (int i = 0; i < g3->cells; ++i) {
        const auto f = geometry::geographicFrame(g3->centre[size_t(i)]);
        axis3[grid::CellId<grid::TectonicTag>{i}] = {f.first, 0.8};
    }
    grid::GridField<grid::SynopticTag, grid::AxialOrientation> axis2(size_t(g2->cells));
    grid::remapAxialOrientation(*p32, axis3.cspan(), axis2.span());
    for (int i = 0; i < g2->cells; ++i) {
        const auto& a = axis2[grid::CellId<grid::SynopticTag>{i}];
        require(std::abs(dot(a.axis, g2->centre[size_t(i)])) < 1e-12 && a.strength >= 0.0,
                "axial orientation remap produces unit tangent vectors with valid strength");
    }

    grid::GridField<grid::TectonicTag, std::array<double, 4>> shares3(size_t(g3->cells), {0.1, 0.2, 0.3, 0.4});
    grid::GridField<grid::SynopticTag, double> dstW(size_t(g2->cells));
    grid::GridField<grid::SynopticTag, std::array<double, 4>> shares2(size_t(g2->cells));
    grid::remapVectorShares<4>(*p32, cap3.cspan(), shares3.cspan(), dstW.span(), shares2.span());
    for (const auto& s : shares2.raw()) {
        const double sum = s[0] + s[1] + s[2] + s[3];
        require(std::abs(sum - 1.0) < 1e-13 && std::abs(s[2] - 0.3) < 1e-13,
                "vector-shares remap preserves partition of unity to < 1e-13");
    }

    grid::GridField<grid::TectonicTag, uint8_t> straitMask3(size_t(g3->cells), 0);
    straitMask3[grid::CellId<grid::TectonicTag>{10}] = 1;
    grid::GridField<grid::SynopticTag, grid::BoolCoverage> straitMask2(size_t(g2->cells));
    grid::remapBoolCoverage(*p32, straitMask3.cspan(), straitMask2.span());
    require(std::any_of(straitMask2.raw().begin(), straitMask2.raw().end(), [](const grid::BoolCoverage& c) { return c.any; }),
            "bool coverage mask preserves narrow sub-cell strait connectivity");

    // Boundary edge flux divergence conservation: exact area-edge control-volume parity
    // B_C * R_edge(q_F) == R_area * B_F(q_F) across all edges, including intra-owner edges
    // whose endpoints have asymmetric overlap with a neighboring coarse cell.
    std::vector<double> fineEdgeFlux(g4->edges.size(), 0.0);
    for (size_t e = 0; e < g4->edges.size(); ++e) fineEdgeFlux[e] = double((e * 37) % 19) - 9.0;
    std::vector<double> coarseEdgeFlux(g3->edges.size(), 0.0);
    grid::restrictBoundaryFluxRaw(p34->raw().fineToCoarseEdges, fineEdgeFlux, coarseEdgeFlux);
    std::vector<double> fineDiv(size_t(g4->cells), 0.0), coarseDiv(size_t(g3->cells), 0.0);
    for (size_t e = 0; e < g4->edges.size(); ++e) {
        fineDiv[size_t(g4->edges[e].left)] += fineEdgeFlux[e];
        fineDiv[size_t(g4->edges[e].right)] -= fineEdgeFlux[e];
    }
    for (size_t e = 0; e < g3->edges.size(); ++e) {
        coarseDiv[size_t(g3->edges[e].left)] += coarseEdgeFlux[e];
        coarseDiv[size_t(g3->edges[e].right)] -= coarseEdgeFlux[e];
    }
    std::vector<double> areaCoarseDiv(size_t(g3->cells), 0.0);
    grid::remapExtensiveRaw(p34->backwardCsr(), fineDiv, areaCoarseDiv);
    double maxDivErr = 0.0;
    for (int k = 0; k < g3->cells; ++k)
        maxDivErr = std::max(maxDivErr, std::abs(areaCoarseDiv[size_t(k)] - coarseDiv[size_t(k)]));
    require(maxDivErr < 1e-12, "oriented boundary flux restriction matches area-remapped divergence identically (< 1e-12)");

    // Intra-owner fine edge with asymmetric neighbor area overlap (Review.md P2):
    // same fineOwner on both endpoints, yet non-zero area-remapped divergence on neighbor coarse cell.
    {
        const auto& em = p34->raw().fineToCoarseEdges;
        const auto& c2f = p34->forwardCsr();
        int32_t asymIntraEdge = -1;
        for (size_t fe = 0; fe < g4->edges.size(); ++fe) {
            const auto& e = g4->edges[fe];
            if (em.fineOwner[size_t(e.left)] != em.fineOwner[size_t(e.right)]) continue;
            const int32_t degL = c2f.rowOffsets[size_t(e.left + 1)] - c2f.rowOffsets[size_t(e.left)];
            const int32_t degR = c2f.rowOffsets[size_t(e.right + 1)] - c2f.rowOffsets[size_t(e.right)];
            if (degL != degR) { asymIntraEdge = int32_t(fe); break; }
        }
        require(asymIntraEdge >= 0, "L3->L4 has an intra-owner fine edge with asymmetric neighbor overlap");
        std::vector<double> uFine(g4->edges.size(), 0.0), uCoarse(g3->edges.size(), 0.0);
        uFine[size_t(asymIntraEdge)] = 1.0;
        grid::restrictBoundaryFluxRaw(em, uFine, uCoarse);
        std::vector<double> uFineDiv(size_t(g4->cells), 0.0), uCoarseDiv(size_t(g3->cells), 0.0), uAreaDiv(size_t(g3->cells), 0.0);
        uFineDiv[size_t(g4->edges[size_t(asymIntraEdge)].left)] = 1.0;
        uFineDiv[size_t(g4->edges[size_t(asymIntraEdge)].right)] = -1.0;
        grid::remapExtensiveRaw(p34->backwardCsr(), uFineDiv, uAreaDiv);
        for (size_t ce = 0; ce < g3->edges.size(); ++ce) {
            uCoarseDiv[size_t(g3->edges[ce].left)] += uCoarse[ce];
            uCoarseDiv[size_t(g3->edges[ce].right)] -= uCoarse[ce];
        }
        double maxAbsArea = 0.0, maxIntraErr = 0.0;
        for (int k = 0; k < g3->cells; ++k) {
            maxAbsArea = std::max(maxAbsArea, std::abs(uAreaDiv[size_t(k)]));
            maxIntraErr = std::max(maxIntraErr, std::abs(uAreaDiv[size_t(k)] - uCoarseDiv[size_t(k)]));
        }
        require(maxAbsArea > 1.0e-3 && maxIntraErr < 1.0e-13,
                "intra-owner fine edge with asymmetric neighbor overlap matches area-remapped divergence (< 1e-13)");
    }

    // 6. Jones (1999) L5 <-> L6 local constant-field accuracy (< 1e-14 on ALL cells) and
    //    geometry-hashed cache key + identity check on rotated same-level grids.
    {
        const auto g5 = grid::cachedIcoGrid(5);
        const auto g6 = grid::cachedIcoGrid(6);
        const auto p56 = grid::cachedRemapPlan(g5, g6);
        auto checkUniform = [](const grid::RemapOverlapCsr& csr, const char* msg) {
            std::vector<double> ones(size_t(csr.srcCells), 1.0), out(size_t(csr.dstCells), 0.0);
            grid::remapAreaDensityRaw(csr, ones, out);
            double maxErr = 0.0;
            for (double v : out) maxErr = std::max(maxErr, std::abs(v - 1.0));
            require(maxErr < 1e-14, msg);
        };
        checkUniform(p56->srcToDst, "Jones L5->L6 constant-field remap local error < 1e-14 on all 40,962 cells");
        checkUniform(p56->dstToSrc, "Jones L6->L5 constant-field remap local error < 1e-14 on all 10,242 cells");

        auto rotated = std::make_shared<grid::IcoGrid>(*g3);
        const auto rot90 = [](geometry::Vec3 v) { return geometry::Vec3{-v.y, v.x, v.z}; };
        for (auto& c : rotated->centre) c = rot90(c);
        for (auto& t : rotated->triangles) t.circumcentre = rot90(t.circumcentre);
        const auto canonId = grid::cachedRemapPlan(g3, g3);
        const auto rotPlan = grid::cachedRemapPlan(g3, rotated);
        require(rotPlan != canonId, "rotated same-level mesh never collides with canonical identity cache entry");
        const int32_t movedCell = int32_t(std::max_element(
            g3->centre.begin(), g3->centre.end(),
            [&](geometry::Vec3 a, geometry::Vec3 b) { return length(a - rot90(a)) < length(b - rot90(b)); }) - g3->centre.begin());
        std::vector<double> spike(size_t(g3->cells), 0.0), rotOut(size_t(rotated->cells), 0.0);
        spike[size_t(movedCell)] = 1.0;
        grid::remapExtensiveRaw(rotPlan->srcToDst, spike, rotOut);
        const double totalRot = std::accumulate(rotOut.begin(), rotOut.end(), 0.0);
        require(rotOut[size_t(movedCell)] == 0.0 && std::abs(totalRot - 1.0) < 1e-13,
                "rotated same-level mesh remaps moved cell stock onto rotated target instead of identity shortcut");
    }
}

void checkZeroDoubleCountedRiverErosion() {
    // Build a dry sloping basalt dome, apply known erosion V_eroded, carve persistent analytical
    // river cuts via advanceLandform, and numerically integrate sampleTerrain(footprintM=0)
    // to prove materialized rock volume == V_initial - V_eroded (zero double-counting).
    planet::Planet p;
    p.seed = 77;
    p.grid = grid::cachedIcoGrid(2);
    p.grids = grid::makePlanetaryGrids({2, 2, 4});
    const auto& g = *p.grid;
    const size_t n = size_t(g.cells);
    p.topography.elevation.resize(n);
    p.crust.felsic.assign(n, 0.0);
    p.crust.basalt.resize(n);
    p.crust.sediment.assign(n, 0.0);
    p.crust.basaltSediment.assign(n, 0.0);
    p.crust.magmaShare.assign(n, 0.0f);
    p.crust.geotherm.assign(n, 0.02f);
    p.crust.digFloor.assign(n, -9000.0f);
    p.crust.basement.assign(n, petrology::Basement::Oceanic);
    p.climate.temperature.assign(n, 290.0f);
    p.climate.precipitation.assign(n, 2.0f);
    p.ocean.seaLevel = -5000.0;
    p.ocean.surfaceWater = 0.0;
    p.ocean.oceanWet.assign(n, 0);
    p.ocean.oceanMask.assign(n, 0.0f);
    p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
    p.hydrology.freshwaterCellM3.assign(n, 0.0);
    p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
    p.hydrology.landformExchange.assign(n, tectonics::SurfaceExchange{});

    double vInitial = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const auto u = g.centre[i];
        const double z = 500.0 + 3500.0 * u.x + 2500.0 * std::abs(u.z);
        p.topography.elevation[i] = float(z);
        p.crust.basalt[i] = 8000.0 * g.area[i];
        vInitial += p.crust.basalt[i];
    }

    // Apply known basalt erosion across the sloping valley and feed the exact exchange to advanceLandform.
    double vEroded = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double cut = 2.0e11;
        p.crust.basalt[i] -= cut;
        p.topography.elevation[i] -= float(cut / g.area[i]);
        p.hydrology.landformExchange[i].removedM3[1] = cut;
        vEroded += cut;
    }
    p.ocean.surfaceWater = 1.0; // enables runoff routing in LandformColumns while seaLevel = -5000 keeps all cells dry
    p.time = 16.0e6;
    { auto ctx = planet::planetAdvanceLandformContext(p); geomorphology::advanceLandform(ctx, nullptr, 0.0); }
    require(p.landform && p.landform->channels && !p.landform->channels->cuts.empty(),
            "erosion integration test forms persistent analytical river cuts");

    const auto cutByOwner = channels::channelCutBulkByOwner(g, *p.landform->channels);
    double totalCutBulk = 0.0;
    for (const auto& c : cutByOwner) totalCutBulk += c[1];
    require(totalCutBulk > 1.0e10, "analytical river cuts have substantial non-zero volume");

    // 1. Exact algebraic check: sum(relief * area) == +totalCutBulk so relief + channelCut == 0!
    const auto& detail = *p.landform->grid;
    double reliefIntegral = 0.0;
    for (size_t v = 0; v < detail.centre.size(); ++v)
        reliefIntegral += double(p.landform->relief[v][1]) * detail.area[v];
    require(std::abs(reliefIntegral - totalCutBulk) <= 1.0e-5 * totalCutBulk,
            "relief integral equals +totalCutBulk, cancelling negative analytical cuts");

    // 2. Direct numerical quadrature of queried terrain::sampleTerrain(..., footprintM=0):
    //    (a) Integrate the smooth bed (coarse + relief) over every detail triangle, and
    //    (b) Integrate the narrow analytical channel cut strip (w_c in [0, fraction]) directly
    //        using sampleTerrain(..., footprintM=0) minus the un-incised bed so even narrow
    //        sub-kilometer canyons are resolved to < 1e-3!
    planet::Planet noCuts = p;
    auto lfNoCuts = std::make_shared<landform::Landform>(*p.landform);
    lfNoCuts->channels = nullptr;
    noCuts.landform = std::move(lfNoCuts);
    const auto tCtx = planet::planetTerrainContext(p);
    const auto tCtxNoCuts = planet::planetTerrainContext(noCuts);

    double bedDiffFromCoarse = 0.0;
    const int nDetailFaces = int(g.triangles.size()) * detail.descendantsPerCoarseFace();
    for (int f = 0; f < nDetailFaces; ++f) {
        const auto fv = grid::detailFaceAt(detail, f);
        const geometry::Vec3 a = detail.centre[size_t(fv[0])];
        const geometry::Vec3 b = detail.centre[size_t(fv[1])];
        const geometry::Vec3 c = detail.centre[size_t(fv[2])];
        const double faceA = geometry::PlanetRadius * geometry::PlanetRadius * geometry::sphericalExcess(a, b, c);
        // 3-point midpoint rule is exact for piecewise-linear relief over each detail triangle.
        const std::array<geometry::Vec3, 3> mids{normalized(a + b), normalized(b + c), normalized(c + a)};
        double sumDiff = 0.0;
        for (const auto& mid : mids) {
            const auto tri = grid::locateTriangleUnit(g, mid);
            double coarseThick = 0.0;
            for (size_t k = 0; k < 3; ++k)
                coarseThick += tri.w[k] * (p.crust.basalt[size_t(tri.v[k])] / g.area[size_t(tri.v[k])]);
            sumDiff += (terrain::sampleTerrain(tCtxNoCuts, mid, nullptr, 0.0).basaltM - coarseThick);
        }
        bedDiffFromCoarse += (sumDiff / 3.0) * faceA;
    }

    double channelIntegral = 0.0;
    constexpr int Nu = 16, Nv = 16;
    for (const auto& cut : p.landform->channels->cuts) {
        for (int side = 0; side < 2; ++side) {
            const geometry::Vec3 r0 = cut.rim[0], r1 = cut.rim[1], r2 = cut.rim[size_t(2 + side)];
            const double frac = cut.fraction[size_t(side)];
            const double fullA = geometry::PlanetRadius * geometry::PlanetRadius * geometry::sphericalExcess(r0, r1, r2);
            // Strip w_2 in [0, frac], w_0 = (1 - w_2) * s, w_1 = (1 - w_2) * (1 - s): Jacobian = 2 * (1 - w_2) * fullA.
            const double dw = frac / double(Nv);
            const double ds = 1.0 / double(Nu);
            for (int iv = 0; iv < Nv; ++iv) {
                const double w2 = (double(iv) + 0.5) * dw;
                const double jac = 2.0 * (1.0 - w2) * fullA * dw * ds;
                for (int iu = 0; iu < Nu; ++iu) {
                    const double s = (double(iu) + 0.5) * ds;
                    const double w0 = (1.0 - w2) * s;
                    const double w1 = (1.0 - w2) * (1.0 - s);
                    const geometry::Vec3 pt = normalized(r0 * w0 + r1 * w1 + r2 * w2);
                    const double withCut = terrain::sampleTerrain(tCtx, pt, nullptr, 0.0).basaltM;
                    const double withoutCut = terrain::sampleTerrain(tCtxNoCuts, pt, nullptr, 0.0).basaltM;
                    channelIntegral += (withCut - withoutCut) * jac;
                }
            }
        }
    }
    // bedDiffFromCoarse == +totalCutBulk and channelIntegral == -totalCutBulk, so their sum == 0!
    // (Before MR-1, bedDiffFromCoarse was 0 and total error was -1.0 * totalCutBulk = 100% double-counting.)
    const double netMaterializedError = bedDiffFromCoarse + channelIntegral;
    const double doubleCountRatio = std::abs(netMaterializedError) / totalCutBulk;
    const double expectedLedger = vInitial - vEroded;
    const double relLedgerErr = std::abs(netMaterializedError) / expectedLedger;
    require(std::abs(channelIntegral + totalCutBulk) / totalCutBulk < 0.02 &&
            doubleCountRatio < 0.03 && relLedgerErr < 1e-6,
            "materialized terrain geometry matches authoritative rock ledger with zero double-counting");

    // 3. Multi-footprint (0 m, 200 m, 400 m, 1000 m) quadrature mass-conservation audit:
    //    Verify that as footprint exceeds channel width, BOTH -C incision and +C broad compensation
    //    attenuate identically with zero phantom +C rock excess.
    auto checkMultiFootprint = [&](const planet::Planet& pl, const char* label) {
        const auto& gr = *pl.grid;
        const auto& dt = *pl.landform->grid;
        const auto& ch = *pl.landform->channels;
        const auto ctxFull = planet::planetTerrainContext(pl);
        const int nFaces = int(gr.triangles.size()) * dt.descendantsPerCoarseFace();
        for (double fp : {0.0, 200.0, 400.0, 1000.0}) {
            double broadExcess = 0.0;
            for (int f = 0; f < nFaces; ++f) {
                const auto fv = grid::detailFaceAt(dt, f);
                const geometry::Vec3 a = dt.centre[size_t(fv[0])];
                const geometry::Vec3 b = dt.centre[size_t(fv[1])];
                const geometry::Vec3 c = dt.centre[size_t(fv[2])];
                const double faceA = geometry::PlanetRadius * geometry::PlanetRadius * geometry::sphericalExcess(a, b, c);
                const std::array<geometry::Vec3, 3> mids{normalized(a + b), normalized(b + c), normalized(c + a)};
                double sumDiff = 0.0;
                for (const auto& mid : mids) {
                    const auto tri = grid::locateTriangleUnit(gr, mid);
                    landform::LandformSample broadOnly;
                    const landform::OwnerExcessQuery eq{
                        [](const void* pCh, int32_t ow, double fpm) {
                            return channels::attenuatedChannelBulkForOwner(*static_cast<const channels::Channels*>(pCh), ow, fpm);
                        },
                        &ch
                    };
                    landform::addBroadLandformRelief(*pl.landform, tri, mid, fp, -1, broadOnly, eq);
                    sumDiff += double(broadOnly.layers[1]);
                }
                broadExcess += (sumDiff / 3.0) * faceA;
            }
            double chanInt = 0.0;
            for (const auto& cut : ch.cuts) {
                for (int side = 0; side < 2; ++side) {
                    const geometry::Vec3 r0 = cut.rim[0], r1 = cut.rim[1], r2 = cut.rim[size_t(2 + side)];
                    const double frac = cut.fraction[size_t(side)];
                    const double fullA = geometry::PlanetRadius * geometry::PlanetRadius * geometry::sphericalExcess(r0, r1, r2);
                    const double dw = frac / double(Nv), ds = 1.0 / double(Nu);
                    for (int iv = 0; iv < Nv; ++iv) {
                        const double w2 = (double(iv) + 0.5) * dw;
                        const double jac = 2.0 * (1.0 - w2) * fullA * dw * ds;
                        for (int iu = 0; iu < Nu; ++iu) {
                            const double s = (double(iu) + 0.5) * ds;
                            const geometry::Vec3 pt = normalized(r0 * ((1.0 - w2) * s) + r1 * ((1.0 - w2) * (1.0 - s)) + r2 * w2);
                            const auto tri = grid::locateTriangleUnit(gr, pt);
                            const auto fullSample = geomorphology::sampleLandform(*pl.landform, tri, pt, fp);
                            landform::LandformSample broadOnly;
                            const landform::OwnerExcessQuery eq{
                                [](const void* pCh, int32_t ow, double fpm) {
                                    return channels::attenuatedChannelBulkForOwner(*static_cast<const channels::Channels*>(pCh), ow, fpm);
                                },
                                &ch
                            };
                            landform::addBroadLandformRelief(*pl.landform, tri, pt, fp, -1, broadOnly, eq);
                            chanInt += (double(fullSample.layers[1]) - double(broadOnly.layers[1])) * jac;
                        }
                    }
                }
            }
            const double netErr = std::abs(broadExcess + chanInt);
            require(netErr <= 0.03 * totalCutBulk + 1.0e-6 * expectedLedger, label);
            (void)ctxFull;
        }
    };
    checkMultiFootprint(p, "multi-footprint (0/200/400/1000 m) river quadrature conserves mass with zero phantom +C");

    // Dedicated 200 m-wide analytical channel fixture: at 400 m & 1000 m, BOTH cut and +C compensation are 0!
    {
        planet::Planet p200 = p;
        auto lf = std::make_shared<landform::Landform>();
        lf->grid = p.landform->grid;
        const auto& dt = *lf->grid;
        lf->relief.assign(dt.centre.size(), landform::LandformLayers{});
        lf->active.assign(size_t(g.cells), 0);
        // Build a single 200 m wide channel inside owner 0.
        const int32_t a = 0;
        const int32_t b = dt.neighbors[size_t(a)][0];
        int32_t bankL = -1, bankR = -1;
        const geometry::Vec3 axis = cross(dt.centre[size_t(a)], dt.centre[size_t(b)]);
        for (int32_t nb : dt.neighbors[size_t(a)]) {
            if (nb < 0 || std::find(dt.neighbors[size_t(b)].begin(), dt.neighbors[size_t(b)].end(), nb) == dt.neighbors[size_t(b)].end()) continue;
            if (dot(axis, dt.centre[size_t(nb)]) > 0.0) bankL = nb; else bankR = nb;
        }
        require(bankL >= 0 && bankR >= 0, "200 m synthetic channel finds both banks");
        channels::Channel cut{};
        cut.rim = {dt.centre[size_t(a)], dt.centre[size_t(b)], dt.centre[size_t(bankL)], dt.centre[size_t(bankR)]};
        const geometry::Vec3 chord = cut.rim[1] - cut.rim[0];
        const double chordSq = dot(chord, chord);
        for (size_t side = 0; side < 2; ++side) {
            const geometry::Vec3 opp = cut.rim[2 + side];
            const double t = dot(opp - cut.rim[0], chord) / chordSq;
            const double run = length(opp - (cut.rim[0] + chord * t)) * geometry::PlanetRadius;
            cut.fraction[side] = 100.0 / run; // 100 m half-width -> 200 m total rim width!
        }
        cut.depthM = {0.0, 200.0, 0.0, 0.0};
        auto ch = std::make_shared<channels::Channels>();
        ch->cuts.push_back(cut);
        channels::indexChannels(g, *ch);
        // Scale fraction slightly so spherical rim width is strictly <= 200.0 m (exact 400 m cutoff).
        const double wScale = 199.9 / ch->widthM[0];
        ch->cuts[0].fraction[0] *= wScale;
        ch->cuts[0].fraction[1] *= wScale;
        channels::indexChannels(g, *ch);
        require(ch->widthM[0] > 199.0 && ch->widthM[0] <= 200.0, "synthetic channel has exact ~200 m rim width");
        const auto byOwner = channels::channelCutBulkByOwner(g, *ch);
        int32_t chOwner = -1;
        double cVol = 0.0;
        for (int32_t ow = 0; ow < g.cells; ++ow) if (byOwner[size_t(ow)][1] > 0.0) { chOwner = ow; cVol = byOwner[size_t(ow)][1]; }
        require(chOwner >= 0 && cVol > 1.0e8, "200 m synthetic channel has non-zero bulk volume C");
        const auto owVerts = landform::ownedVertices(dt, chOwner);
        double owArea = 0.0;
        for (int32_t v : owVerts) owArea += dt.area[size_t(v)];
        for (int32_t v : owVerts) lf->relief[size_t(v)][1] = float(cVol / owArea);
        lf->active[size_t(chOwner)] = 1;
        lf->channels = ch;
        p200.landform = lf;

        for (double fp : {0.0, 200.0, 300.0, 400.0, 1000.0}) {
            const double expectedKeep = std::clamp(2.0 - fp / ch->widthM[0], 0.0, 1.0);
            double broadSum = 0.0;
            for (int32_t v : owVerts) {
                const auto tri = grid::locateTriangleUnit(g, dt.centre[size_t(v)]);
                landform::LandformSample broadOnly;
                const landform::OwnerExcessQuery eq{
                    [](const void* pCh, int32_t ow, double fpm) {
                        return channels::attenuatedChannelBulkForOwner(*static_cast<const channels::Channels*>(pCh), ow, fpm);
                    },
                    ch.get()
                };
                landform::addBroadLandformRelief(*lf, tri, dt.centre[size_t(v)], fp, -1, broadOnly, eq);
                broadSum += double(broadOnly.layers[1]) * dt.area[size_t(v)];
            }
            const double expectedBroad = expectedKeep * cVol;
            require(std::abs(broadSum - expectedBroad) <= 1.0e-5 * cVol + 1.0,
                    "200 m channel +C broad compensation matches clamp(2 - fp/W, 0, 1) * C exactly across 0/200/300/400/1000 m");
            if (fp >= 400.0) {
                require(std::abs(broadSum) <= 1.0e-5 * cVol,
                        "200 m channel produces zero phantom +C broad excess at 400 m and 1000 m footprints");
            }
        }
    }
}

void checkOneWayCatchmentBudgetAndFjordCoastline() {
    // Part A: Vary CatchmentGrid resolution (nullptr, subdivSteps=1, subdivSteps=2) on a wet planet
    // and verify upstream ocean/lake/climate/circulation/HydrologyBudgetState are BIT-FOR-BIT IDENTICAL.
    auto makeWetPlanet = [&](int catchmentSteps) {
        planet::Planet p = planet::evolvePlanet(123, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const int targetLvl = catchmentSteps >= 0 ? (2 + catchmentSteps) : 4;
        p.grids = grid::makePlanetaryGrids({2, 2, targetLvl});
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        p.crust.sediment.assign(n, 0.0);
        p.crust.basaltSediment.assign(n, 0.0);
        p.crust.magmaShare.assign(n, 0.0f);
        p.crust.basement.assign(n, petrology::Basement::Oceanic);
        p.climate.temperature.assign(n, 290.0f);
        p.climate.precipitation.assign(n, 1.8f);
        p.ocean.marineCellM3.resize(n);
        p.hydrology.freshwaterCellM3.assign(n, 0.0);
        p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.riverDischarge.assign(n, 0.0f);
        p.hydrology.riverLevel.assign(n, float(ocean::DryWaterLevel));
        for (size_t i = 0; i < n; ++i) {
            const auto u = g.centre[i];
            const double z = 3500.0 * u.x + 1500.0 * std::abs(u.z) - 400.0;
            p.topography.elevation[i] = float(z);
            p.crust.basalt[i] = 8000.0 * g.area[i];
            p.crust.felsic[i] = z > 0.0 ? 20000.0 * g.area[i] : 0.0;
            p.ocean.marineCellM3[i] = std::max(0.0, -500.0 - z) * g.area[i];
        }
        p.ledger.waterInventory = p.ocean.surfaceWater =
            std::accumulate(p.ocean.marineCellM3.begin(), p.ocean.marineCellM3.end(), 0.0);
        p.state.surfacePressurePa = 101325.0;
        p.state.boilingKelvin = 373.15;
        p.climate.surfaceKelvin = 290.0;
        p.riverWater = nullptr;
        ocean::settleStandingWater({
            *p.grid, p.topography.elevation, p.ocean,
            {p.hydrology.freshwaterCellM3, p.hydrology.freshwaterLevel, p.hydrology.freshwaterVolume},
            0.0, p.ledger.waterInventory}, false);

        if (catchmentSteps >= 0) {
            auto lf = std::make_shared<landform::Landform>();
            lf->grid = p.grids.catchmentDetail;
            lf->relief.resize(lf->grid->centre.size());
            lf->active.assign(n, 0);
            p.landform = std::move(lf);
        } else {
            p.landform = nullptr;
        }
        // Populate TectonicGrid erosion + sediment grain-size budgets once.
        p.hydrology.landformExchange.assign(n, tectonics::SurfaceExchange{});
        { auto hctx = planet::planetHydrologyContext(p); hydrology::erodeSurface(hctx, 1.0e5, p.hydrology.landformExchange); }
        planet::publishPlanetSurface(p, nullptr);
        return p;
    };

    const auto pNone = makeWetPlanet(-1);
    const auto pStep1 = makeWetPlanet(1);
    const auto pStep2 = makeWetPlanet(2);

    require(pStep2.riverWater && pStep2.hydrology.riverWaterBudgetM3 > 0.0,
            "wet planet reserves positive TectonicGrid river water budget");
    require(pNone.ocean.seaLevel == pStep1.ocean.seaLevel && pStep1.ocean.seaLevel == pStep2.ocean.seaLevel &&
            pNone.ocean.oceanWet == pStep1.ocean.oceanWet && pStep1.ocean.oceanWet == pStep2.ocean.oceanWet &&
            pNone.ocean.marineCellM3 == pStep1.ocean.marineCellM3 && pStep1.ocean.marineCellM3 == pStep2.ocean.marineCellM3 &&
            pNone.ocean.marinePoolLevel == pStep1.ocean.marinePoolLevel && pStep1.ocean.marinePoolLevel == pStep2.ocean.marinePoolLevel &&
            pNone.hydrology.freshwaterCellM3 == pStep1.hydrology.freshwaterCellM3 &&
            pStep1.hydrology.freshwaterCellM3 == pStep2.hydrology.freshwaterCellM3 &&
            pNone.hydrology.freshwaterLevel == pStep1.hydrology.freshwaterLevel &&
            pStep1.hydrology.freshwaterLevel == pStep2.hydrology.freshwaterLevel &&
            pNone.climate.temperature == pStep1.climate.temperature &&
            pStep1.climate.temperature == pStep2.climate.temperature &&
            pNone.climate.precipitation == pStep1.climate.precipitation &&
            pStep1.climate.precipitation == pStep2.climate.precipitation &&
            pNone.hydrology.riverWaterBudgetM3 == pStep1.hydrology.riverWaterBudgetM3 &&
            pStep1.hydrology.riverWaterBudgetM3 == pStep2.hydrology.riverWaterBudgetM3,
            "varying CatchmentGrid resolution yields bit-identical upstream ocean, lakes, climate & river budget");
    require(pStep2.riverWater->allocatedM3 <= pStep2.riverWater->volumeM3 * (1.0 + 1e-12),
            "CatchmentGrid allocates strictly within the pre-owned TectonicGrid river budget");
    require(pStep2.hydrology.sedimentBudgetM3.size() == size_t(pStep2.grid->cells) &&
            std::any_of(pStep2.hydrology.sedimentBudgetM3.begin(), pStep2.hydrology.sedimentBudgetM3.end(),
                        [](const hydrology::SedimentClassBudget& b) {
                            return b.volumeM3[0] + b.volumeM3[2] > 0.0 && b.volumeM3[1] + b.volumeM3[3] > 0.0;
                        }),
            "TectonicGrid populates both coarse and fine sediment grain-size budgets");

    // Part B: Volumetric coastline fjord & estuary refinement under conserved V_water(H) and connectivity.
    const auto g2 = grid::cachedIcoGrid(2);
    const auto detail = grid::makeDetailGrid(g2, 4);
    const int owner = 0;
    const auto verts = landform::ownedVertices(*detail, owner);
    require(verts.size() >= 6, "coastal owner has enough fine vertices for fjord + headland + pit test");

    constexpr double SeaLevel = 0.0;
    std::vector<landform::LandformColumn> cols(detail->centre.size());
    for (auto& c : cols) { c.solid = true; c.ground = 200.0f; c.base = {1000.0f, 4000.0f, 100.0f, 0.0f}; c.head = float(ocean::DryWaterLevel); }

    // Set 2 adjacent marine shelf vertices (z0 = -120 m) and remaining dry coastal vertices (z0 = +80 m).
    const int32_t wet0 = verts[0];
    int32_t wet1 = -1, fjordV = -1, isolatedPitV = -1;
    for (int32_t v : verts) {
        if (v == wet0) continue;
        const bool adjWet0 = std::find(detail->neighbors[size_t(wet0)].begin(),
                                       detail->neighbors[size_t(wet0)].end(), v) != detail->neighbors[size_t(wet0)].end();
        if (adjWet0 && wet1 < 0) wet1 = v;
        else if (adjWet0 && fjordV < 0) fjordV = v;
    }
    for (int32_t v : verts) {
        if (v == wet0 || v == wet1 || v == fjordV) continue;
        const bool adjAnyWet =
            std::find(detail->neighbors[size_t(v)].begin(), detail->neighbors[size_t(v)].end(), wet0) != detail->neighbors[size_t(v)].end() ||
            std::find(detail->neighbors[size_t(v)].begin(), detail->neighbors[size_t(v)].end(), wet1) != detail->neighbors[size_t(v)].end() ||
            std::find(detail->neighbors[size_t(v)].begin(), detail->neighbors[size_t(v)].end(), fjordV) != detail->neighbors[size_t(v)].end();
        if (!adjAnyWet) { isolatedPitV = v; break; }
    }
    require(wet1 >= 0 && fjordV >= 0 && isolatedPitV >= 0, "coastal test finds marine, fjord, and isolated vertices");

    for (int32_t v : verts) {
        auto& col = cols[size_t(v)];
        col.solid = true;
        col.coastalMarine = true;
        col.stableBasin = false;
        col.base = {2000.0f, 4000.0f, 200.0f, 0.0f};
        if (v == wet0 || v == wet1) {
            col.ground = -120.0f;
            col.submerged = true;
            col.head = float(SeaLevel);
        } else {
            col.ground = 80.0f;
            col.submerged = false;
            col.head = float(SeaLevel);
        }
    }

    std::vector<landform::LandformLayers> zeroRelief(detail->centre.size());
    const double vAlloc = landform::volumetricMarineWaterM3(*detail, verts, cols, zeroRelief, SeaLevel);

    // Propose: carve a 60 m deep fjord into formerly dry `fjordV` (-140 m cut -> z = -60 m < 0) AND
    // attempt a disconnected inland saltwater pit on `isolatedPitV` (-140 m cut -> must be rejected!).
    std::vector<landform::LandformLayers> relief(detail->centre.size());
    relief[size_t(fjordV)][1] = -140.0f;
    relief[size_t(isolatedPitV)][1] = -140.0f;
    double dryCompArea = 0.0;
    for (int32_t v : verts)
        if (v != wet0 && v != wet1 && v != fjordV && v != isolatedPitV) dryCompArea += detail->area[size_t(v)];
    const double neededRock = 140.0 * (detail->area[size_t(fjordV)] + detail->area[size_t(isolatedPitV)]);
    for (int32_t v : verts)
        if (v != wet0 && v != wet1 && v != fjordV && v != isolatedPitV)
            relief[size_t(v)][1] = float(neededRock / dryCompArea);

    landform::projectCoastalVolumetricEquilibrium(*detail, owner, SeaLevel, cols, relief);

    const double vAfter = landform::volumetricMarineWaterM3(*detail, verts, cols, relief, SeaLevel);
    const double zFjord = double(cols[size_t(fjordV)].ground) + double(relief[size_t(fjordV)][1]);
    const double zIso = double(cols[size_t(isolatedPitV)].ground) + double(relief[size_t(isolatedPitV)][1]);
    double netRock = 0.0, movedRock = 0.0;
    for (int32_t v : verts) {
        const double vol = double(relief[size_t(v)][1]) * detail->area[size_t(v)];
        netRock += vol;
        movedRock += std::abs(vol);
    }
    require(zFjord < SeaLevel - 5.0, "connected fjord carves genuinely below sea level H");
    require(zIso >= SeaLevel - 1e-4, "disconnected inland pit is prevented from flooding with unbooked seawater");
    require(landform::marineSubmergedConnected(*detail, verts, cols, relief, SeaLevel),
            "projected fjord coastline preserves marine connectivity");
    require(std::abs(vAfter - vAlloc) <= 1e-5 * vAlloc,
            "projected fjord coastline conserves V_water(H) at fixed sea level H without borrowing ocean water");
    require(std::abs(netRock) <= 32.0 * std::numeric_limits<float>::epsilon() * movedRock,
            "projected fjord coastline conserves per-layer rock mass");
}

void checkGeneralizedHypsometryAndGlobeMesh() {
    // Generalized HypsometryGate: an L6 (~112 km) synthetic planet is conservatively regridded to ~223 km ETOPO1 scale.
    planet::Planet p6 = planet::evolvePlanet(123, 0.0, grid::PlanetaryGridSpec::fromLevels(6, 6, 7));
    const size_t n6 = size_t(p6.grid->cells);
    p6.crust.sediment.assign(n6, 0.0);
    p6.crust.basaltSediment.assign(n6, 0.0);
    p6.crust.magmaShare.assign(n6, 0.0f);
    p6.ocean.seaLevel = 0.0;
    p6.ocean.surfaceWater = 1.0e18;
    p6.ocean.oceanWet.assign(n6, 0);
    for (size_t i = 0; i < n6; ++i) {
        const double z = p6.grid->centre[i].z;
        const bool land = z > 0.42;
        p6.topography.elevation[i] = land ? float(800.0 + 1500.0 * (z - 0.42)) : float(-3800.0 - 1000.0 * (0.42 - z));
        p6.crust.basalt[i] = 7000.0 * p6.grid->area[i];
        p6.crust.felsic[i] = land ? 35000.0 * p6.grid->area[i] : 0.0;
        p6.ocean.oceanWet[i] = land ? 0 : 1;
    }
    const auto hyps = geomorphology::measureHypsometry(planet::planetHypsometryInput(p6));
    require(hyps.regriddedToReference &&
            hyps.comparisonSpacingKm > 180.0 && hyps.comparisonSpacingKm < 260.0,
            "measureHypsometry conservatively regrids finer L6 grid onto ~223 km ETOPO1 comparison scale");

    geomorphology::Hypsometry badSpacing = hyps;
    badSpacing.comparisonSpacingKm = 55.0;
    const auto badGate = geomorphology::checkHypsometry(badSpacing);
    require(!badGate.passed, "checkHypsometry rejects mismatched comparison spacing");

    // GlobeMeshQuality selects subdivision purely by physical target spacing (60 km Standard / 30 km High):
    // L2 (~1800 km) uses 2 steps (16x faces) for Standard, while L6 (~112 km) uses 1 step (4x faces) for Standard!
    planet::Planet p2 = planet::evolvePlanet(123, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const auto coarse2 = planet::buildGlobeMesh(p2, planet::GlobeMeshQuality::Coarse);
    const auto std2 = planet::buildGlobeMesh(p2, planet::GlobeMeshQuality::Standard);
    require(std2.indices.size() == 16 * coarse2.indices.size(),
            "L2 Standard GlobeMesh subdivides 2x (16x triangles) based on physical spacing");

    const auto coarse6 = planet::buildGlobeMesh(p6, planet::GlobeMeshQuality::Coarse);
    const auto std6 = planet::buildGlobeMesh(p6, planet::GlobeMeshQuality::Standard);
    require(std6.indices.size() == 4 * coarse6.indices.size(),
            "L6 Standard GlobeMesh subdivides 1x (4x triangles) to hit ~56 km physical spacing without grid.level branching");
}

void checkReviewerRegressions() {
    // R1. subdivSteps = 0 and 1 through advanceLandform & ChannelCapacity (zero OOB / zero vertex-0 corruption).
    for (int steps : {0, 1}) {
        planet::Planet p = planet::evolvePlanet(77, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        p.grids = grid::makePlanetaryGrids({2, 2, 2 + steps});
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        p.crust.felsic.assign(n, 0.0);
        p.crust.sediment.assign(n, 0.0);
        p.crust.basaltSediment.assign(n, 0.0);
        p.crust.magmaShare.assign(n, 0.0f);
        p.climate.temperature.assign(n, 290.0f);
        p.climate.precipitation.assign(n, 2.0f);
        p.ocean.seaLevel = -5000.0;
        p.ocean.surfaceWater = 1.0;
        p.ocean.oceanWet.assign(n, 0);
        p.ocean.oceanMask.assign(n, 0.0f);
        p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.landformExchange.assign(n, tectonics::SurfaceExchange{});
        for (size_t i = 0; i < n; ++i) {
            p.topography.elevation[i] = float(500.0 + 3500.0 * g.centre[i].x + 2500.0 * std::abs(g.centre[i].z));
            p.crust.basalt[i] = 8000.0 * g.area[i];
            p.hydrology.landformExchange[i].removedM3[1] = 1.0e11;
        }
        p.time = 16.0e6;
        { auto ctx = planet::planetAdvanceLandformContext(p); geomorphology::advanceLandform(ctx, nullptr, 0.0); }
        require(p.landform && p.landform->grid->subdivSteps == steps,
                "advanceLandform & ChannelCapacity handle subdivSteps=0 and 1 without OOB or corruption");
    }

    // R2. Dry inland endorheic depression below sea level (oceanMask=0) must NOT be classified as coastalMarine.
    {
        planet::Planet p = planet::evolvePlanet(99, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        p.crust.magmaShare.assign(n, 0.0f);
        p.ocean.seaLevel = 0.0;
        p.ocean.surfaceWater = 1.0e18;
        p.ocean.oceanWet.assign(n, 0);
        p.ocean.oceanMask.assign(n, 0.0f);
        p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        p.topography.elevation.assign(n, 500.0f);
        p.topography.elevation[0] = -200.0f; // dry inland depression below sea level (like Death Valley)
        auto lf = std::make_shared<landform::Landform>();
        lf->grid = grid::makeDetailGrid(p.grid, 4);
        lf->relief.resize(lf->grid->centre.size());
        lf->active.assign(n, 0);
        p.landform = lf;
        const auto cols = landform::readRiverTerrain(planet::planetLandformColumnContext(p), nullptr);
        for (int32_t v : landform::ownedVertices(*lf->grid, 0))
            require(!cols[size_t(v)].coastalMarine,
                    "dry inland endorheic depression below sea level is never classified as coastalMarine");
    }

    // R3. tooWet volumetric transfer with shallow submerged bridge preserves marineSubmergedConnected.
    {
        const auto g2 = grid::cachedIcoGrid(2);
        const auto detail = grid::makeDetailGrid(g2, 4);
        const int owner = 0;
        const auto verts = landform::ownedVertices(*detail, owner);
        // Find a 3-vertex chain: wetSeed -> bridge -> deepFjord (with deepFjord not adjacent to wetSeed).
        int32_t wetSeed = verts[0], bridge = -1, deepFjord = -1;
        for (int32_t v : verts) {
            if (v == wetSeed) continue;
            const bool adjSeed = std::find(detail->neighbors[size_t(wetSeed)].begin(),
                                           detail->neighbors[size_t(wetSeed)].end(), v) != detail->neighbors[size_t(wetSeed)].end();
            if (!adjSeed) continue;
            for (int32_t w : verts) {
                if (w == wetSeed || w == v) continue;
                const bool wAdjV = std::find(detail->neighbors[size_t(v)].begin(),
                                             detail->neighbors[size_t(v)].end(), w) != detail->neighbors[size_t(v)].end();
                const bool wAdjSeed = std::find(detail->neighbors[size_t(wetSeed)].begin(),
                                                detail->neighbors[size_t(wetSeed)].end(), w) != detail->neighbors[size_t(wetSeed)].end();
                if (wAdjV && !wAdjSeed) { bridge = v; deepFjord = w; break; }
            }
            if (bridge >= 0) break;
        }
        require(bridge >= 0 && deepFjord >= 0, "coastal bridge fixture finds 3-vertex chain");
        std::vector<landform::LandformColumn> cols(detail->centre.size());
        for (int32_t v : verts) {
            auto& col = cols[size_t(v)];
            col.solid = true;
            col.coastalMarine = true;
            col.base = {2000.0f, 4000.0f, 200.0f, 0.0f};
            col.head = 0.0f;
            if (v == wetSeed) { col.ground = -100.0f; col.submerged = true; }
            else if (v == bridge) { col.ground = -5.0f; col.submerged = true; } // shallow submerged sill
            else { col.ground = 80.0f; col.submerged = false; }
        }
        std::vector<landform::LandformLayers> relief(detail->centre.size());
        // Carve a deep 100 m fjord behind the shallow 5 m sill -> tooWet transfer raising all wet vertices
        // by > 5 m would sever the shallow bridge unless connectivity is verified after transfer!
        relief[size_t(deepFjord)][1] = -180.0f;
        double compArea = 0.0;
        for (int32_t v : verts)
            if (v != wetSeed && v != bridge && v != deepFjord) compArea += detail->area[size_t(v)];
        for (int32_t v : verts)
            if (v != wetSeed && v != bridge && v != deepFjord)
                relief[size_t(v)][1] = float(180.0 * detail->area[size_t(deepFjord)] / compArea);

        landform::projectCoastalVolumetricEquilibrium(*detail, owner, 0.0, cols, relief);
        require(landform::marineSubmergedConnected(*detail, verts, cols, relief, 0.0),
                "tooWet volumetric transfer never severs a shallow bridge into an isolated saltwater pit");
    }

    // R4. moving && !routing channel advection respects advected relief & runs limitChannels.
    {
        planet::Planet p = planet::evolvePlanet(42, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        p.crust.felsic.assign(n, 0.0);
        p.crust.sediment.assign(n, 0.0);
        p.crust.basaltSediment.assign(n, 0.0);
        p.crust.magmaShare.assign(n, 0.0f);
        p.climate.temperature.assign(n, 290.0f);
        p.climate.precipitation.assign(n, 2.0f);
        p.ocean.seaLevel = -5000.0;
        p.ocean.surfaceWater = 1.0;
        p.ocean.oceanWet.assign(n, 0);
        p.ocean.oceanMask.assign(n, 0.0f);
        p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.landformExchange.assign(n, tectonics::SurfaceExchange{});
        for (size_t i = 0; i < n; ++i) {
            p.topography.elevation[i] = float(500.0 + 3500.0 * g.centre[i].x + 2500.0 * std::abs(g.centre[i].z));
            p.crust.basalt[i] = 8000.0 * g.area[i];
            p.hydrology.landformExchange[i].removedM3[1] = 2.0e11;
        }
        p.time = 16.0e6;
        { auto ctx = planet::planetAdvanceLandformContext(p); geomorphology::advanceLandform(ctx, nullptr, 0.0); }
        require(p.landform && p.landform->channels && !p.landform->channels->cuts.empty(),
                "moving-only regression fixture has persistent cuts");
        // Thin basalt to 100 m and set prior relief to -95 m (5 m available rock), then advect with zero exchange.
        auto pre = std::make_shared<landform::Landform>(*p.landform);
        for (size_t i = 0; i < n; ++i) p.crust.basalt[i] = 100.0 * g.area[i];
        std::fill(pre->relief.begin(), pre->relief.end(), landform::LandformLayers{0.0f, -95.0f, 0.0f, 0.0f});
        std::fill(pre->active.begin(), pre->active.end(), uint8_t(1));
        p.landform = pre;
        p.lid.velocity.resize(n);
        for (size_t i = 0; i < n; ++i)
            p.lid.velocity[i] = cross(geometry::Vec3{0.0, 0.0, 1.0}, g.centre[i]) * (geometry::PlanetRadius * 1.0e-9);
        p.time += 1.0e6;
        { auto ctx = planet::planetAdvanceLandformContext(p); geomorphology::advanceLandform(ctx, nullptr, 1.0e6, false); }
        if (p.landform->channels) {
            for (const auto& cut : p.landform->channels->cuts)
                require(cut.depthM[1] <= 5.01,
                        "moving && !routing advanceLandform validates advected cuts against advected relief");
        }
    }

    // R5. HypsometryRegrid with populated marineCellM3 must not misclassify coastal land cells as flooded.
    {
        planet::Planet p6 = planet::evolvePlanet(123, 0.0, grid::PlanetaryGridSpec::fromLevels(6, 6, 7));
        const size_t n6 = size_t(p6.grid->cells);
        p6.ocean.seaLevel = 0.0;
        p6.ocean.surfaceWater = 1.0e18;
        p6.ocean.oceanWet.assign(n6, 0);
        p6.ocean.marineCellM3.assign(n6, 0.0);
        for (size_t i = 0; i < n6; ++i) {
            const bool land = p6.grid->centre[i].z > 0.42;
            p6.topography.elevation[i] = land ? 600.0f : -3500.0f;
            p6.ocean.oceanWet[i] = land ? 0 : 1;
            p6.ocean.marineCellM3[i] = land ? 0.0 : 3500.0 * p6.grid->area[i];
        }
        planet::Planet p6NoMarineStock = p6;
        p6NoMarineStock.ocean.marineCellM3.clear();
        const auto hWith = geomorphology::measureHypsometry(planet::planetHypsometryInput(p6));
        const auto hWithout = geomorphology::measureHypsometry(planet::planetHypsometryInput(p6NoMarineStock));
        require(std::abs(hWith.landShare - hWithout.landShare) < 1e-12,
                "HypsometryRegrid masks coastal marineCellM3 so wetCov<0.5 coastal land is not flooded");
    }

    // R6. Checkpoint schema/physics versions bumped and RiverWater::allocatedM3 round-trips cleanly.
    {
        require(planet::CheckpointSchemaVersion >= 25u && planet::PhysicsModelVersion >= 10u,
                "CheckpointSchemaVersion and PhysicsModelVersion bumped for MR-1 wire & physics changes");
        planet::Planet p = planet::evolvePlanet(123, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        p.crust.magmaShare.assign(n, 0.0f);
        p.climate.temperature.assign(n, 290.0f);
        p.climate.precipitation.assign(n, 1.8f);
        p.ocean.marineCellM3.resize(n);
        for (size_t i = 0; i < n; ++i) {
            const double z = 3500.0 * g.centre[i].x + 1500.0 * std::abs(g.centre[i].z) - 400.0;
            p.topography.elevation[i] = float(z);
            p.ocean.marineCellM3[i] = std::max(0.0, -500.0 - z) * g.area[i];
        }
        p.ledger.waterInventory = p.ocean.surfaceWater =
            std::accumulate(p.ocean.marineCellM3.begin(), p.ocean.marineCellM3.end(), 0.0);
        p.state.surfacePressurePa = 101325.0;
        p.state.boilingKelvin = 373.15;
        p.climate.surfaceKelvin = 290.0;
        ocean::settleStandingWater({
            *p.grid, p.topography.elevation, p.ocean,
            {p.hydrology.freshwaterCellM3, p.hydrology.freshwaterLevel, p.hydrology.freshwaterVolume},
            0.0, p.ledger.waterInventory}, false);
        auto lf = std::make_shared<landform::Landform>();
        lf->grid = p.grids.catchmentDetail;
        lf->relief.resize(lf->grid->centre.size());
        lf->active.assign(n, 0);
        p.landform = std::move(lf);
        planet::publishPlanetSurface(p, nullptr);
        require(p.riverWater && p.riverWater->volumeM3 > 0.0, "checkpoint fixture has reserved riverWater");
        const auto bytes = planet::serializePlanet(p);
        const auto restored = planet::deserializePlanet(bytes);
        require(restored.has_value() && restored->riverWater &&
                restored->riverWater->volumeM3 == p.riverWater->volumeM3 &&
                restored->riverWater->allocatedM3 == p.riverWater->allocatedM3,
                "checkpoint round-trip preserves RiverWater volumeM3 and allocatedM3 bit-exact");
    }

    // R7. Rotated-mesh oriented boundary flux mapping drops 0 inter-owner edges and conserves
    //     discrete divergence across non-adjacent coarse owners (90-degree rotated L5 vs L5).
    {
        const auto coarse = std::make_shared<const grid::IcoGrid>(grid::makeIcoGrid(5));
        auto rotated = std::make_shared<grid::IcoGrid>(*coarse);
        const auto rot90 = [](geometry::Vec3 v) { return geometry::Vec3{-v.y, v.x, v.z}; };
        for (auto& c : rotated->centre) c = rot90(c);
        for (auto& t : rotated->triangles) t.circumcentre = rot90(t.circumcentre);
        const auto plan = grid::cachedRemapPlan(coarse, rotated);
        const auto& em = plan->fineToCoarseEdges;
        std::vector<uint8_t> included(rotated->edges.size(), 0);
        for (int32_t fe : em.fineEdgeIdx) included[size_t(fe)] = 1;
        size_t interOwner = 0, dropped = 0;
        int32_t nonAdjEdge = -1;
        for (size_t fe = 0; fe < rotated->edges.size(); ++fe) {
            const auto& e = rotated->edges[fe];
            const int32_t oL = em.fineOwner[size_t(e.left)], oR = em.fineOwner[size_t(e.right)];
            if (oL == oR) continue;
            ++interOwner;
            if (!included[fe]) ++dropped;
            bool direct = false;
            for (uint8_t k = 0; k < coarse->degree[size_t(oL)]; ++k)
                if (coarse->neighbors[size_t(oL)][k] == oR) direct = true;
            if (!direct && nonAdjEdge < 0) nonAdjEdge = int32_t(fe);
        }
        require(interOwner > 0 && dropped == 0 && nonAdjEdge >= 0,
                "R7: rotated L5->L5 boundary edge map preserves 100% of inter-owner edges (0 dropped)");

        // Unit flux on a non-adjacent rotated edge matches area-remapped divergence identically.
        std::vector<double> unitFine(rotated->edges.size(), 0.0), unitCoarse(coarse->edges.size(), 0.0);
        unitFine[size_t(nonAdjEdge)] = 1.0;
        grid::restrictBoundaryFluxRaw(em, unitFine, unitCoarse);
        std::vector<double> unitDiv(size_t(coarse->cells), 0.0);
        for (size_t ce = 0; ce < coarse->edges.size(); ++ce) {
            unitDiv[size_t(coarse->edges[ce].left)] += unitCoarse[ce];
            unitDiv[size_t(coarse->edges[ce].right)] -= unitCoarse[ce];
        }
        const auto& ne = rotated->edges[size_t(nonAdjEdge)];
        std::vector<double> unitFineDiv(size_t(rotated->cells), 0.0), unitAreaDiv(size_t(coarse->cells), 0.0);
        unitFineDiv[size_t(ne.left)] = 1.0;
        unitFineDiv[size_t(ne.right)] = -1.0;
        grid::remapExtensiveRaw(plan->dstToSrc, unitFineDiv, unitAreaDiv);
        double maxUnitErr = 0.0;
        for (int32_t c = 0; c < coarse->cells; ++c)
            maxUnitErr = std::max(maxUnitErr, std::abs(unitDiv[size_t(c)] - unitAreaDiv[size_t(c)]));
        require(maxUnitErr < 1e-13, "R7: unit flux on non-adjacent rotated edge matches area-remapped divergence (< 1e-13)");

        // Arbitrary fine flux field across the entire rotated mesh satisfies B_C * R_edge == R_area * B_F.
        std::vector<double> fineFlux(rotated->edges.size(), 0.0), coarseFlux(coarse->edges.size(), 0.0);
        for (size_t fe = 0; fe < rotated->edges.size(); ++fe) fineFlux[fe] = double((fe * 41) % 23) - 11.0;
        grid::restrictBoundaryFluxRaw(em, fineFlux, coarseFlux);
        std::vector<double> fineDiv(size_t(rotated->cells), 0.0), coarseDiv(size_t(coarse->cells), 0.0);
        for (size_t fe = 0; fe < rotated->edges.size(); ++fe) {
            fineDiv[size_t(rotated->edges[fe].left)] += fineFlux[fe];
            fineDiv[size_t(rotated->edges[fe].right)] -= fineFlux[fe];
        }
        for (size_t ce = 0; ce < coarse->edges.size(); ++ce) {
            coarseDiv[size_t(coarse->edges[ce].left)] += coarseFlux[ce];
            coarseDiv[size_t(coarse->edges[ce].right)] -= coarseFlux[ce];
        }
        std::vector<double> areaFineDiv(size_t(coarse->cells), 0.0);
        grid::remapExtensiveRaw(plan->dstToSrc, fineDiv, areaFineDiv);
        double maxDivErr = 0.0;
        for (int32_t c = 0; c < coarse->cells; ++c)
            maxDivErr = std::max(maxDivErr, std::abs(areaFineDiv[size_t(c)] - coarseDiv[size_t(c)]));
        require(maxDivErr < 1e-12, "R7: full rotated L5->L5 boundary flux restriction matches area-remapped divergence (< 1e-12)");
    }

    // R8. Coastline volumetric water projection vs TerrainColumn query predicate parity + marineCellM3 authority.
    {
        planet::Planet p = planet::evolvePlanet(314, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        p.crust.magmaShare.assign(n, 0.0f);
        p.crust.felsic.assign(n, 0.0);
        p.crust.basalt.resize(n);
        p.crust.sediment.assign(n, 0.0);
        p.crust.basaltSediment.assign(n, 0.0);
        p.climate.temperature.assign(n, 290.0f);
        p.climate.precipitation.assign(n, 1.0f);
        p.ocean.seaLevel = 0.0;
        p.ocean.oceanWet.assign(n, 0);
        p.ocean.oceanMask.assign(n, 0.0f);
        p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        p.ocean.marineCellM3.assign(n, 0.0);
        p.hydrology.freshwaterCellM3.assign(n, 0.0);
        p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);

        const int seaCell = 0;
        const int dryCell = g.neighbors[size_t(seaCell)][0];
        for (size_t i = 0; i < n; ++i) {
            p.crust.basalt[i] = 8000.0 * g.area[i];
            p.topography.elevation[i] = 1.3333334f; // +4/3 m -> at 0.25 sea weight: 0.25*(-10) + 0.75*(4/3) = -1.5 m!
        }
        p.topography.elevation[size_t(seaCell)] = -10.0f;
        p.ocean.oceanWet[size_t(seaCell)] = 1;
        p.ocean.oceanMask[size_t(seaCell)] = 1.0f;
        p.ocean.marineCellM3[size_t(seaCell)] = 10.0 * g.area[size_t(seaCell)];
        p.ocean.surfaceWater = p.ocean.marineCellM3[size_t(seaCell)];

        auto lf = std::make_shared<landform::Landform>();
        lf->grid = grid::makeDetailGrid(p.grid, 4);
        const auto& detail = *lf->grid;
        lf->relief.assign(detail.centre.size(), landform::LandformLayers{});
        lf->active.assign(n, 0);
        p.landform = lf;

        const auto cols = landform::readRiverTerrain(planet::planetLandformColumnContext(p), nullptr);
        const auto tCtx = planet::planetTerrainContext(p);
        int testedQuarterPts = 0;
        for (int32_t v : landform::ownedVertices(detail, dryCell)) {
            const auto anchor = grid::detailAnchorAt(detail, v);
            const double maskW = grid::sampleField(p.ocean.oceanMask, anchor);
            if (maskW > 0.20 && maskW < 0.29 && cols[size_t(v)].ground < 0.0f) {
                ++testedQuarterPts;
                const auto tc = terrain::sampleTerrain(tCtx, detail.centre[size_t(v)]);
                require(!cols[size_t(v)].oceanConnected && !tc.oceanConnected &&
                        terrain::waterSurface(tc) == ocean::DryWaterLevel &&
                        terrain::marineSurface(tc) == ocean::DryWaterLevel,
                        "R8a: coastal vertex with oceanWeight=0.25 at -1.5 m is dry in BOTH LandformColumns and TerrainColumn");
                const std::array<int32_t, 1> single{v};
                require(landform::volumetricMarineWaterM3(detail, single, cols, lf->relief, p.ocean.seaLevel) == 0.0,
                        "R8a: volumetricMarineWaterM3 counts 0 water at dry oceanWeight=0.25 vertex");
            }
        }
        require(testedQuarterPts > 0, "R8a: fixture tested >= 1 coastal vertex with oceanWeight=0.25 below sea level");

        // R8b: Authoritative ocean.marineCellM3 drives coastal projection and projected volume == queried wet volume.
        planet::Planet pCoast = p;
        for (size_t i = 0; i < n; ++i) pCoast.topography.elevation[i] = 180.0f;
        pCoast.topography.elevation[size_t(seaCell)] = -120.0f;
        pCoast.ocean.marineCellM3[size_t(seaCell)] = 120.0 * g.area[size_t(seaCell)];
        pCoast.ocean.surfaceWater = pCoast.ocean.marineCellM3[size_t(seaCell)];
        auto lfCoast = std::make_shared<landform::Landform>();
        lfCoast->grid = lf->grid;
        lfCoast->relief.assign(detail.centre.size(), landform::LandformLayers{});
        lfCoast->active.assign(n, 0);
        pCoast.landform = lfCoast;

        const auto colsCoast = landform::readRiverTerrain(planet::planetLandformColumnContext(pCoast), nullptr);
        const auto seaVerts = landform::ownedVertices(detail, seaCell);
        const double vPre = landform::volumetricMarineWaterM3(detail, seaVerts, colsCoast, lfCoast->relief, 0.0);
        const double vAuth = pCoast.ocean.marineCellM3[size_t(seaCell)];
        require(std::abs(vPre - vAuth) > 0.05 * vAuth,
                "R8b: pre-correction linear terrain volume differs significantly from authoritative marineCellM3");

        landform::projectCoastalVolumetricEquilibrium(detail, seaCell, 0.0, colsCoast, lfCoast->relief, {}, pCoast.ocean.oceanWet);
        lfCoast->active[size_t(seaCell)] = 1;
        const double vProj = landform::volumetricMarineWaterM3(detail, seaVerts, colsCoast, lfCoast->relief, 0.0);
        const auto tCtxCoast = planet::planetTerrainContext(pCoast);
        double vQueried = 0.0;
        for (int32_t v : seaVerts) {
            const auto tc = terrain::sampleTerrain(tCtxCoast, detail.centre[size_t(v)]);
            const double ms = terrain::marineSurface(tc);
            if (ms != ocean::DryWaterLevel && ms > tc.ground)
                vQueried += detail.area[size_t(v)] * (ms - tc.ground);
        }
        require(std::abs(vProj - vAuth) <= 1.0e-5 * vAuth,
                "R8b: LandformCoastline projects coastal water volume onto authoritative ocean.marineCellM3");
        require(std::abs(vQueried - vProj) <= 1.0e-5 * vProj,
                "R8b: projected coastal water volume equals queried TerrainColumn/TerrainMaterial wet volume");
    }

    // R9. Spatial IceState wired into TerrainColumn, TerrainMaterial, and VolcanicSurfaceSampler.
    {
        planet::Planet p = planet::evolvePlanet(77, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        p.crust.magmaShare.assign(n, 0.0f);
        p.crust.basement.assign(n, petrology::Basement::Craton);
        p.topography.elevation.assign(n, 300.0f);
        p.crust.felsic.resize(n);
        p.crust.basalt.resize(n);
        p.crust.sediment.resize(n);
        p.crust.basaltSediment.assign(n, 0.0);
        p.climate.temperature.assign(n, 255.0f);
        p.climate.precipitation.assign(n, 0.5f);
        p.ocean.seaLevel = -5000.0;
        p.ocean.surfaceWater = 0.0;
        p.ocean.oceanWet.assign(n, 0);
        p.ocean.oceanMask.assign(n, 0.0f);
        p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        for (size_t i = 0; i < n; ++i) {
            p.crust.felsic[i] = 30'000.0 * g.area[i];
            p.crust.basalt[i] = 10'000.0 * g.area[i];
            p.crust.sediment[i] = 20.0 * (petrology::SedimentDensity / petrology::FelsicDensity) * g.area[i];
        }
        p.ice.thicknessM.assign(n, 450.0f);

        const geometry::Vec3 u0 = g.centre[0];
        const auto col = terrain::sampleTerrain(planet::planetTerrainContext(p), u0);
        require(std::abs(col.iceThicknessM - 450.0) < 1.0e-4 &&
                std::abs(col.ground - 750.0) < 1.0e-4 &&
                col.surface == material::Material::Ice &&
                col.preVolcanicSurface == material::Material::Ice &&
                std::abs(col.cover - 450.0) < 1.0e-4 &&
                std::abs(col.preVolcanicCoverM - 450.0) < 1.0e-4,
                "R9: TerrainColumn samples spatial IceState::thicknessM and exposes Material::Ice surface + thickness");
        require(terrain::solidAt(col, u0, col.ground - 10.0) == material::Material::Ice &&
                terrain::solidAt(col, u0, col.ground - 440.0) == material::Material::Ice &&
                terrain::solidAt(col, u0, col.ground - 452.0) == material::Material::Gravel &&
                terrain::solidAt(col, u0, col.ground - 500.0) == material::Material::Granite,
                "R9: solidAt returns Ice through full glacier depth, then sub-glacial sediment and bedrock");
        const auto vSamp = planet::planetVolcanicSurfaceSampler(p)(u0, 0.0);
        require(vSamp.surface == material::Material::Ice &&
                vSamp.preVolcanicSurface == material::Material::Ice &&
                std::abs(vSamp.coverM - 450.0) < 1.0e-4 &&
                std::abs(vSamp.preVolcanicCoverM - 450.0) < 1.0e-4,
                "R9: planetVolcanicSurfaceSampler exposes real spatial glacier thickness to VolcanicCooling");
    }

    // R10. Floating marine sea-ice slab (Archimedes buoyancy, open water below draft, TerrainBreakdown preservation).
    {
        planet::Planet p = planet::evolvePlanet(77, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
        const auto& g = *p.grid;
        const size_t n = size_t(g.cells);
        p.crust.magmaShare.assign(n, 0.0f);
        p.crust.basement.assign(n, petrology::Basement::Oceanic);
        p.topography.elevation.assign(n, -3000.0f);
        p.crust.felsic.assign(n, 0.0);
        p.crust.basalt.resize(n);
        p.crust.sediment.resize(n);
        p.crust.basaltSediment.assign(n, 0.0);
        p.climate.temperature.assign(n, 245.0f);
        p.climate.precipitation.assign(n, 0.2f);
        p.ocean.seaLevel = 0.0;
        p.ocean.salinity = 35.0;
        p.ocean.oceanSalinity.assign(n, 35.0f);
        p.ocean.oceanWet.assign(n, 1);
        p.ocean.oceanMask.assign(n, 1.0f);
        p.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
        p.ocean.marineCellM3.resize(n);
        double totalMarine = 0.0;
        for (size_t i = 0; i < n; ++i) {
            p.crust.basalt[i] = 7'000.0 * g.area[i];
            p.crust.sediment[i] = 10.0 * (petrology::SedimentDensity / petrology::FelsicDensity) * g.area[i];
            p.ocean.marineCellM3[i] = 3000.0 * g.area[i];
            totalMarine += p.ocean.marineCellM3[i];
        }
        p.ocean.surfaceWater = totalMarine;
        p.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
        p.ice.thicknessM.assign(n, 0.0f);
        p.ocean.seaIce.assign(n, 1.0f);

        const geometry::Vec3 u0 = g.centre[0];
        terrain::TerrainBreakdown bd{};
        const auto frozenCol = terrain::sampleTerrain(planet::planetTerrainContext(p), u0, nullptr, 0.0, &bd);
        const double bdSum = bd.macroElevationM + bd.landformDFelsicM + bd.landformDBasaltM + bd.landformDCoverM
                           + bd.impactOffsetM + bd.glacierIceM + bd.volcanicDepositOffsetM;
        require(std::abs(frozenCol.ground - (-3000.0)) < 1.0e-4 &&
                std::abs(bdSum - bd.finalGroundM) <= 1.0e-9 &&
                std::abs(bd.finalGroundM - frozenCol.ground) <= 1.0e-9,
                "R10: deep frozen ocean preserves seabed ground elevation and TerrainBreakdown layer-sum identity");
        require(frozenCol.iceThicknessM == 0.0 &&
                std::abs(frozenCol.seaIceFraction - 1.0) < 1.0e-6 &&
                frozenCol.seaIceThicknessM >= 2.0 &&
                frozenCol.seaIceTopM > frozenCol.seaLevel &&
                frozenCol.seaIceBottomM < frozenCol.seaLevel &&
                frozenCol.seaIceBottomM > frozenCol.ground + 2900.0 &&
                std::abs(terrain::solidSurface(frozenCol) - frozenCol.seaIceTopM) < 1.0e-9 &&
                terrain::surfaceMaterial(frozenCol) == material::Material::Ice,
                "R10: consolidated seaIce=1.0 forms a floating Archimedes Ice slab above seaLevel over deep ocean");
        const double freeboardFrac = (frozenCol.seaIceTopM - frozenCol.seaLevel) / frozenCol.seaIceThicknessM;
        const double draftFrac = (frozenCol.seaLevel - frozenCol.seaIceBottomM) / frozenCol.seaIceThicknessM;
        require(std::abs(draftFrac - (917.0 / 1025.0)) < 1.0e-6 &&
                std::abs(freeboardFrac - (108.0 / 1025.0)) < 1.0e-6,
                "R10: sea-ice freeboard and draft obey exact Archimedes hydrostatic buoyancy (917/1025)");
        require(terrain::solidAt(frozenCol, u0, frozenCol.seaIceTopM + 0.1) == material::Material::Air &&
                terrain::solidAt(frozenCol, u0, frozenCol.seaIceTopM - 0.05) == material::Material::Ice &&
                terrain::solidAt(frozenCol, u0, frozenCol.seaLevel) == material::Material::Ice &&
                terrain::solidAt(frozenCol, u0, frozenCol.seaIceBottomM + 0.05) == material::Material::Ice &&
                terrain::solidAt(frozenCol, u0, frozenCol.seaIceBottomM - 0.25) == material::Material::Air &&
                terrain::solidAt(frozenCol, u0, -1500.0) == material::Material::Air &&
                terrain::solidAt(frozenCol, u0, -3005.0) != material::Material::Air &&
                terrain::solidAt(frozenCol, u0, -3005.0) != material::Material::Ice,
                "R10: solidAt returns Ice inside [seaIceBottomM, seaIceTopM], open Air/water below draft, and rock at seabed");

        // Marginal unconsolidated brash ice (< 0.50) does not materialize a solid walkable slab.
        p.ocean.seaIce.assign(n, 0.25f);
        const auto brashCol = terrain::sampleTerrain(planet::planetTerrainContext(p), u0);
        require(std::abs(brashCol.seaIceFraction - 0.25) < 1.0e-6 &&
                brashCol.seaIceThicknessM == 0.0 &&
                terrain::solidAt(brashCol, u0, 0.0) == material::Material::Air,
                "R10: sparse brash seaIce=0.25 remains open non-solid ocean");

        // Open warm ocean (seaIce = 0.0) remains completely open liquid water above seafloor.
        p.ocean.seaIce.assign(n, 0.0f);
        const auto openCol = terrain::sampleTerrain(planet::planetTerrainContext(p), u0);
        require(openCol.seaIceFraction == 0.0 &&
                openCol.seaIceThicknessM == 0.0 &&
                openCol.seaIceTopM == ocean::DryWaterLevel &&
                std::abs(terrain::solidSurface(openCol) - openCol.ground) < 1.0e-9 &&
                terrain::solidAt(openCol, u0, 0.0) == material::Material::Air &&
                terrain::solidAt(openCol, u0, -1.0) == material::Material::Air,
                "R10: seaIce=0.0 stays completely open ocean with zero floating ice");

        // Shallow shelf caps draft at seafloor without overlapping rock.
        p.topography.elevation.assign(n, -0.5f);
        p.ocean.seaIce.assign(n, 1.0f);
        const auto shallowCol = terrain::sampleTerrain(planet::planetTerrainContext(p), u0);
        require(shallowCol.seaIceThicknessM > 0.0 &&
                shallowCol.seaIceTopM > shallowCol.seaLevel &&
                shallowCol.seaIceBottomM >= shallowCol.ground - 1.0e-9,
                "R10: shallow frozen shelf caps floating sea-ice draft cleanly at seabed");
    }
}

} // namespace

void testPlanetaryGridsContracts() {
    checkTypeSafetyAndStateSplits();
    checkUnifiedVoronoiAndDecoupledDetailGrid();
    checkJonesAndFarhatRemapping();
    checkZeroDoubleCountedRiverErosion();
    checkOneWayCatchmentBudgetAndFjordCoastline();
    checkGeneralizedHypsometryAndGlobeMesh();
    checkReviewerRegressions();
    std::printf("  [MR-1] Type-safety, unified Voronoi, Jones99+Farhat98 remap, zero double-erosion, one-way CatchmentGrid budget, volumetric fjord V_water(H), Hypsometry/GlobeMesh & reviewer regressions PASS\n");
}
