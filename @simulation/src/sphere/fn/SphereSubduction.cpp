// Contact motion, attached rock and water all use the same swept area.
// Transit and arc projection stay in that contact's owner (1089 lines).
#include "sphere/fn/SphereCrust.hpp"
#include "sphere/fn/SphereSubduction.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/CrustHydration.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/PlanetCarbon.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereColumnLoad.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereTectonics.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <span>
#include <stdexcept>
#include <utility>

namespace derivean::sim {

struct ArcGeometry {
    std::shared_ptr<const IcoGrid> grid;
    std::vector<std::array<TriangleSample, 2>> wedge;
};

namespace {

std::shared_ptr<const ArcGeometry> buildArcGeometry(std::shared_ptr<const IcoGrid> grid, Workers* workers) {
    auto geometry = std::make_shared<ArcGeometry>();
    geometry->grid = std::move(grid);
    const IcoGrid& mesh = *geometry->grid;
    geometry->wedge.resize(mesh.edges.size());

    // Syracuse & Abers (2006), Fig. 8b, credits/planet.md. Use the midpoint
    // of the measured interquartile interval for the trench-to-arc distance.
    constexpr double angle = SlabArcOffsetM / PlanetRadius;
    const double across = exact::sin(angle), along = exact::cos(angle);
    const auto build = [&](int begin, int end) {
        for (int e = begin; e < end; ++e) {
            const auto& edge = mesh.edges[e];
            const Vec3 trench = normalized(mesh.centre[edge.left] + mesh.centre[edge.right]) * along;
            for (int side = 0; side < 2; ++side) {
                const Vec3 toward = edge.normal * (side == 0 ? 1.0 : -1.0);
                const int32_t overriding = side == 0 ? edge.right : edge.left;
                auto wedge = locateTriangle(mesh, trench + toward * across, overriding);
                double weight = 0.0;
                for (size_t k = 0; k < wedge.v.size(); ++k) {
                    if (dot(mesh.centre[wedge.v[k]], toward) <= 0.0) wedge.w[k] = 0.0;
                    weight += wedge.w[k];
                }
                if (weight > 0.0) {
                    for (double& share : wedge.w) share /= weight;
                } else {
                    wedge = {{overriding, overriding, overriding}, {1.0, 0.0, 0.0}};
                }
                geometry->wedge[e][side] = wedge;
            }
        }
    };
    const int edges = int(mesh.edges.size());
    if (workers && edges >= 4096) workers->parallelFor(edges, build, 2048);
    else build(0, edges);
    return geometry;
}

void supplyWedge(std::span<ArcSupply> arc, const TriangleSample& wedge, ArcSupply released) {
    const size_t largest = size_t(std::max_element(wedge.w.begin(), wedge.w.end()) - wedge.w.begin());
    ArcSupply remainder = released;
    for (size_t k = 0; k < wedge.v.size(); ++k) {
        if (k == largest || wedge.w[k] <= 0.0) continue;
        const double basalt = released.basalt * wedge.w[k];
        const double water = released.water * wedge.w[k];
        arc[wedge.v[k]].basalt += basalt;
        arc[wedge.v[k]].water += water;
        remainder.basalt -= basalt;
        remainder.water -= water;
    }
    arc[wedge.v[largest]].basalt += remainder.basalt;
    arc[wedge.v[largest]].water += remainder.water;
}

SlabWater withdrawSlabHydration(CrustAlteration& crust, double area, double basalt, double attached, double swept) {
    if (attached <= 0.0 || swept <= 0.0) return {};
    const double upper = std::min(basalt, area * CrustHydrationDepthM);
    const double lower = basalt - upper;
    const double shallowShare = std::min(1.0, attached / upper);
    const double buriedShare = lower > 0.0 ? std::max(0.0, (attached - upper) / lower) : shallowShare;
    const SlabWater withdrawn{(swept * shallowShare) * crust.shallowWater, (swept * buriedShare) * crust.buriedWater};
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

double forcedSlideM(const IcoEdge& edge, double compression, double donorLid,
                    double damage, double massExcess, double attachedExcess, double wantedM) {
    // Intact lithosphere resists bending (~20 MPa effective fiber/shear stress across
    // the ~25% elastic core, ~0.15-0.30 TN/m; Conrad & Hager 1999; Gurnis et al. 2004),
    // while damaged plate boundaries weaken strongly (97%) so mature trenches stay open
    // while intact plate interiors remain locked.
    constexpr double contactStressPa = 20e6;
    const double elasticLid = 0.25 * donorLid;
    const double hinge = contactStressPa * elasticLid * (1.0 - 0.97 * damage);
    const double slope = slabPathBurialM(1.0);
    // In an isotropic viscoplastic membrane, scalar fault damage weakens both shear and
    // normal traction on the fault cell, whereas rock-on-rock normal compression across a
    // closed converging thrust transmits the flanking plate-interior pushing load even on
    // a low-friction gouge interface (Gurnis et al. 2004; Gao & Wang 2014). Recover up to
    // 5x of the isotropic damage attenuation on active compression (exact 1x at damage = 0).
    const double normalPush = compression / std::max(0.20, 1.0 - 0.985 * std::clamp(damage, 0.0, 1.0));
    // Exact down-dip gravitational force balance at the trench hinge (Conrad & Hager 1999;
    // Schellart 2004): a buoyant shallow attachment (attachedExcess < 0) resists sinking,
    // while a dense eclogitized slab (attachedExcess > 0) pulls itself through the bending
    // hinge even across a decoupled megathrust (triCompliance << 1) with low interface compression.
    const double attachedDrive = Gravity * slope * attachedExcess / edge.length;
    const double spare = normalPush + attachedDrive - hinge;
    if (spare <= 0.0) return 0.0;
    // At most the extra closure that can pay for the untransformed intake.
    // Using its original buoyancy here also bounds a step that crosses a phase.
    const double addedResistancePerM = Gravity * slope * std::max(0.0, -massExcess);
    return addedResistancePerM > 0.0 ? std::min(wantedM, spare / addedResistancePerM) : wantedM;
}

double retractingSlideM(const IcoEdge& edge, double compression, double damage, double deepExcessKg,
                        const SlabPath& path, double dtYears) {
    if (path.pending.empty() || !(dtYears > 0.0)) return 0.0;
    // A buoyant shallow slab rises back up the dipping interface at finite Stokes
    // speed when net buoyancy exceeds trench normal compression plus any connected deep
    // pull (Gurnis et al. 2004; Stern 2002, credits/planet.md).
    const double slope = slabPathBurialM(1.0);
    const double buoyLoad = Gravity * slope * std::max(0.0, -path.signedAttachedKg) / edge.length;
    const double normalPush = std::max(0.0, compression)
        / std::max(0.20, 1.0 - 0.985 * std::clamp(damage, 0.0, 1.0));
    const double opposing = normalPush
        + Gravity * slope * std::max(0.0, deepExcessKg) / edge.length;
    if (buoyLoad <= opposing) return 0.0;
    const double extent = path.pending.front().farM;
    if (!(extent > 0.0)) return 0.0;
    return std::min(extent, dtYears * JulianYear * (buoyLoad - opposing) / (BasalDrag * extent));
}

} // namespace

Vec3 slabPullForceAt(const SpherePlanet& planet, std::size_t cell, std::span<const uint8_t> openedCells) {
    const auto& mass = planet.tectonics.slabPullMass;
    const auto& paths = planet.tectonics.underthrust;
    if ((mass.empty() && paths.empty()) || lithosphereDepthAt(planet, cell) <= 0.0 ||
        (!openedCells.empty() && openedCells[cell])) return {};
    const auto& grid = *planet.grid;
    const Vec3 up = grid.centre[cell];
    std::array<double, 6> attached{};
    if (!mass.empty()) attached = mass[cell];
    auto next = std::ranges::lower_bound(paths, int32_t(cell), {}, &SlabPathContact::donor);
    for (; next != paths.end() && next->donor == int32_t(cell); ++next) {
        const auto& edge = grid.edges[next->edge];
        const int other = edge.left == int32_t(cell) ? edge.right : edge.left;
        if (lithosphereDepthAt(planet, size_t(other)) <= 0.0 || (!openedCells.empty() && openedCells[other])) continue;
        for (int k = 0; k < grid.degree[cell]; ++k)
            if (grid.cellEdges[cell][k] == next->edge) attached[k] += next->path.signedAttachedKg;
    }
    Vec3 pull{};
    // The stress guide transmits a net horizontal fraction of the weight
    // along the descending contact (Schellart 2004, credits/planet.md).
    constexpr double forcePerMass = 0.14 * Gravity;
    for (int k = 0; k < grid.degree[cell]; ++k) {
        if (attached[k] <= 0.0) continue;
        const Vec3 across = grid.centre[grid.neighbors[cell][k]];
        const Vec3 toward = normalized(across - up * dot(up, across));
        pull = pull + toward * (attached[k] * forcePerMass);
    }
    return pull;
}

struct SubductionColumn {
    double lidM{};
    SphereColumnLoad load{};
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
    std::vector<SubductionArcEvent> arcEvents;
    std::vector<SubductionPullInit> pullInits;
    std::vector<int32_t> overridingHits;

    void reset() {
        sinkingFelsic = recycledBasalt = sinkingWater = 0.0;
        remainingWater = returnedWater = retainedWater = 0.0;
        remainingLid = surfaceArea = sunkMaficHost = shallowCarbon = 0.0;
        staged.clear();
        fluxDeducts.clear();
        accreted.clear();
        arcEvents.clear();
        pullInits.clear();
        overridingHits.clear();
    }
};

struct SphereSubductionScratch {
    std::vector<SubductionColumn> columns;
    std::vector<int> pathSlot;
    std::vector<uint8_t> activeDonor;
    std::vector<uint8_t> overridingCell;
    std::vector<double> donorStrength;
    std::vector<double> overridingStrength;
    std::vector<double> shadowStrength;
    std::vector<Vec3> donorDir;
    std::vector<uint8_t> shadowed;
    std::vector<uint8_t> establishedMask;
    std::vector<Vec3> shadowDir;
    std::vector<int32_t> shadowFrontier;
    std::vector<int32_t> nextFrontier;
    std::vector<double> frontierStrength;
    std::vector<uint8_t> waveAdded;
    std::vector<SubductionBlockOut> blockOuts;
    std::vector<SubductionStagedJob> allStaged;
    std::vector<SlabPathReturn> returns;
    std::vector<SlabPathAdvance> deliveries;
};

void SphereSubductionScratchDeleter::operator()(SphereSubductionScratch* s) const noexcept {
    delete s;
}

SphereSubductionScratchPtr makeSphereSubductionScratch() {
    return SphereSubductionScratchPtr(new SphereSubductionScratch());
}

void subductSphereCrustInto(SpherePlanet& planet, double dtYears, std::vector<ArcSupply>& arcSupply,
                            Workers* workers,
                            std::span<const double> compression, std::span<const uint8_t> openedCells,
                            std::span<double> edgeFlux, std::span<const double> localizedClosing,
                            std::vector<double>* edgeSlipAccumM,
                            SphereSubductionScratch* externalScratch,
                            std::span<const SphereColumnLoad> cachedColumnLoads) {
    const IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    if ((!compression.empty() && compression.size() != grid.edges.size()) ||
        (!openedCells.empty() && openedCells.size() != size_t(n)) ||
        (!edgeFlux.empty() && edgeFlux.size() != grid.edges.size()) ||
        (!localizedClosing.empty() && localizedClosing.size() != grid.edges.size()))
        throw std::invalid_argument("subduction fields do not match the grid");
    arcSupply.assign(size_t(n), ArcSupply{});
    if (dtYears <= 0.0) return;
    SphereSubductionScratch localScratch;
    SphereSubductionScratch& sc = externalScratch ? *externalScratch : localScratch;
    using Column = SubductionColumn;
    auto& columns = sc.columns;
    columns.resize(size_t(n));
    const bool hasLid = !planet.solidLid.empty();
    auto& slabWater = planet.tectonics.slabWater;
    auto& slabPullMass = planet.tectonics.slabPullMass;
    auto& arcGeometry = planet.tectonics.arcGeometry;
    auto& paths = planet.tectonics.underthrust;
    if (!planet.alteredCrust.empty() && slabWater.empty()) slabWater.resize(n);
    // van Keken et al. (2011) & Parai & Mukhopadhyay (2012), credits/planet.md.
    // Forearc and sub-arc dehydration returns ~96% of shallow upper-crust water
    // and ~92% of deeper gabbro/serpentinite water to the wedge and surface,
    // keeping long-term net mantle regassing within ~0.1 ocean masses over 4.6 Gyr.
    constexpr double shallowReturn = 0.96;
    constexpr double buriedReturn = 0.92;

    const bool hasCachedLoads = cachedColumnLoads.size() == size_t(n);
    const auto prepareColumns = [&](int first, int last) {
        for (int i = first; i < last; ++i) {
            const double lid = lithosphereDepthAt(planet, size_t(i));
            if (lid > 0.0) columns[size_t(i)] = {lid, hasCachedLoads ? cachedColumnLoads[size_t(i)] : sphereColumnLoadAt(planet, size_t(i))};
            else columns[size_t(i)] = {lid, {}};
        }
    };
    if (workers && n >= 4096) workers->parallelFor(n, prepareColumns, 2048);
    else prepareColumns(0, n);
    const double drained = -exact::expm1(-dtYears / (24.0 * Myr));
    double sinkingFelsic = 0.0, recycledBasalt = 0.0, sinkingWater = 0.0;
    double remainingWater = 0.0, returnedWater = 0.0, retainedWater = 0.0, reattachedWater = 0.0;
    double remainingLid = 0.0, surfaceArea = 0.0;
    double maficHost = 0.0, sunkMaficHost = 0.0;
    if (planet.carbon.carbonateMol > 0.0)
        for (int i = 0; i < n; ++i) maficHost += planet.basalt[i] + planet.basaltSediment[i];
    const double carbonatePerMafic = maficHost > 0.0 ? planet.carbon.carbonateMol / maficHost : 0.0;
    double shallowCarbon = 0.0, arrivingCarbon = 0.0, detachedCarbon = 0.0, reattachedCarbon = 0.0;
    auto& pathSlot = sc.pathSlot;
    pathSlot.assign(!compression.empty() || !paths.empty() ? grid.edges.size() : 0, -1);
    // Build deterministic read-only trench role & directional back-trench shadow maps
    // strictly from actively pulling slabs (> 1e10 kg/m, ~0.05% of active slab pull;
    // Turcotte & Schubert 2014 §6.22), preventing expired exponential tails from
    // acting as eternal fossil trenches (Stern 2002).
    constexpr double ActivePullKgPerM = 1.0e10;
    constexpr double PrunePullKgPerM = 1.0e9;
    auto& activeDonor = sc.activeDonor;
    auto& overridingCell = sc.overridingCell;
    auto& donorDir = sc.donorDir;
    auto& shadowed = sc.shadowed;
    auto& establishedMask = sc.establishedMask;
    activeDonor.assign(size_t(n), 0);
    overridingCell.assign(size_t(n), 0);
    donorDir.assign(size_t(n), Vec3{});
    shadowed.assign(size_t(n), 0);
    establishedMask.assign(size_t(n), 0);

    constexpr int SubBlockSize = 2048;
    const int blockCount = (n + SubBlockSize - 1) / SubBlockSize;
    auto& blockOuts = sc.blockOuts;
    if (blockOuts.size() != size_t(blockCount)) blockOuts.resize(size_t(blockCount));
    for (auto& out : blockOuts) out.reset();

    // Snapshot pre-step established-trench bitmask and active deep slab-pull donors in parallel.
    const bool hasCompressionInit = !compression.empty();
    const bool hasSlabPullInit = !slabPullMass.empty();
    const auto buildTrenchState = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            auto& hits = blockOuts[size_t(b)].overridingHits;
            const int first = b * SubBlockSize;
            const int last = std::min(first + SubBlockSize, n);
            for (int i = first; i < last; ++i) {
                const uint8_t deg = grid.degree[size_t(i)];
                const double areaMinBasalt = 100.0 * grid.area[size_t(i)];
                uint8_t mask = 0;
                Vec3 dirSum{};
                uint8_t donor = 0;
                for (uint8_t k = 0; k < deg; ++k) {
                    const double edgeLen = grid.edges[size_t(grid.cellEdges[size_t(i)][k])].length;
                    const bool pullActive = hasSlabPullInit && slabPullMass[size_t(i)][k] > ActivePullKgPerM * edgeLen;
                    const bool est = hasCompressionInit
                        ? (planet.tectonics.slabBasalt[size_t(i)][k] > areaMinBasalt && pullActive)
                        : (planet.tectonics.slabBasalt[size_t(i)][k] > 0.0);
                    if (est) mask |= uint8_t(1u << k);
                    if (pullActive) {
                        const int over = grid.neighbors[size_t(i)][k];
                        donor = 1;
                        dirSum = dirSum + (grid.centre[size_t(over)] - grid.centre[size_t(i)]);
                        hits.push_back(over);
                    }
                }
                establishedMask[size_t(i)] = mask;
                if (donor) {
                    activeDonor[size_t(i)] = 1;
                    donorDir[size_t(i)] = dirSum;
                }
            }
        }
    };
    if (workers && n >= 4096 && blockCount > 1) workers->parallelFor(blockCount, buildTrenchState);
    else buildTrenchState(0, blockCount);
    constexpr double PullingShadowStrengthM = 1.0e9;
    constexpr double DeepShadowFarM = 80'000.0;
    constexpr double ShallowSliverFarM = 40'000.0;
    auto& donorStrength = sc.donorStrength;
    auto& overridingStrength = sc.overridingStrength;
    auto& shadowStrength = sc.shadowStrength;
    donorStrength.assign(size_t(n), 0.0);
    overridingStrength.assign(size_t(n), 0.0);
    shadowStrength.assign(size_t(n), 0.0);
    for (int i = 0; i < n; ++i)
        if (activeDonor[size_t(i)]) donorStrength[size_t(i)] = PullingShadowStrengthM;
    for (const auto& out : blockOuts)
        for (int32_t over : out.overridingHits) {
            overridingCell[size_t(over)] = 1;
            overridingStrength[size_t(over)] = PullingShadowStrengthM;
        }
    // Flexural outer-rise shadowing (Watts 2001; Gurnis et al. 2004):
    // pulling trenches and deeply nucleated trenches (>= 80 km down-dip) claim the
    // ~220 km bending wavelength and suppress shallower parallel ocean-ocean cracks
    // (< 40 km) without blocking active initiation on flanking cells.
    for (size_t slot = 0; slot < paths.size(); ++slot) {
        const auto& e = grid.edges[size_t(paths[slot].edge)];
        const bool pulling = paths[slot].path.signedAttachedKg > ActivePullKgPerM * e.length;
        const double farM = paths[slot].path.pending.empty() ? 0.0 : paths[slot].path.pending.front().farM;
        const double strength = pulling ? PullingShadowStrengthM : (farM >= DeepShadowFarM ? farM : 0.0);
        if (strength <= 0.0) continue;
        const int donor = paths[slot].donor;
        const int over = e.left == donor ? e.right : e.left;
        activeDonor[size_t(donor)] = 1;
        overridingCell[size_t(over)] = 1;
        donorStrength[size_t(donor)] = std::max(donorStrength[size_t(donor)], strength);
        overridingStrength[size_t(over)] = std::max(overridingStrength[size_t(over)], strength);
        donorDir[size_t(donor)] = donorDir[size_t(donor)] + (grid.centre[size_t(over)] - grid.centre[size_t(donor)]);
    }
    // Extend back-trench flexural outer-rise shadow across a physical ~220 km
    // bending wavelength (Watts 2001; Turcotte & Schubert 2014): 1 hop on L0-L5
    // (>=223 km spacing), 2 hops on L6 (~112 km spacing) to prevent parallel
    // ocean-ocean trench rows behind an active pulling or deeper nucleating slab.
    const int shadowHops = std::max(1, int(std::lround(220'000.0 / std::max(1.0, grid.meanSpacing))));
    auto& shadowDir = sc.shadowDir;
    auto& shadowFrontier = sc.shadowFrontier;
    auto& nextFrontier = sc.nextFrontier;
    auto& waveAdded = sc.waveAdded;
    shadowDir.assign(size_t(n), Vec3{});
    shadowFrontier.clear();
    for (int i = 0; i < n; ++i) {
        if (!activeDonor[size_t(i)]) continue;
        const double dLen = length(donorDir[size_t(i)]);
        if (dLen <= 0.0) continue;
        const Vec3 dir = donorDir[size_t(i)] * (1.0 / dLen);
        const double srcStrength = donorStrength[size_t(i)];
        for (uint8_t k = 0; k < grid.degree[size_t(i)]; ++k) {
            const int nb = grid.neighbors[size_t(i)][k];
            const Vec3 step = grid.centre[size_t(nb)] - grid.centre[size_t(i)];
            const double sLen = length(step);
            if (sLen <= 0.0) continue;
            const double align = dot(step, dir) / sLen;
            if (align < -0.35) {
                if (!shadowed[size_t(nb)]) {
                    shadowed[size_t(nb)] = 1;
                    shadowFrontier.push_back(nb);
                }
                shadowStrength[size_t(nb)] = std::max(shadowStrength[size_t(nb)], srcStrength);
                shadowDir[size_t(nb)] = shadowDir[size_t(nb)] + dir;
            }
        }
    }
    for (int hop = 1; hop < shadowHops && !shadowFrontier.empty(); ++hop) {
        nextFrontier.clear();
        waveAdded.assign(size_t(n), 0);
        sc.frontierStrength.resize(shadowFrontier.size());
        for (size_t fi = 0; fi < shadowFrontier.size(); ++fi)
            sc.frontierStrength[fi] = shadowStrength[size_t(shadowFrontier[fi])];
        for (size_t fi = 0; fi < shadowFrontier.size(); ++fi) {
            const int32_t i = shadowFrontier[fi];
            const double dLen = length(shadowDir[size_t(i)]);
            if (dLen <= 0.0) continue;
            const Vec3 dir = shadowDir[size_t(i)] * (1.0 / dLen);
            const double srcStrength = sc.frontierStrength[fi];
            for (uint8_t k = 0; k < grid.degree[size_t(i)]; ++k) {
                const int nb = grid.neighbors[size_t(i)][k];
                const Vec3 step = grid.centre[size_t(nb)] - grid.centre[size_t(i)];
                const double sLen = length(step);
                if (sLen <= 0.0 || dot(step, dir) / sLen >= -0.35) continue;
                if (shadowed[size_t(nb)] && !waveAdded[size_t(nb)]) {
                    shadowStrength[size_t(nb)] = std::max(shadowStrength[size_t(nb)], srcStrength);
                    continue;
                }
                if (!shadowed[size_t(nb)]) {
                    shadowed[size_t(nb)] = 1;
                    waveAdded[size_t(nb)] = 1;
                    nextFrontier.push_back(nb);
                }
                shadowStrength[size_t(nb)] = std::max(shadowStrength[size_t(nb)], srcStrength);
                shadowDir[size_t(nb)] = shadowDir[size_t(nb)] + dir;
            }
        }
        shadowFrontier.swap(nextFrontier);
    }

    for (size_t slot = 0; slot < paths.size(); ++slot) {
        auto& contact = paths[slot];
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
        retainedWater += rock.shallowWater + rock.buriedWater;
        detachedCarbon += rock.carbonateMol;
        contact.path.pending.clear();
    }

    const bool hasSlabPull = !slabPullMass.empty();
    const bool hasSlabWater = !slabWater.empty();
    const bool hasAltered = !planet.alteredCrust.empty();
    const bool hasCompression = !compression.empty();
    const bool hasEdgeFlux = !edgeFlux.empty();
    // Minimum physical opening slip (0.5 mm/yr * dt, capped at 500 m) prevents sub-millimeter
    // numerical noise from spawning permanent shallow underthrust slots.
    const double minOpenSlideM = std::min(500.0, 5.0e-4 * dtYears);

    const auto phase1 = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            auto& out = blockOuts[size_t(b)];
            const int first = b * SubBlockSize;
            const int last = std::min(first + SubBlockSize, n);
            for (int i = first; i < last; ++i) {
                std::array<double, 6> swept{};
                std::array<bool, 6> staged{};
                double closingArea = 0.0;
                const Column& column = columns[size_t(i)];
                const auto& rock = column.load.sinking;
                const double solid = 1.0 - planet.magmaShare[size_t(i)];
                const double buoyancy = std::clamp(solid * rock.excessKgM2 / 1.0e6, 0.0, 1.0);
                // Coherent oceanic slabs sustain deep subduction once thermal thickness
                // exceeds ~22 km (van Hunen & van den Berg 2008; Sizova et al. 2010).
                const bool coherentSlab = !rock.continental && column.lidM >= 22'000.0;
                const double deepBuoyancy = coherentSlab ? std::clamp(solid * rock.eclogiteExcessKgM2 / 1.0e6, 0.0, 1.0) : 0.0;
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
                        const auto& edge = grid.edges[size_t(edgeIndex)];
                        const int other = grid.neighbors[size_t(i)][k];
                        if (columns[size_t(other)].lidM <= 0.0 || (!openedCells.empty() && openedCells[size_t(other)])) continue;
                        const bool established = (establishedMask[size_t(i)] & uint8_t(1u << k)) != 0;
                        const int slot = pathSlot.empty() ? -1 : pathSlot[size_t(edgeIndex)];
                        bool canOpenNewSlot = false;
                        if (slot >= 0) {
                            if (paths[size_t(slot)].donor != i) continue;
                            staged[k] = true;
                            const auto& existing = paths[size_t(slot)].path;
                            const bool isPulling = existing.signedAttachedKg > ActivePullKgPerM * edge.length;
                            // Close continental-subduction leak (W3-C2): once buoyant continental
                            // crust arrives at an existing trench slot, stop feeding new rock
                            // into the slab so the stalled slab delivers or rebounds cleanly.
                            if (rock.continental) continue;
                            // Stop feeding shallow non-pulling slivers (< 40 km) superseded by a
                            // deeply nucleated (>= 80 km) or actively pulling trench within the
                            // ~220 km flexural wavelength so they unbend cleanly back into their donor plate.
                            const double ownFarM = existing.pending.empty() ? 0.0 : existing.pending.front().farM;
                            if (!established && !isPulling && ownFarM < ShallowSliverFarM
                                && (overridingStrength[size_t(i)] > 0.0
                                    || (!columns[size_t(other)].load.sinking.continental
                                        && shadowStrength[size_t(i)] > 0.0
                                        && overridingStrength[size_t(other)] <= 0.0))) {
                                continue;
                            }
                        } else {
                            if (hasCompression && rock.continental) continue;
                            if (!established) {
                                if (rock.continental) continue;
                                // Preserve one-sided trench polarity and block parallel back-trench
                                // ocean-ocean checkerboard rows behind an active pulling slab.
                                if (overridingCell[size_t(i)]) continue;
                                if (!columns[size_t(other)].load.sinking.continental) {
                                    if (rock.wholeColumnExcessKgM2 <= columns[size_t(other)].load.sinking.wholeColumnExcessKgM2) continue;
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
                            const bool otherCont = columns[size_t(other)].load.sinking.continental;
                            const double otherEx = columns[size_t(other)].load.sinking.wholeColumnExcessKgM2;
                            canOpenNewSlot = (established != otherEst) ? established
                                : (rock.continental != otherCont) ? !rock.continental
                                : (rock.wholeColumnExcessKgM2 != otherEx) ? (rock.wholeColumnExcessKgM2 > otherEx)
                                : (i < other);
                        }
                        const double closing = dot(planet.velocity[size_t(edge.left)] - planet.velocity[size_t(edge.right)], edge.normal);
                        if (closing <= 0.0) continue;
                        const bool hasLocalized = !localizedClosing.empty();
                        const double localClosing = hasLocalized ? localizedClosing[size_t(edgeIndex)] : closing;
                        const bool localizedFault = !hasLocalized || localClosing > 0.0;
                        const double deepPull = hasSlabPull ? slabPullMass[size_t(i)][k] : 0.0;
                        if (!hasCompression && !staged[k] && established && buoyancy > 0.0) {
                            swept[k] = closing * edge.length * buoyancy;
                        } else if (hasCompression && (staged[k] || (column.load.sinkingLidM > 0.0 && (deepBuoyancy > 0.0 || rock.excessKgM2 > columns[size_t(other)].load.sinking.excessKgM2)))) {
                            const double damage = std::max(planet.tectonics.damage[size_t(i)], planet.tectonics.damage[size_t(other)]);
                            const double attached = deepPull + (slot >= 0 ? paths[size_t(slot)].path.signedAttachedKg : 0.0);
                            double slide = 0.0;
                            // Unified physical slab transit (W3-C2): all subducting lithosphere
                            // overcomes the actual bending/buoyancy barrier in forcedSlideM using
                            // the sinking package's true excessKgM2 (felsic cover is scraped off
                            // onto the overriding plate at lines 549-551, while rock.continental
                            // blocks buoyant continents >14 km felsic or mature cratons) and true
                            // attached buoyancy, transiting SlabPath without bypasses.
                            if ((staged[k] || canOpenNewSlot) &&
                                (staged[k] || established || (localizedFault && (coherentSlab || rock.wholeColumnExcessKgM2 > columns[size_t(other)].load.sinking.wholeColumnExcessKgM2)))) {
                                slide = forcedSlideM(edge, compression[size_t(edgeIndex)], column.lidM, damage,
                                                     rock.excessKgM2, attached,
                                                     closing * dtYears * solid);
                                if (!staged[k] && slide < minOpenSlideM) slide = 0.0;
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
                        }
                        if (swept[k] > 0.0 && hasEdgeFlux) {
                            const int edgeIndex = grid.cellEdges[size_t(i)][k];
                            out.fluxDeducts.push_back({edgeIndex, swept[k]});
                        }
                        closingArea += swept[k];
                    }
                }

                const double area = grid.area[size_t(i)];
                const double sinking = closingArea > 0.0 ? -approx::expm1(-dtYears * closingArea / area) : 0.0;
                const double activeExcess = !hasCompression ? std::max(0.0, rock.excessKgM2)
                    : std::max(0.0, std::max(rock.excessKgM2, rock.eclogiteExcessKgM2));
                const double enteredMass = sinking * area * activeExcess;
                if (hasLid) {
                    planet.solidLid[size_t(i)] = float(column.lidM - column.load.sinkingLidM * sinking);
                    out.remainingLid += area * planet.solidLid[size_t(i)];
                    out.surfaceArea += area;
                }
                const double fullBasaltM = planet.basalt[size_t(i)] / area;
                const double attachedBasalt = planet.basalt[size_t(i)] * rock.basaltShare;
                const double basalt = attachedBasalt * sinking;
                const double sedimentShare = sinking * rock.sedimentShare;
                const double basaltSediment = planet.basaltSediment[size_t(i)] * sedimentShare;
                // In coupled trenches, ~80% of continental felsic sediment is scraped off
                // into the overriding accretionary prism rather than subducted into the mantle
                // (Clift & Vannucchi 2004; Scholl & von Huene 2007).
                const double totalFelsicSediment = planet.sediment[size_t(i)] * sedimentShare;
                const double scrapedFelsicSediment = (hasEdgeFlux && closingArea > 0.0) ? 0.80 * totalFelsicSediment : 0.0;
                const double felsicSediment = totalFelsicSediment - scrapedFelsicSediment;
                const double scrapedFelsic = (hasEdgeFlux && closingArea > 0.0)
                    ? planet.felsic[size_t(i)] * sinking + scrapedFelsicSediment : 0.0;
                planet.felsic[size_t(i)] -= (hasEdgeFlux && closingArea > 0.0) ? planet.felsic[size_t(i)] * sinking : 0.0;
                double residue = 0.0;
                SlabWater withdrawn;
                if (hasAltered && sinking > 0.0) {
                    auto& altered = planet.alteredCrust[size_t(i)];
                    residue = altered.residue * (sinking * rock.residueShare);
                    altered.residue -= residue;
                    withdrawn = withdrawSlabHydration(altered, area, planet.basalt[size_t(i)], attachedBasalt, sinking);
                    out.sinkingWater += withdrawn.shallow + withdrawn.buried;
                }
                planet.basalt[size_t(i)] -= basalt;
                planet.basaltSediment[size_t(i)] -= basaltSediment;
                planet.sediment[size_t(i)] -= totalFelsicSediment;

                for (uint8_t k = 0; k < deg; ++k) {
                    double& slab = planet.tectonics.slabBasalt[size_t(i)][k];
                    const double recycled = slab * drained;
                    out.recycledBasalt += recycled;
                    const double share = closingArea > 0.0 ? swept[k] / closingArea : 0.0;
                    if (scrapedFelsic > 0.0 && share > 0.0)
                        out.accreted.emplace_back(grid.neighbors[size_t(i)][k], scrapedFelsic * share);
                    if (staged[k]) {
                        const int edgeIndex = grid.cellEdges[size_t(i)][k];
                        const double localMantleK = planet.state.mantlePotentialKelvin + planet.mantleTemp[size_t(i)];
                        const double compVal = hasCompression ? compression[size_t(edgeIndex)] : 0.0;
                        const double deepPullVal = hasSlabPull ? slabPullMass[size_t(i)][k] : 0.0;
                        if (share > 0.0) {
                            const double localSurface = planet.surfaceKelvin + planet.state.surfaceThermalResponse * planet.mantleTemp[size_t(i)];
                            const double basaltTop = column.load.basaltBaseM - fullBasaltM;
                            const double solidBasaltM = attachedBasalt / area;
                            const double topPressure = sphereSurfaceOverburden(planet, size_t(i)) + Gravity *
                                std::max(0.0, column.load.basaltBaseLoadKgM2 - BasaltDensity * fullBasaltM);
                            const double middle = column.lidM > 0.0 ? (basaltTop + 0.5 * solidBasaltM) / column.lidM : 0.0;
                            const double lidBaseK = std::min(PrimordialSolidusK, std::max(localSurface, localMantleK));
                            const double basaltKelvin = std::lerp(localSurface, lidBaseK, std::clamp(middle, 0.0, 1.0));
                            const double depth = sinking * area * share / grid.edges[size_t(edgeIndex)].length;
                            const double carbonate = (basalt + basaltSediment) * share * carbonatePerMafic;
                            out.shallowCarbon += carbonate;
                            out.staged.push_back({
                                i, k, edgeIndex, pathSlot[size_t(edgeIndex)], depth,
                                localMantleK, recycled, compVal, deepPullVal,
                                {{basalt * share, basaltSediment * share, felsicSediment * share, residue * share,
                                  withdrawn.shallow * share, withdrawn.buried * share, carbonate},
                                 topPressure, topPressure + Gravity * BasaltDensity * solidBasaltM, basaltKelvin,
                                 sinking * area * share * rock.thermalExcessKgM2, column.load.sinkingLidM}
                            });
                        } else {
                            out.staged.push_back({
                                i, k, edgeIndex, pathSlot[size_t(edgeIndex)], 0.0,
                                localMantleK, recycled, compVal, deepPullVal, {}
                            });
                        }
                    } else {
                        const SlabPathMaterial material{basalt * share, basaltSediment * share, felsicSediment * share,
                                                        residue * share, withdrawn.shallow * share, withdrawn.buried * share};
                        const double deliveredExcessKg = enteredMass * share;
                        out.sunkMaficHost += (basalt + basaltSediment) * share;
                        slab += material.basalt + material.basaltSediment + material.residue - recycled;
                        out.sinkingFelsic += material.felsicSediment;
                        if (hasSlabPull) {
                            double& mass = slabPullMass[size_t(i)][k];
                            mass = column.lidM > 0.0 ? mass * (1.0 - drained) + deliveredExcessKg : 0.0;
                            const double edgeLen = grid.edges[size_t(grid.cellEdges[size_t(i)][k])].length;
                            if (deliveredExcessKg <= 0.0 && mass < PrunePullKgPerM * edgeLen) mass = 0.0;
                        } else if (deliveredExcessKg != 0.0 && column.lidM > 0.0) {
                            out.pullInits.push_back({i, k, deliveredExcessKg});
                        }
                        double released = 0.0;
                        if (hasSlabWater) {
                            auto& water = slabWater[size_t(i)][k];
                            const double shallow = water.shallow * drained;
                            const double buried = water.buried * drained;
                            water.shallow += material.shallowWater - shallow;
                            water.buried += material.buriedWater - buried;
                            out.remainingWater += water.shallow + water.buried;
                            released = shallow * shallowReturn + buried * buriedReturn;
                            out.returnedWater += released;
                            out.retainedWater += (shallow + buried) - released;
                        }
                        if (recycled > 0.0 || released > 0.0) {
                            const int32_t edge = grid.cellEdges[size_t(i)][k];
                            const int side = grid.edges[size_t(edge)].left == i ? 0 : 1;
                            out.arcEvents.push_back({edge, side, recycled, released});
                        }
                    }
                }
            }
        }
    };
    if (workers && n >= 4096 && blockCount > 1) workers->parallelFor(blockCount, phase1);
    else phase1(0, blockCount);

    const size_t initialPaths = paths.size();
    // Collect sparse staged jobs, apply flux deductions / accreted felsic / block totals in fixed order.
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
        for (const auto& [cell, f] : out.accreted) planet.felsic[size_t(cell)] += f;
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

    // Phase 2: advance, conductively hold, or buoyantly exhume staged slab paths in
    // parallel (each job owns a unique slot). Stalled shallow slabs keep their physical
    // position and thermal history; when net buoyancy exceeds trench compression plus
    // deep slab pull, they rebound up-dip at finite Stokes velocity (Gurnis et al. 2004;
    // Stern 2002).
    auto& returns = sc.returns;
    auto& deliveries = sc.deliveries;
    returns.assign(allStaged.size(), SlabPathReturn{});
    deliveries.assign(allStaged.size(), SlabPathAdvance{});
    const auto phase2 = [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const auto& job = allStaged[size_t(idx)];
            auto& path = paths[size_t(job.slot)].path;
            if (job.depth > 0.0) {
                deliveries[size_t(idx)] = advanceSlabPath(path, job.depth, job.intake,
                                                          dtYears, job.ambientK);
            } else {
                const auto& edge = grid.edges[size_t(job.edgeIndex)];
                const int other = edge.left == job.cell ? edge.right : edge.left;
                const double ownFarM = path.pending.empty() ? 0.0 : path.pending.front().farM;
                const bool thermallyAssimilated = !path.pending.empty()
                    && ownFarM < ShallowSliverFarM
                    && path.pending.front().intake.basaltKelvin >= 0.80 * job.ambientK;
                const bool superseded = !path.pending.empty()
                    && ownFarM < ShallowSliverFarM
                    && path.signedAttachedKg <= 0.0
                    && job.deepExcessKg <= 0.0
                    && (thermallyAssimilated
                        || overridingStrength[size_t(job.cell)] > 0.0
                        || (!columns[size_t(other)].load.sinking.continental
                            && shadowStrength[size_t(job.cell)] > 0.0
                            && overridingStrength[size_t(other)] <= 0.0));
                const double edgeDmg = std::max(double(planet.tectonics.damage[size_t(edge.left)]),
                                                double(planet.tectonics.damage[size_t(edge.right)]));
                const double effComp = superseded ? 0.0 : job.compression;
                const double retractM = hasCompression
                    ? retractingSlideM(edge, effComp, edgeDmg, job.deepExcessKg, path, dtYears)
                    : 0.0;
                if (retractM > 0.0) {
                    returns[size_t(idx)] = retreatSlabPath(path, retractM, edge.length,
                                                           dtYears, job.ambientK);
                } else {
                    deliveries[size_t(idx)] = advanceSlabPath(path, 0.0, {}, dtYears, job.ambientK);
                }
            }
        }
    };
    if (workers && allStaged.size() >= 256) workers->parallelFor(int(allStaged.size()), phase2, 256);
    else phase2(0, int(allStaged.size()));

    for (size_t idx = 0; idx < allStaged.size(); ++idx) {
        const auto& job = allStaged[idx];
        const auto& ret = returns[idx];
        const auto& rm = ret.material;
        const int i = job.cell;
        const uint8_t k = job.side;
        const double retWater = rm.shallowWater + rm.buriedWater;
        if (rm != SlabPathMaterial{} || ret.lidVolumeM3 > 0.0) {
            planet.basalt[size_t(i)] += rm.basalt;
            planet.basaltSediment[size_t(i)] += rm.basaltSediment;
            planet.sediment[size_t(i)] += rm.felsicSediment;
            if (rm.residue > 0.0 || retWater > 0.0) {
                if (planet.alteredCrust.empty()) planet.alteredCrust.resize(size_t(n));
                auto& altered = planet.alteredCrust[size_t(i)];
                altered.residue += rm.residue;
                altered.shallowWater += rm.shallowWater;
                altered.buriedWater += rm.buriedWater;
            }
            reattachedWater += retWater;
            reattachedCarbon += rm.carbonateMol;
            if (hasLid && ret.lidVolumeM3 > 0.0) {
                const double area = grid.area[size_t(i)];
                const double prevLid = planet.solidLid[size_t(i)];
                planet.solidLid[size_t(i)] = float(prevLid + ret.lidVolumeM3 / area);
                remainingLid += (double(planet.solidLid[size_t(i)]) - prevLid) * area;
            }
        }
        const auto& delivery = deliveries[idx];
        const auto& material = delivery.delivered;
        arrivingCarbon += material.carbonateMol;
        planet.tectonics.slabBasalt[size_t(i)][k] += material.basalt + material.basaltSediment + material.residue - job.recycled;
        sinkingFelsic += material.felsicSediment;
        if (delivery.deliveredExcessKg != 0.0 && slabPullMass.empty()) slabPullMass.resize(size_t(n));
        if (!slabPullMass.empty()) {
            double& mass = slabPullMass[size_t(i)][k];
            mass = columns[size_t(i)].lidM > 0.0 ? mass * (1.0 - drained) + delivery.deliveredExcessKg : 0.0;
            const double edgeLen = grid.edges[size_t(job.edgeIndex)].length;
            if (delivery.deliveredExcessKg <= 0.0 && mass < PrunePullKgPerM * edgeLen) mass = 0.0;
        }
        double released = 0.0;
        if (hasSlabWater) {
            auto& water = slabWater[size_t(i)][k];
            const double shallow = water.shallow * drained;
            const double buried = water.buried * drained;
            water.shallow += material.shallowWater - shallow;
            water.buried += material.buriedWater - buried;
            remainingWater += water.shallow + water.buried;
            released = shallow * shallowReturn + buried * buriedReturn;
            returnedWater += released;
            retainedWater += (shallow + buried) - released;
        }
        if (job.recycled > 0.0 || released > 0.0) {
            anyArcEvents = true;
            if (!arcGeometry || arcGeometry->grid != planet.grid)
                arcGeometry = buildArcGeometry(planet.grid, workers);
            const int side = grid.edges[size_t(job.edgeIndex)].left == i ? 0 : 1;
            supplyWedge(arcSupply, arcGeometry->wedge[size_t(job.edgeIndex)][side], {job.recycled, released});
        }
    }
    if (anyArcEvents) {
        if (!arcGeometry || arcGeometry->grid != planet.grid)
            arcGeometry = buildArcGeometry(planet.grid, workers);
        for (const auto& out : blockOuts) {
            for (const auto& ev : out.arcEvents)
                supplyWedge(arcSupply, arcGeometry->wedge[size_t(ev.edge)][ev.side], {ev.recycled, ev.released});
        }
    }
    // Existing paths [0, initialPaths) are already sorted by (donor, edge);
    // compact in place while tracking the boundary, then sort only the newly
    // appended tail and merge in O(M) instead of O(M log M).
    const auto pathOrder = [](const SlabPathContact& a, const SlabPathContact& b) {
        return a.donor < b.donor || (a.donor == b.donor && a.edge < b.edge);
    };
    size_t write = 0;
    size_t sortedSplit = 0;
    for (size_t read = 0; read < paths.size(); ++read) {
        if (read == initialPaths) sortedSplit = write;
        if (!paths[read].path.pending.empty()) {
            if (write != read) paths[write] = std::move(paths[read]);
            ++write;
        }
    }
    if (paths.size() == initialPaths) sortedSplit = write;
    paths.resize(write);
    if (sortedSplit < paths.size()) {
        std::sort(paths.begin() + ptrdiff_t(sortedSplit), paths.end(), pathOrder);
        if (sortedSplit > 0) std::inplace_merge(paths.begin(), paths.begin() + ptrdiff_t(sortedSplit), paths.end(), pathOrder);
    }
    for (const auto& contact : paths) {
        const auto material = slabPathInventory(contact.path);
        remainingWater += material.shallowWater + material.buriedWater;
    }
    planet.ledger.interiorFelsic += sinkingFelsic;
    planet.ledger.interiorBasalt += recycledBasalt;
    releaseSlabWater(planet, remainingWater, returnedWater, retainedWater, reattachedWater);
    if (returnedWater > 0.0 && !planet.marineCellM3.empty())
        for (size_t cell = 0; cell < arcSupply.size(); ++cell)
            placeSphereSurfaceWater(planet, cell, arcSupply[cell].water);
    // Bulk marine carbonate follows the turnover of its mafic substrate without any silent clamp:
    // debit bounded shallow-slab intake first, then subduct direct turnover from remaining stock.
    planet.carbon.carbonateMol -= shallowCarbon;
    const double directCarbon = maficHost > 0.0 ? std::min(planet.carbon.carbonateMol, initialCarbonate * (sunkMaficHost / maficHost)) : 0.0;
    const double carbonateSinking = planet.carbon.carbonateMol > 0.0 ? directCarbon / planet.carbon.carbonateMol : 0.0;
    stepSlabCarbon(planet, carbonateSinking, drained);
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
}

std::vector<ArcSupply> subductSphereCrust(SpherePlanet& planet, double dtYears, Workers* workers,
                                        std::span<const double> compression, std::span<const uint8_t> openedCells,
                                        std::span<double> edgeFlux, std::span<const double> localizedClosing,
                                        std::vector<double>* edgeSlipAccumM) {
    std::vector<ArcSupply> arcSupply;
    subductSphereCrustInto(planet, dtYears, arcSupply, workers, compression, openedCells, edgeFlux, localizedClosing, edgeSlipAccumM);
    return arcSupply;
}

void recordStepMegathrustQuake(SpherePlanet& planet, std::span<const double> edgeSlipM, Workers* workers) {
    if (!planet.state.magmaOceanClosed || !planet.grid || edgeSlipM.size() != planet.grid->edges.size()) return;
    const IcoGrid& grid = *planet.grid;
    const int edgeCount = int(edgeSlipM.size());
    constexpr double RigidityPa = 4.0e10;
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
                const double lockWidth = std::clamp(lidM, 15'000.0, 180'000.0);
                const double slipM = std::min(35.0, 0.002 * totalDepth);
                const double moment = RigidityPa * edge.length * lockWidth * slipM;
                if (moment > best.moment) {
                    best.moment = moment;
                    best.cell = cell;
                    best.massKg = edge.length * lockWidth * slipM * BasaltDensity;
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
        const double mw = (2.0 / 3.0) * exact::log10(bestMoment) - 6.07;
        if (mw >= 8.3) {
            double lastQuakeAge = -1e30;
            for (auto it = planet.eventLedger.events.rbegin(); it != planet.eventLedger.events.rend(); ++it) {
                if (it->kind == PlanetaryEventKind::MegathrustQuake) {
                    lastQuakeAge = it->ageYears;
                    break;
                }
            }
            if (planet.time - lastQuakeAge >= 25.0 * Myr) {
                planet.eventLedger.record(PlanetaryEventKind::MegathrustQuake, planet.time,
                                          grid.centre[size_t(bestCell)], 5.0e-5 * bestMoment,
                                          bestMass, mw);
            }
        }
    }
}

} // namespace derivean::sim
