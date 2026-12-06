#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/CubedSphere.hpp"
#include "geometry/fn/TangentAnchor.hpp"
#include "geomorphology/fn/CascadeBuild.hpp"
#include "geomorphology/fn/CascadeCache.hpp"
#include "geomorphology/fn/CascadePipeline.hpp"
#include "geomorphology/fn/CascadeSample.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "planet/fn/Checkpoint.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "terrain/fn/Terrain.hpp"
#include "terrain/type/TerrainBreakdown.hpp"
#include "volcanism/fn/VolcanicDeposit.hpp"
#include "volcanism/fn/VolcanicFlow.hpp"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <numbers>
#include <string>
#include <vector>

using namespace derivean;

namespace {

void require(bool cond, const char* msg) {
    if (!cond) {
        std::cerr << "FAIL [CascadeContracts]: " << msg << "\n";
        std::exit(1);
    }
}

geomorphology::CascadeSurfaceSample syntheticPlanetField(const void* /*ctx*/, geometry::Vec3 u) noexcept {
    geomorphology::CascadeSurfaceSample s{};
    const double baseElev = 650.0 * u.x + 420.0 * u.y + 310.0 * u.z + 240.0 * (u.x * u.y - 0.5 * u.z * u.z);
    const double sed = 14.0 + 10.0 * (0.5 + 0.5 * u.x * u.z);
    const double ice = (u.z > 0.25) ? (180.0 * (u.z - 0.25)) : 25.0 * (0.5 + 0.5 * u.y);
    const double water = 12.0 + 8.0 * (0.5 + 0.5 * u.x);
    // Smooth river ribbon crossing Face 0 / Face 1 edge (x == y) and corner (1, 1, 1)/sqrt(3).
    const double distRiver = std::abs(u.x - u.y);
    const double discharge = 2.5e7 * (1.0 / (1.0 + 40.0 * distRiver * distRiver)) + 1.0e6 * (0.5 + 0.5 * u.z);
    const double f0 = 0.35 + 0.15 * u.x;
    const double f1 = 0.25 + 0.10 * u.y;
    const double f2 = 0.20 + 0.08 * u.z;
    const double f3 = 0.20;
    const double sum = f0 + f1 + f2 + f3;
    s.elevationM = baseElev;
    s.sedimentM = sed;
    s.iceThicknessM = ice;
    s.bedrockM = baseElev - sed - ice;
    s.waterDepthM = water;
    s.riverDischargeM3Yr = discharge;
    s.lithology.shares = {f0 / sum, f1 / sum, f2 / sum, f3 / sum};
    s.seaLevelM = 120.0;
    s.valid = true;
    return s;
}

geomorphology::CascadeParentSource makeSyntheticSource() {
    geomorphology::CascadeParentSource src{};
    src.seed = 0xDEADBEEF42ULL;
    src.snapshotRevision = 7u;
    src.physicsModelVersion = 3u;
    src.seaLevelM = 120.0;
    src.ageYears = 4.5e9;
    src.sampleFn = &syntheticPlanetField;
    src.riverCrossings = {
        {101u, 1u, geometry::normalized({1.0, 1.0, 0.2}), geometry::normalized({1.0, 0.95, 0.25}), 520.0, 514.0, 1.8e7, false, false, true},
        {102u, 1u, geometry::normalized({1.0, 1.0, 1.0}), geometry::normalized({0.95, 1.0, 0.95}), 780.0, 775.0, 2.2e7, false, false, false},
    };
    return src;
}

struct RecordingCascadeObserver final : geomorphology::CascadeObserver {
    std::vector<std::string> executedIds;
    std::vector<std::string> skippedIds;
    double reliefDeltaM{0.0};
    double fluvialDeltaM{0.0};

    void beforeNode(const geomorphology::CascadeTile&, const geomorphology::CascadeNodeEvent&) noexcept override {}
    void afterNode(const geomorphology::CascadeTile&, const geomorphology::CascadeNodeEvent& ev) noexcept override {
        if (ev.executed) {
            executedIds.emplace_back(ev.nodeId);
            if (ev.nodeId == "process.relief") reliefDeltaM = ev.maxAbsElevationDeltaM;
            if (ev.nodeId == "process.fluvial") fluvialDeltaM = ev.maxAbsElevationDeltaM;
        } else {
            skippedIds.emplace_back(ev.nodeId);
        }
    }
};

void testCubedSphereProjection() {
    double maxDirErr = 0.0;
    double maxCoordErr = 0.0;
    for (uint8_t face = 0; face < 6; ++face) {
        for (int iz = 0; iz <= 8; ++iz) {
            const double eta = -1.0 + 0.25 * double(iz);
            for (int ix = 0; ix <= 8; ++ix) {
                const double xi = -1.0 + 0.25 * double(ix);
                const geometry::Vec3 u = geometry::faceXiEtaToUnit(face, xi, eta);
                require(std::abs(geometry::length(u) - 1.0) < 1e-14, "unit vector must have unit length");
                const geometry::FaceXiEta fx = geometry::unitToFaceXiEta(u);
                const geometry::Vec3 u2 = geometry::faceXiEtaToUnit(fx.face, fx.xi, fx.eta);
                maxDirErr = std::max(maxDirErr, geometry::length(u - u2));
                if (std::abs(xi) < 0.999 && std::abs(eta) < 0.999) {
                    require(fx.face == face, "interior point must stay on owning face");
                    maxCoordErr = std::max(maxCoordErr, std::max(std::abs(fx.xi - xi), std::abs(fx.eta - eta)));
                }
            }
        }
        // Extended apron round-trip across edges & corners via projectUnitToFace.
        for (double xi : {-1.2, 1.2}) {
            for (double eta : {-1.15, 0.0, 1.15}) {
                const geometry::Vec3 u = geometry::faceXiEtaToUnit(face, xi, eta);
                const geometry::FaceXiEta back = geometry::projectUnitToFace(u, face);
                require(back.face == face, "apron projection must stay valid on owning face");
                maxCoordErr = std::max(maxCoordErr, std::max(std::abs(back.xi - xi), std::abs(back.eta - eta)));
            }
        }
    }
    // Check all 8 cube corners explicitly.
    for (int sx : {-1, 1}) {
        for (int sy : {-1, 1}) {
            for (int sz : {-1, 1}) {
                const geometry::Vec3 c = geometry::normalized({double(sx), double(sy), double(sz)});
                const geometry::FaceXiEta fx = geometry::unitToFaceXiEta(c);
                const geometry::Vec3 c2 = geometry::faceXiEtaToUnit(fx.face, fx.xi, fx.eta);
                maxDirErr = std::max(maxDirErr, geometry::length(c - c2));
            }
        }
    }
    require(maxDirErr < 1e-12, "equiangular cubed-sphere direction round-trip must be < 1e-12");
    require(maxCoordErr < 1e-12, "equiangular cubed-sphere coordinate round-trip must be < 1e-12");

    // TileKey pack/unpack, hierarchy, corner neighbor count (7), and total spherical area (4*pi).
    for (uint8_t lvl : {uint8_t(0), uint8_t(5), uint8_t(9), uint8_t(13), uint8_t(25), uint8_t(30)}) {
        const uint32_t maxIdx = (1u << lvl) - 1u;
        const geometry::TileKey k{uint8_t(lvl % 6u), lvl, maxIdx & 0x55555555u, maxIdx & 0x2AAAAAAAu};
        const uint64_t packed = geometry::packTileKey(k);
        require(packed != 0ULL, "valid TileKey must pack non-zero");
        require(geometry::unpackTileKey(packed) == k, "TileKey pack/unpack must round-trip exactly");
        if (lvl > 0) {
            const geometry::TileKey p = geometry::tileParent(k);
            require(geometry::isTileAncestor(p, k), "parent must be ancestor of child");
            require(geometry::tileAncestor(k, uint8_t(lvl - 1u)) == p, "tileAncestor must match tileParent");
        }
    }
    const geometry::TileKey cornerTile{0u, 5u, 31u, 31u};
    require(geometry::tileAdjacentKeys(cornerTile).size() == 7u, "cube-corner tile must have 7 unique adjacent tiles");
    const geometry::TileKey interiorTile{0u, 5u, 15u, 15u};
    require(geometry::tileAdjacentKeys(interiorTile).size() == 8u, "interior tile must have 8 unique adjacent tiles");

    double totalArea = 0.0;
    for (uint8_t face = 0; face < 6; ++face) {
        for (uint32_t iz = 0; iz < 4u; ++iz) {
            for (uint32_t ix = 0; ix < 4u; ++ix) totalArea += geometry::tileSphericalArea({face, 2u, ix, iz});
        }
    }
    require(std::abs(totalArea - 4.0 * std::numbers::pi) < 1e-12, "spherical tile areas must sum to 4*pi");
}

void assertSampleMatch(const geomorphology::CascadeSurfaceSample& a,
                       const geomorphology::CascadeSurfaceSample& b,
                       const char* label) {
    require(a.valid && b.valid, label);
    require(std::abs(a.elevationM - b.elevationM) < 1e-12, label);
    require(std::abs(a.bedrockM - b.bedrockM) < 1e-12, label);
    require(std::abs(a.sedimentM - b.sedimentM) < 1e-12, label);
    require(std::abs(a.waterDepthM - b.waterDepthM) < 1e-12, label);
    require(std::abs(a.iceThicknessM - b.iceThicknessM) < 1e-12, label);
    require(std::abs(a.riverDischargeM3Yr - b.riverDischargeM3Yr) < 1e-12, label);
    for (size_t c = 0; c < 4u; ++c) {
        require(std::abs(a.lithology.shares[c] - b.lithology.shares[c]) < 1e-12, label);
    }
}

void testCubeFaceSeamContinuity() {
    const auto src = makeSyntheticSource();
    const geomorphology::CascadeBuildOptions opts{.intervals = 16u, .apron = 2u};

    // Cube-edge: Face 0 (ix=31, iz=16) meets Face 1 (ix=0, iz=16) along xi_0=+1 / xi_1=-1.
    const geometry::TileKey regF0{0u, uint8_t(geometry::RegionLevel), 31u, 16u};
    const geometry::TileKey regF1{1u, uint8_t(geometry::RegionLevel), 0u, 16u};
    const auto tileF0 = geomorphology::buildCascadeRegionTile(regF0, src, opts);
    const auto tileF1 = geomorphology::buildCascadeRegionTile(regF1, src, opts);

    const geometry::TileBounds b0 = geometry::tileBounds(regF0);
    for (int k = 0; k <= 16; ++k) {
        const double eta = b0.etaMin + (b0.etaMax - b0.etaMin) * (double(k) / 16.0);
        const geometry::Vec3 p = geometry::faceXiEtaToUnit(0u, 1.0, eta);
        assertSampleMatch(geomorphology::sampleCascadeTile(tileF0, p),
                          geomorphology::sampleCascadeTile(tileF1, p),
                          "cube-edge Region seam must match across Face 0 / Face 1");
    }

    // Descendant Local tiles meeting along the same cube-edge.
    const geometry::TileKey locF0{0u, uint8_t(geometry::LocalLevel), (31u << 4) | 15u, (16u << 4) | 3u};
    const geometry::TileKey locF1{1u, uint8_t(geometry::LocalLevel), 0u, (16u << 4) | 3u};
    const auto lTileF0 = geomorphology::buildCascadeChildTile(locF0, tileF0, opts);
    const auto lTileF1 = geomorphology::buildCascadeChildTile(locF1, tileF1, opts);
    const geometry::TileBounds bl0 = geometry::tileBounds(locF0);
    for (int k = 0; k <= 16; ++k) {
        const double eta = bl0.etaMin + (bl0.etaMax - bl0.etaMin) * (double(k) / 16.0);
        const geometry::Vec3 p = geometry::faceXiEtaToUnit(0u, 1.0, eta);
        assertSampleMatch(geomorphology::sampleCascadeTile(lTileF0, p),
                          geomorphology::sampleCascadeTile(lTileF1, p),
                          "cube-edge Local seam must match across Face 0 / Face 1");
    }

    // Cube-corner: Faces 0, 1, 2 meeting at (+1, +1, +1) / sqrt(3).
    const geometry::Vec3 corner = geometry::normalized({1.0, 1.0, 1.0});
    const geometry::TileKey rC0{0u, uint8_t(geometry::RegionLevel), 31u, 31u};
    const geometry::TileKey rC1{1u, uint8_t(geometry::RegionLevel), 0u, 31u};
    const geometry::TileKey rC2{2u, uint8_t(geometry::RegionLevel), 0u, 0u};
    const auto tC0 = geomorphology::buildCascadeRegionTile(rC0, src, opts);
    const auto tC1 = geomorphology::buildCascadeRegionTile(rC1, src, opts);
    const auto tC2 = geomorphology::buildCascadeRegionTile(rC2, src, opts);
    assertSampleMatch(geomorphology::sampleCascadeTile(tC0, corner),
                      geomorphology::sampleCascadeTile(tC1, corner),
                      "cube-corner Region seam must match Face 0 vs Face 1");
    assertSampleMatch(geomorphology::sampleCascadeTile(tC0, corner),
                      geomorphology::sampleCascadeTile(tC2, corner),
                      "cube-corner Region seam must match Face 0 vs Face 2");

    // Local tiles meeting at the same cube-corner.
    const geometry::TileKey lC0{0u, uint8_t(geometry::LocalLevel), 511u, 511u};
    const geometry::TileKey lC1{1u, uint8_t(geometry::LocalLevel), 0u, 511u};
    const geometry::TileKey lC2{2u, uint8_t(geometry::LocalLevel), 0u, 0u};
    const auto ltC0 = geomorphology::buildCascadeChildTile(lC0, tC0, opts);
    const auto ltC1 = geomorphology::buildCascadeChildTile(lC1, tC1, opts);
    const auto ltC2 = geomorphology::buildCascadeChildTile(lC2, tC2, opts);
    assertSampleMatch(geomorphology::sampleCascadeTile(ltC0, corner),
                      geomorphology::sampleCascadeTile(ltC1, corner),
                      "cube-corner Local seam must match Face 0 vs Face 1");
    assertSampleMatch(geomorphology::sampleCascadeTile(ltC0, corner),
                      geomorphology::sampleCascadeTile(ltC2, corner),
                      "cube-corner Local seam must match Face 0 vs Face 2");
}

void testStrictOrderIndependence() {
    const auto src = makeSyntheticSource();
    const geomorphology::CascadeBuildOptions opts{.intervals = 16u, .apron = 2u};
    const geometry::TileKey keyB{0u, uint8_t(geometry::RegionLevel), 31u, 16u};

    const auto alone = geomorphology::buildCascadeRegionTile(keyB, src, opts);
    const auto bytesAlone = geomorphology::encodeCascadeTile(alone);
    const uint64_t hashAlone = geomorphology::hashCascadeTile(alone);

    // Build all 8 surrounding neighbors (including across Face 0 / Face 1 edge) before building B.
    const auto neighbors = geometry::tileAdjacentKeys(keyB);
    require(neighbors.size() == 8u, "edge tile must have 8 adjacent neighbors");
    std::vector<geomorphology::CascadeTile> builtNeighbors;
    builtNeighbors.reserve(neighbors.size());
    for (geometry::TileKey nb : neighbors) {
        builtNeighbors.push_back(geomorphology::buildCascadeRegionTile(nb, src, opts));
    }
    const auto afterNeighbors = geomorphology::buildCascadeRegionTile(keyB, src, opts);
    require(geomorphology::encodeCascadeTile(afterNeighbors) == bytesAlone,
            "tile B built after all 8 neighbors must be bit-identical to B built alone");
    require(geomorphology::hashCascadeTile(afterNeighbors) == hashAlone,
            "tile B hash must be identical regardless of neighbor build order");
}

void testCascadePipelineContracts() {
    using F = geomorphology::CascadeField;
    using K = geomorphology::CascadeNodeKind;

    const auto& def = geomorphology::defaultCascadePipeline();
    require(def.valid && def.canonical, "default cascade pipeline must be valid and canonical");
    require(def.nodes.size() == 9u, "canonical cascade pipeline must have 9 nodes");
    require(geomorphology::formatCascadePipeline(def, true).find("flowchart TD") == 0, "mermaid output must start with flowchart TD");

    // Cycle rejection.
    const std::vector<geomorphology::CascadeNodeSpec> cyclic{
        {"a", "p", K::Process, F::Elevation, F::Elevation, {"b"}, false, false},
        {"b", "p", K::Process, F::Elevation, F::Elevation, {"a"}, false, false},
    };
    require(!geomorphology::validateCascadePipeline(cyclic).valid, "cyclic cascade DAG must be rejected");

    // Order violation rejection.
    const std::vector<geomorphology::CascadeNodeSpec> badOrder{
        {"first", "p", K::Boundary, F::None, F::Elevation, {"second"}, false, false},
        {"second", "p", K::Boundary, F::None, F::Slope, {}, false, false},
    };
    require(!geomorphology::validateCascadePipeline(badOrder).valid, "out-of-order cascade DAG must be rejected");

    // Missing equilibration rejection.
    const std::vector<geomorphology::CascadeNodeSpec> unconserved{
        {"boundary.sampleParent", "boundary", K::Boundary, F::None, F::Elevation, {}, false, false},
        {"process.relief", "refinement", K::Process, F::Elevation, F::Elevation, {"boundary.sampleParent"}, false, false},
    };
    require(!geomorphology::validateCascadePipeline(unconserved).valid, "unconserved process tail must be rejected");

    // Non-Process disable rejection.
    require(!geomorphology::compileCascadePipeline({.disabledProcesses = {"boundary.sampleParent"}}).valid,
            "disabling Boundary node must be rejected");
    require(!geomorphology::compileCascadePipeline({.disabledProcesses = {"equilibrate.conserve"}}).valid,
            "disabling Equilibration node must be rejected");

    // Zero-overhead observer & per-stage attribution.
    const auto src = makeSyntheticSource();
    const geometry::TileKey key{0u, uint8_t(geometry::RegionLevel), 12u, 18u};
    const auto plain = geomorphology::buildCascadeRegionTile(key, src);
    RecordingCascadeObserver obs;
    const auto observed = geomorphology::buildCascadeRegionTile(key, src, {}, &def, &obs);
    require(geomorphology::encodeCascadeTile(plain) == geomorphology::encodeCascadeTile(observed),
            "observer == nullptr must be bit-identical to attached observer");
    require(obs.executedIds.size() == 9u && obs.skippedIds.empty(), "observer must record all 9 stages");
    require(obs.reliefDeltaM > 0.1, "process.relief must produce measurable elevation refinement");
    require(obs.fluvialDeltaM > 0.01, "process.fluvial must produce measurable elevation refinement");

    // Process ablation toggle.
    const auto ablatedPlan = geomorphology::compileCascadePipeline({.disabledProcesses = {"fluvial"}});
    require(ablatedPlan.valid && !ablatedPlan.isEnabled("process.fluvial"), "ablation plan must disable process.fluvial");
    RecordingCascadeObserver obsAblated;
    const auto ablatedTile = geomorphology::buildCascadeRegionTile(key, src, {}, &ablatedPlan, &obsAblated);
    require(obsAblated.skippedIds.size() == 1u && obsAblated.skippedIds[0] == "process.fluvial",
            "ablation must skip process.fluvial");
    require(geomorphology::hashCascadeTile(ablatedTile) != geomorphology::hashCascadeTile(plain),
            "disabling process.fluvial must change tile output");
    require(geomorphology::cascadeConservationError(ablatedTile) < 1e-12,
            "ablated tile must still conserve parent budgets < 1e-12");
}

void testZeroDriftConservation() {
    const auto src = makeSyntheticSource();
    const geometry::Vec3 focus = geometry::normalized({0.82, 0.44, 0.36});
    const geometry::TileKey rKey = geometry::tileKeyForUnitDir(focus, uint8_t(geometry::RegionLevel));
    const geometry::TileKey lKey = geometry::tileKeyForUnitDir(focus, uint8_t(geometry::LocalLevel));
    const geometry::TileKey sKey = geometry::tileKeyForUnitDir(focus, uint8_t(geometry::SiteLevel));

    const auto reg = geomorphology::buildCascadeRegionTile(rKey, src);
    const auto loc = geomorphology::buildCascadeChildTile(lKey, reg);
    const auto site = geomorphology::buildCascadeChildTile(sKey, loc);

    for (const geomorphology::CascadeTile* t : {&reg, &loc, &site}) {
        require(t->valid(), "cascade tier tile must be valid");
        const double err = geomorphology::cascadeConservationError(*t);
        require(err < 1e-12, "cascade conservation error must be < 1e-12 across Region -> Local -> Site");
        for (size_t i = 0; i < t->nodeCount(); ++i) {
            require(t->sedimentM[i] >= 0.0 && t->waterDepthM[i] >= 0.0
                    && t->iceThicknessM[i] >= 0.0 && t->riverDischargeM3Yr[i] >= 0.0,
                    "non-negative fields must remain >= 0");
            const double sumElev = t->bedrockM[i] + t->sedimentM[i] + t->iceThicknessM[i];
            require(std::abs(t->elevationM[i] - sumElev) < 1e-12, "elevation must equal bedrock + sediment + ice");
            double lithSum = 0.0;
            for (double sh : t->lithology[i].shares) {
                require(sh >= 0.0, "lithology share must be >= 0");
                lithSum += sh;
            }
            require(std::abs(lithSum - 1.0) < 1e-12, "lithology simplex must sum to 1.0");
        }
    }
}

void testCacheHistoryAndDeterminism() {
    const auto src = makeSyntheticSource();
    const geometry::Vec3 focus = geometry::normalized({0.7, 0.65, 0.3});
    const geometry::TileKey rKey = geometry::tileKeyForUnitDir(focus, uint8_t(geometry::RegionLevel));
    const geometry::TileKey lKey = geometry::tileKeyForUnitDir(focus, uint8_t(geometry::LocalLevel));
    const geometry::TileKey sKey = geometry::tileKeyForUnitDir(focus, uint8_t(geometry::SiteLevel));

    // 1-vs-4 thread bit-exact determinism across Region -> Local -> Site.
    const auto r1 = geomorphology::buildCascadeRegionTile(rKey, src, {}, nullptr, nullptr, nullptr);
    const auto l1 = geomorphology::buildCascadeChildTile(lKey, r1, {}, nullptr, nullptr, nullptr);
    const auto s1 = geomorphology::buildCascadeChildTile(sKey, l1, {}, nullptr, nullptr, nullptr);

    core::Workers pool(4u, core::WorkerQos::Interactive, "cascade-test");
    const auto r4 = geomorphology::buildCascadeRegionTile(rKey, src, {}, nullptr, nullptr, &pool);
    const auto l4 = geomorphology::buildCascadeChildTile(lKey, r4, {}, nullptr, nullptr, &pool);
    const auto s4 = geomorphology::buildCascadeChildTile(sKey, l4, {}, nullptr, nullptr, &pool);
    pool.stop();

    require(geomorphology::encodeCascadeTile(r1) == geomorphology::encodeCascadeTile(r4), "Region 1-vs-4 must be bit-identical");
    require(geomorphology::encodeCascadeTile(l1) == geomorphology::encodeCascadeTile(l4), "Local 1-vs-4 must be bit-identical");
    require(geomorphology::encodeCascadeTile(s1) == geomorphology::encodeCascadeTile(s4), "Site 1-vs-4 must be bit-identical");

    // Codec round-trip + corruption rejection + atomic disk file round-trip.
    const std::vector<uint8_t> encoded = geomorphology::encodeCascadeTile(r1);
    require(!encoded.empty(), "encoded tile must be non-empty");
    const auto decoded = geomorphology::decodeCascadeTile(encoded, src.physicsModelVersion);
    require(decoded.has_value(), "valid encoded tile must decode");
    require(geomorphology::encodeCascadeTile(*decoded) == encoded, "decoded tile must re-encode bit-identically");
    require(!geomorphology::decodeCascadeTile(encoded, src.physicsModelVersion + 1u).has_value(),
            "physicsModelVersion mismatch must be rejected");

    std::vector<uint8_t> badMagic = encoded;
    badMagic[0] ^= 0xFFu;
    require(!geomorphology::decodeCascadeTile(badMagic).has_value(), "corrupted magic must be rejected");

    std::vector<uint8_t> badPayload = encoded;
    badPayload[badPayload.size() - 1u] ^= 0x55u;
    require(!geomorphology::decodeCascadeTile(badPayload).has_value(), "corrupted payload must be rejected");

    std::vector<uint8_t> truncated(encoded.begin(), encoded.begin() + std::ptrdiff_t(encoded.size() / 2u));
    require(!geomorphology::decodeCascadeTile(truncated).has_value(), "truncated tile must be rejected");

    const std::filesystem::path tmpRoot = std::filesystem::temp_directory_path() / "derivean-cascade-contract-test";
    std::error_code ec;
    std::filesystem::remove_all(tmpRoot, ec);
    const std::filesystem::path tileFile = geomorphology::cascadeTileCachePath(
        tmpRoot, r1.seed, r1.snapshotRevision, r1.physicsModelVersion, r1.key);
    require(geomorphology::writeCascadeTileFile(tileFile, r1), "atomic tile file write must succeed");
    const auto fromDisk = geomorphology::readCascadeTileFile(tileFile, r1.physicsModelVersion);
    require(fromDisk.has_value() && geomorphology::encodeCascadeTile(*fromDisk) == encoded,
            "atomic disk cache round-trip must be bit-identical");
    std::filesystem::remove_all(tmpRoot, ec);

    // RollingHistoryWindow ring buffer + deterministic binary codec round-trip + corruption rejection.
    geomorphology::RollingHistoryWindow win{.capacity = 8u};
    for (int stepIdx = 0; stepIdx < 12; ++stepIdx) {
        geomorphology::RollingHistoryStep step{};
        step.ageYears = 4.0e9 + double(stepIdx) * 1.0e6;
        step.dtYears = 1.0e6;
        step.seaLevelM = -20.0 + double(stepIdx) * 2.5;
        step.tidalRangeM = 1.8;
        step.snapshotRevision = uint64_t(stepIdx + 1);
        step.upliftM = {0.1f * float(stepIdx), -0.05f * float(stepIdx), 0.02f};
        step.volcanicFeedM3 = {100.0f * float(stepIdx), 0.0f, 50.0f};
        step.divergence = {-0.01f, 0.03f, 0.0f};
        step.precipMYr = {0.9f, 1.2f, 0.4f};
        geomorphology::pushRollingHistory(win, std::move(step));
    }
    require(win.size() == 8u, "rolling history ring buffer must retain capacity=8 newest steps");
    require(geomorphology::rollingHistoryAt(win, 0u)->snapshotRevision == 5u, "oldest retained step must be rev 5");
    require(geomorphology::rollingHistoryLatest(win)->snapshotRevision == 12u, "latest retained step must be rev 12");

    const std::vector<uint8_t> histBytes = geomorphology::encodeRollingHistory(win);
    const auto histDecoded = geomorphology::decodeRollingHistory(histBytes);
    require(histDecoded.has_value() && histDecoded->size() == 8u, "rolling history codec must decode");
    for (size_t i = 0; i < 8u; ++i) {
        require(*geomorphology::rollingHistoryAt(*histDecoded, i) == *geomorphology::rollingHistoryAt(win, i),
                "decoded rolling history step must match bit-identically");
    }
    require(geomorphology::encodeRollingHistory(*histDecoded) == histBytes,
            "rolling history encoding must be canonical regardless of ring wrap offset");
    std::vector<uint8_t> badHist = histBytes;
    badHist.back() ^= 0xAAu;
    require(!geomorphology::decodeRollingHistory(badHist).has_value(), "corrupted rolling history must be rejected");
}

struct SingleTileCascadeProvider final : geomorphology::CascadeSampleProvider {
    geomorphology::CascadeTile tile;
    uint64_t rev{1u};
    SingleTileCascadeProvider(geomorphology::CascadeTile t, uint64_t r) : tile(std::move(t)), rev(r) {}
    geomorphology::CascadeSurfaceSample sampleCascade(geometry::Vec3 u, double) const noexcept override {
        return geomorphology::sampleCascadeTile(tile, u);
    }
    uint64_t cascadeRevision() const noexcept override { return rev; }
};

void testOceanWaterIdentityAndLiveLavaDeposit() {
    // 1. Ocean bathymetry refinement must NEVER create phantom freshwater above seaLevel (#14 Finding 1).
    planet::Planet oceanP = planet::evolvePlanet(1411, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const size_t n = size_t(oceanP.grid->cells);
    oceanP.state.magmaOceanClosed = true;
    oceanP.crust.magmaShare.assign(n, 0.0f);
    oceanP.crust.basement.assign(n, petrology::Basement::Oceanic);
    oceanP.lid.solidLid.assign(n, 50'000.0f);
    oceanP.topography.elevation.assign(n, -100.0f);
    oceanP.crust.felsic.assign(n, 0.0);
    oceanP.crust.basalt.resize(n);
    for (size_t i = 0; i < n; ++i) oceanP.crust.basalt[i] = 7'000.0 * oceanP.grid->area[i];
    oceanP.crust.sediment.assign(n, 0.0);
    oceanP.crust.basaltSediment.assign(n, 0.0);
    oceanP.ocean.seaLevel = 0.0;
    oceanP.ocean.surfaceWater = 1.0e18;
    oceanP.ocean.oceanWet.assign(n, 1);
    oceanP.ocean.oceanMask.assign(n, 1.0f);
    oceanP.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
    oceanP.ocean.seaIce.assign(n, 0.0f);
    oceanP.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
    oceanP.hydrology.riverDischarge.assign(n, 0.0f);
    oceanP.ice.thicknessM.assign(n, 0.0f);
    oceanP.climate.temperature.assign(n, 286.0f);
    oceanP.climate.precipitation.assign(n, 1.0f);
    oceanP.landform.reset();

    const geometry::Vec3 seaDir = geometry::normalized({0.72, 0.48, 0.50});
    geomorphology::CascadeParentSource seaSrc{};
    seaSrc.seed = 1411u;
    seaSrc.seaLevelM = 0.0;
    seaSrc.sampleCtx = &oceanP;
    seaSrc.sampleFn = [](const void* ctx, geometry::Vec3 u) noexcept {
        return planet::samplePlanetCascade(*static_cast<const planet::Planet*>(ctx), u);
    };
    const auto rKey = geometry::tileKeyForUnitDir(seaDir, uint8_t(geometry::RegionLevel));
    const auto lKey = geometry::tileKeyForUnitDir(seaDir, uint8_t(geometry::LocalLevel));
    const auto sKey = geometry::tileKeyForUnitDir(seaDir, uint8_t(geometry::SiteLevel));
    const auto rTile = geomorphology::buildCascadeRegionTile(rKey, seaSrc);
    const auto lTile = geomorphology::buildCascadeChildTile(lKey, rTile);
    const auto sTile = geomorphology::buildCascadeChildTile(sKey, lTile);
    require(geomorphology::cascadeConservationError(rTile) < 1e-12
            && geomorphology::cascadeConservationError(lTile) < 1e-12
            && geomorphology::cascadeConservationError(sTile) < 1e-12,
            "ocean bathymetry cascade tiles must conserve liquid and solid mass < 1e-12");

    SingleTileCascadeProvider seaProv{sTile, 1u};
    bool sawRefinedUpward = false;
    const uint32_t st = sTile.stride();
    for (int gz = int(sTile.apron) + 2; gz <= int(sTile.apron + sTile.intervals) - 2; gz += 3) {
        for (int gx = int(sTile.apron) + 2; gx <= int(sTile.apron + sTile.intervals) - 2; gx += 3) {
            const geometry::Vec3 u = geometry::tileGridNodeUnit(sKey, gx - int(sTile.apron), gz - int(sTile.apron), int(sTile.intervals));
            const auto col = planet::samplePlanetTerrain(oceanP, u, nullptr, 0.0, &seaProv);
            if (col.ground > -99.5) sawRefinedUpward = true;
            require(col.freshwaterLevel == ocean::DryWaterLevel && col.riverLevel == ocean::DryWaterLevel,
                    "refined ocean seabed must NEVER produce freshwater or river surface above ocean");
            require(std::abs(terrain::waterSurface(col) - 0.0) < 1e-9 && std::abs(terrain::marineSurface(col) - 0.0) < 1e-9,
                    "refined ocean seabed water surface must remain strictly marine at seaLevel=0 m");
        }
    }
    require(sawRefinedUpward, "ocean basalt seabed test must include upward-refined bathymetry nodes");

    // 2. Ready pre-deposit cascade tile must NEVER erase live 2.5 m lava deposit (#14 Finding 2).
    planet::Planet landP = oceanP;
    landP.crust.basement.assign(n, petrology::Basement::Craton);
    landP.topography.elevation.assign(n, 350.0f);
    for (size_t i = 0; i < n; ++i) landP.crust.felsic[i] = 28'000.0 * landP.grid->area[i];
    landP.ocean.surfaceWater = 0.0;
    landP.ocean.oceanWet.assign(n, 0);
    landP.ocean.oceanMask.assign(n, 0.0f);

    geomorphology::CascadeParentSource landSrc{};
    landSrc.seed = 1412u;
    landSrc.seaLevelM = 0.0;
    landSrc.sampleCtx = &landP;
    landSrc.sampleFn = [](const void* ctx, geometry::Vec3 u) noexcept {
        return planet::samplePlanetCascade(*static_cast<const planet::Planet*>(ctx), u);
    };
    const auto lr = geomorphology::buildCascadeRegionTile(rKey, landSrc);
    const auto ll = geomorphology::buildCascadeChildTile(lKey, lr);
    const auto ls = geomorphology::buildCascadeChildTile(sKey, ll);
    SingleTileCascadeProvider preDepositProv{ls, 1u};
    const auto colBefore = planet::samplePlanetTerrain(landP, seaDir, nullptr, 0.0, &preDepositProv);

    // Paint a 2.5 m cooled basalt deposit around seaDir while preDepositProv still holds the pre-deposit tile.
    auto depSnap = std::make_shared<volcanism::VolcanicDepositSnapshot>();
    depSnap->revision = 1u;
    auto depReg = std::make_shared<volcanism::VolcanicDepositRegion>();
    depReg->anchor = geometry::anchorAt(seaDir, geometry::PlanetRadius);
    for (int dz = -2; dz <= 2; ++dz) {
        for (int dx = -2; dx <= 2; ++dx) {
            const uint32_t cell = uint32_t((volcanism::VolcanicFlowHalfCells + dz) * volcanism::VolcanicFlowSide
                                         + (volcanism::VolcanicFlowHalfCells + dx));
            auto& c = volcanism::editVolcanicDepositCell(*depReg, cell);
            c.lavaM = 2.5f;
            c.surfaceMaterial = material::Material::Basalt;
            c.lavaMaterial = material::Material::Basalt;
            c.ambientKelvin = 288.0f;
        }
    }
    depSnap->regions.push_back(depReg);
    landP.volcanicDeposits = depSnap;

    terrain::TerrainBreakdown bd{};
    const auto colAfter = planet::samplePlanetTerrain(landP, seaDir, nullptr, 0.0, &preDepositProv, &bd);
    require(std::abs((colAfter.ground - colBefore.ground) - 2.5) < 1e-6,
            "live 2.5 m lava deposit must raise column.ground by 2.5 m on top of a ready pre-deposit cascade tile");
    require(std::abs(bd.volcanicDepositOffsetM - 2.5) < 1e-6,
            "TerrainBreakdown must report exact 2.5 m volcanicDepositOffsetM");
    require(terrain::solidAt(colAfter, seaDir, colBefore.ground + 2.40) == material::Material::Basalt
            && terrain::solidAt(colAfter, seaDir, colBefore.ground + 2.60) == material::Material::Air,
            "solidAt must expose the 2.5 m cooled basalt deposit above the ready cascade bed");

    // Rebuilding the cascade tile AFTER the deposit exists must NOT double-count the 2.5 m deposit.
    const auto lr2 = geomorphology::buildCascadeRegionTile(rKey, landSrc);
    const auto ll2 = geomorphology::buildCascadeChildTile(lKey, lr2);
    const auto ls2 = geomorphology::buildCascadeChildTile(sKey, ll2);
    SingleTileCascadeProvider postDepositProv{ls2, 2u};
    const auto colRebuilt = planet::samplePlanetTerrain(landP, seaDir, nullptr, 0.0, &postDepositProv);
    require(std::abs(colRebuilt.ground - colAfter.ground) < 1e-6,
            "rebuilding cascade tile with existing live volcanic deposit must not double-count deposit height");
}

void testPlanetRollingHistoryWiringAndCheckpoint() {
    // 3. RollingHistoryWindow must record committed steps on Planet, round-trip in Checkpoint v37,
    //    and propagate into CascadeBuild (#14 Finding 4).
    const auto spec = grid::PlanetaryGridSpec::fromLevels(2, 2, 4);
    planet::Planet evolved = planet::evolvePlanet(1413, 3.0e6, spec);
    require(!evolved.rollingHistory.empty(), "evolved Planet must record committed steps in rollingHistory");
    const auto* latest = geomorphology::rollingHistoryLatest(evolved.rollingHistory);
    require(latest != nullptr && latest->dtYears > 0.0
            && latest->upliftM.size() == size_t(evolved.grid->cells)
            && latest->divergence.size() == size_t(evolved.grid->cells)
            && latest->precipMYr.size() == size_t(evolved.grid->cells),
            "committed RollingHistoryStep must record per-cell uplift, divergence, and precipitation");

    const std::vector<uint8_t> ckpt = planet::serializePlanet(evolved);
    const auto loaded = planet::deserializePlanet(ckpt);
    require(loaded.has_value() && loaded->rollingHistory == evolved.rollingHistory,
            "Planet RollingHistoryWindow must round-trip bit-identically through Checkpoint");

    geomorphology::CascadeParentSource src{};
    src.seed = evolved.seed;
    src.seaLevelM = evolved.ocean.seaLevel;
    src.ageYears = evolved.time;
    src.sampleCtx = &evolved;
    src.sampleFn = [](const void* ctx, geometry::Vec3 u) noexcept {
        return planet::samplePlanetCascade(*static_cast<const planet::Planet*>(ctx), u);
    };
    src.rollingHistory = planet::planetRollingHistory(evolved);
    const geometry::Vec3 dir = geometry::normalized({0.6, 0.5, 0.62});
    const auto reg = geomorphology::buildCascadeRegionTile(geometry::tileKeyForUnitDir(dir, uint8_t(geometry::RegionLevel)), src);
    const auto loc = geomorphology::buildCascadeChildTile(geometry::tileKeyForUnitDir(dir, uint8_t(geometry::LocalLevel)), reg);
    require(reg.historyStepCount == evolved.rollingHistory.count && loc.historyStepCount == evolved.rollingHistory.count,
            "CascadeBuild must consume and propagate Planet RollingHistoryWindow metadata across tiers");
}

} // namespace

void testCascadeContracts() {
    testCubedSphereProjection();
    testCubeFaceSeamContinuity();
    testStrictOrderIndependence();
    testCascadePipelineContracts();
    testZeroDriftConservation();
    testCacheHistoryAndDeterminism();
    testOceanWaterIdentityAndLiveLavaDeposit();
    testPlanetRollingHistoryWiringAndCheckpoint();
}
